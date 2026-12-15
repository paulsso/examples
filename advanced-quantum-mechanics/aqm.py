"""aqm.py — the shared code of the Advanced Quantum Mechanics: Concepts and Exercises course.

The chapter notebooks (notebooks/chNN-*.ipynb) import this module, and
theory_examples.py checks every number THEORY.md quotes through it.
Units: SI where constants appear; model units (ħ = m = 1, or natural
units) inside the calculations, as each function's docstring says.
"""

# ============================================================================
#  Shared core: constants, grids, Hamiltonians, time evolution, spins.
#  Chapter functions follow below, one block per chapter.
# ============================================================================

import numpy as np
from scipy import constants as sc
from scipy import linalg
from functools import lru_cache
from scipy import integrate, optimize, special
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal

# --- Physical constants (CODATA 2022, via scipy.constants) ------------------
HBAR = sc.hbar                 # J s
H_PLANCK = sc.h                # J s
C_LIGHT = sc.c                 # m/s
K_B = sc.k                     # J/K
E_CHARGE = sc.e                # C
M_E = sc.m_e                   # kg
M_P = sc.m_p                   # kg
ALPHA = sc.fine_structure      # ≈ 1/137.036
EV = sc.eV                     # J per eV
A0 = sc.physical_constants["Bohr radius"][0]                  # m
HARTREE_EV = sc.physical_constants["Hartree energy in eV"][0]  # ≈ 27.211 eV
HBARC_MEV_FM = sc.hbar * sc.c / (1e6 * sc.eV) * 1e15          # ≈ 197.327 MeV fm


# --- Grids and Hamiltonians (units ħ = m = 1 unless stated) ------------------
def grid(n, length, centered=True):
    """n equally spaced interior points of a box of the given length.
    Returns (x, h). With centered=True the box is [-L/2, L/2]."""
    h = length / (n + 1)
    x = h * np.arange(1, n + 1) - (length / 2 if centered else 0.0)
    return x, h


def fd_hamiltonian(potential, h, mass=1.0, hbar=1.0):
    """Second-order finite-difference H = -ħ²/(2m) d²/dx² + V on a uniform
    grid with Dirichlet walls. `potential` is the array V(x_i). Dense."""
    v = np.asarray(potential, dtype=float)
    n = v.size
    t = hbar**2 / (2 * mass * h**2)
    return np.diag(v + 2 * t) - t * np.eye(n, k=1) - t * np.eye(n, k=-1)


def eigenstates(hamiltonian, k=None, h=None):
    """Lowest k eigenvalues and eigenvectors (columns) of a Hermitian matrix.
    With the grid spacing h, eigenvectors are normalized so sum |ψ|² h = 1."""
    w, v = linalg.eigh(hamiltonian)
    if k is not None:
        w, v = w[:k], v[:, :k]
    if h is not None:
        v = v / np.sqrt(h)
    return w, v


def evolve(hamiltonian, psi0, t, hbar=1.0):
    """ψ(t) = exp(-iHt/ħ) ψ(0) through the eigendecomposition of H."""
    w, v = linalg.eigh(hamiltonian)
    return v @ (np.exp(-1j * w * t / hbar) * (v.conj().T @ psi0))


def norm_on_grid(psi, h):
    return float(np.sum(np.abs(psi) ** 2) * h)


# --- Linear algebra helpers ---------------------------------------------------
def dagger(a):
    return np.conj(np.transpose(a))


def commutator(a, b):
    return a @ b - b @ a


def anticommutator(a, b):
    return a @ b + b @ a


def kron(*ops):
    out = np.array([[1.0 + 0j]])
    for op in ops:
        out = np.kron(out, op)
    return out


def expectation(op, state):
    """⟨ψ|A|ψ⟩ for a state vector, or Tr(ρA) for a density matrix."""
    state = np.asarray(state)
    if state.ndim == 1:
        return complex(np.vdot(state, op @ state))
    return complex(np.trace(state @ op))


def partial_trace(rho, dims, keep):
    """Reduced density matrix of the subsystems listed in `keep`."""
    dims = list(dims)
    n = len(dims)
    rho = np.asarray(rho).reshape(dims + dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    for count, i in enumerate(sorted(trace_out, reverse=True)):
        m = n - count  # current number of subsystems
        rho = np.trace(rho, axis1=i, axis2=i + m)
    d = int(np.prod([dims[i] for i in keep]))
    return rho.reshape(d, d)


# --- Spin ½ -------------------------------------------------------------------
SIGMA_0 = np.eye(2, dtype=complex)
SIGMA_X = np.array([[0, 1], [1, 0]], dtype=complex)
SIGMA_Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
SIGMA_Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = (SIGMA_X, SIGMA_Y, SIGMA_Z)

# ============================================================================
#  Chapter 1 — Density Operators and the Structure of Quantum Theory
# ============================================================================

# --- Chapter 1: density operators, partial trace, Schmidt, POVMs -------------
# Dimensionless Hilbert-space objects: states are complex vectors, density
# operators complex matrices. Entropies are in nats unless base=2 is given.


def pure_density_matrix(psi):
    """ρ = |ψ⟩⟨ψ| for a state vector ψ (normalized here). Dimensionless."""
    psi = np.asarray(psi, dtype=complex)
    psi = psi / np.linalg.norm(psi)
    return np.outer(psi, psi.conj())


def ensemble_density_matrix(probabilities, states):
    """ρ = Σ_k p_k |ψ_k⟩⟨ψ_k| for an ensemble of (normalized) state vectors."""
    return sum(p * pure_density_matrix(s) for p, s in zip(probabilities, states))


def is_density_matrix(rho, tol=1e-12):
    """True if ρ is Hermitian (|ρ − ρ†| ≤ tol elementwise, an absolute
    tolerance: NumPy's default relative tolerance is switched off), has
    trace 1 and no eigenvalue below −tol."""
    rho = np.asarray(rho)
    hermitian = np.allclose(rho, dagger(rho), rtol=0.0, atol=tol)
    unit_trace = abs(np.trace(rho) - 1) <= tol
    positive = np.min(linalg.eigvalsh((rho + dagger(rho)) / 2)) >= -tol
    return bool(hermitian and unit_trace and positive)


def purity(rho):
    """Tr ρ², between 1/d (maximally mixed) and 1 (pure). Dimensionless."""
    rho = np.asarray(rho)
    return float(np.real(np.trace(rho @ rho)))


def von_neumann_entropy(rho, base=np.e):
    """S(ρ) = −Tr ρ log ρ from the eigenvalues of ρ; nats by default, bits
    with base=2. Eigenvalues below 1e-15 contribute 0 (0 log 0 = 0)."""
    p = linalg.eigvalsh((np.asarray(rho) + dagger(rho)) / 2)
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)) / np.log(base))


def bloch_vector(rho):
    """Bloch vector r = (Tr ρσ_x, Tr ρσ_y, Tr ρσ_z) of a qubit density matrix."""
    return np.array([np.real(np.trace(rho @ s)) for s in PAULI])


def density_from_bloch(r):
    """Qubit density matrix ρ = (I + r·σ)/2; a state iff |r| ≤ 1."""
    r = np.asarray(r, dtype=float)
    return 0.5 * (SIGMA_0 + r[0] * SIGMA_X + r[1] * SIGMA_Y + r[2] * SIGMA_Z)


def two_qubit_singlet():
    """|Ψ⁻⟩ = (|01⟩ − |10⟩)/√2 in the basis |00⟩, |01⟩, |10⟩, |11⟩."""
    return np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)


def schmidt_decomposition(psi, dims):
    """Schmidt form ψ = Σ_k s_k |a_k⟩|b_k⟩ of a bipartite pure state with
    dims = (d_A, d_B), by the SVD of the d_A × d_B coefficient matrix.
    Returns (s, a, b): coefficients (descending) and the vectors as columns."""
    m = np.asarray(psi, dtype=complex).reshape(dims)
    u, s, vh = np.linalg.svd(m)
    return s, u[:, : s.size], vh[: s.size, :].T


def entanglement_entropy(psi, dims, base=np.e):
    """Entropy of either reduced state of a bipartite pure state,
    −Σ s_k² log s_k² from the Schmidt coefficients (nats by default)."""
    p = schmidt_decomposition(psi, dims)[0] ** 2
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)) / np.log(base))


def purify(rho):
    """A purification |Ψ⟩ = Σ_i √p_i |i⟩|i⟩ ∈ H ⊗ H of ρ = Σ_i p_i |i⟩⟨i|;
    Tr_B |Ψ⟩⟨Ψ| = ρ. The ancilla basis is the standard one."""
    p, v = linalg.eigh((np.asarray(rho) + dagger(rho)) / 2)
    p = np.clip(p, 0.0, None)
    d = p.size
    return sum(np.sqrt(p[i]) * np.kron(v[:, i], np.eye(d)[i]) for i in range(d))


def partial_transpose(rho, dims, which=1):
    """Partial transpose of a bipartite ρ on subsystem `which` (0 or 1)."""
    da, db = dims
    r = np.asarray(rho).reshape(da, db, da, db)
    r = r.transpose(0, 3, 2, 1) if which == 1 else r.transpose(2, 1, 0, 3)
    return r.reshape(da * db, da * db)


def werner_state(p):
    """Two-qubit Werner state p|Ψ⁻⟩⟨Ψ⁻| + (1 − p) I/4."""
    return p * pure_density_matrix(two_qubit_singlet()) + (1 - p) * np.eye(4) / 4


def trine_states():
    """The three trine qubit states cos(θ_k/2)|0⟩ + sin(θ_k/2)|1⟩, θ_k = 2πk/3:
    Bloch vectors 120° apart on a great circle of the x–z plane."""
    th = 2 * np.pi * np.arange(3) / 3
    return [np.array([np.cos(t / 2), np.sin(t / 2)], dtype=complex) for t in th]


def trine_povm(anti=False):
    """The trine POVM E_k = (2/3)|ψ_k⟩⟨ψ_k| (Σ E_k = I). With anti=True, the
    'anti-trine' E_k = (2/3)|ψ_k^⊥⟩⟨ψ_k^⊥|, which never fires on ψ_k."""
    out = []
    for s in trine_states():
        if anti:
            s = np.array([-np.conj(s[1]), np.conj(s[0])])
        out.append(2 / 3 * pure_density_matrix(s))
    return out


def povm_probabilities(povm, rho):
    """Outcome probabilities p_k = Tr(ρ E_k) for a POVM {E_k} and a state ρ
    (a density matrix, or a state vector)."""
    rho = np.asarray(rho)
    if rho.ndim == 1:
        rho = pure_density_matrix(rho)
    return np.array([np.real(np.trace(rho @ e)) for e in povm])


def naimark_isometry(povm):
    """Naimark dilation of a rank-one POVM E_k = |e_k⟩⟨e_k|: the isometry
    V = Σ_k |k⟩⟨e_k| (shape n_outcomes × d), with V†V = Σ E_k = I. A
    projective measurement of |k⟩⟨k| on Vψ reproduces p_k = ⟨ψ|E_k|ψ⟩."""
    rows = []
    for e in povm:
        w, v = linalg.eigh(e)
        rows.append(np.sqrt(max(w[-1], 0.0)) * v[:, -1].conj())
    return np.array(rows)


def complete_to_unitary(isometry):
    """Extend an n × d isometry V (V†V = I) to an n × n unitary whose first
    d columns are V, by orthonormalizing extra columns (QR)."""
    v = np.asarray(isometry, dtype=complex)
    n, d = v.shape
    q, _ = np.linalg.qr(np.hstack([v, np.eye(n)]))
    u = q[:, :n].copy()
    u[:, :d] = v
    return u


def povm_mutual_information(priors, states, povm):
    """Mutual information I(X;Y) in bits between the label X of an ensemble
    {p_x, ψ_x} and the outcome Y of the POVM {E_y}: p(y|x) = ⟨ψ_x|E_y|ψ_x⟩."""
    priors = np.asarray(priors, dtype=float)
    pyx = np.array([povm_probabilities(povm, s) for s in states])  # rows: x
    pxy = priors[:, None] * pyx
    py = pxy.sum(axis=0)
    mask = pxy > 1e-15
    return float(np.sum(pxy[mask] * np.log2(pxy[mask] / (priors[:, None] * py[None, :])[mask])))


# ============================================================================
#  Chapter 2 — Symmetries, Conservation Laws and Time Reversal
# ============================================================================

# --- Chapter 2: symmetries, rotations, parity and time reversal --------------
# Units ħ = 1: angular-momentum matrices are in units of ħ, rotation angles
# in radians, Hamiltonians in arbitrary energy units.


def angular_momentum_matrices(j):
    """(J_x, J_y, J_z) for angular momentum j (integer or half-integer), in
    units of ħ, in the basis |j, m⟩ ordered m = j, j−1, …, −j (Condon–Shortley:
    J_± have real non-negative matrix elements)."""
    m = j - np.arange(int(round(2 * j)) + 1)
    jp = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), k=1).astype(complex)
    jm = jp.T.copy()
    return (jp + jm) / 2, (jp - jm) / 2j, np.diag(m).astype(complex)


def rotation_operator(j, axis, angle):
    """D(R) = exp(−i θ n·J) for spin j, rotation angle θ (rad) about the unit
    vector n = axis (normalized here). Dimensionless unitary."""
    n = np.asarray(axis, dtype=float)
    n = n / np.linalg.norm(n)
    jx, jy, jz = angular_momentum_matrices(j)
    return linalg.expm(-1j * angle * (n[0] * jx + n[1] * jy + n[2] * jz))


def time_reversal_unitary(*spins):
    """Unitary part U of the time-reversal operator Θ = U K (K = complex
    conjugation in the |j, m⟩ basis) for a product of spins j₁, j₂, …:
    U = ⊗ exp(−iπ J_y). For one spin ½ this is −iσ_y."""
    return kron(*[rotation_operator(j, (0, 1, 0), np.pi) for j in spins])


def apply_antiunitary(u, psi):
    """Θψ = U ψ* for the antiunitary Θ = U K."""
    return np.asarray(u) @ np.conj(psi)


def time_reverse_operator(u, op):
    """Θ A Θ⁻¹ = U A* U† for the antiunitary Θ = U K."""
    return u @ np.conj(op) @ dagger(u)


def random_time_reversal_invariant_hamiltonian(u, rng):
    """A random Hermitian H with Θ H Θ⁻¹ = H for Θ = U K: the average
    (A + U A* U†)/2 of a GUE-like matrix A and its time reverse. `rng` is a
    numpy Generator, e.g. np.random.default_rng(seed)."""
    d = u.shape[0]
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    a = (a + dagger(a)) / 2
    return (a + time_reverse_operator(u, a)) / 2


def kramers_pair_splittings(energies):
    """E₂ − E₁, E₄ − E₃, … of a sorted spectrum: all zero when every level is
    a Kramers doublet. Same units as the energies."""
    e = np.sort(np.asarray(energies))
    return e[1::2] - e[0:-1:2]


def heisenberg_dimer(coupling=1.0):
    """H = J S₁·S₂ for two spins ½ (ħ = 1), 4 × 4; J = coupling (energy)."""
    return coupling * sum(kron(s, s) for s in PAULI) / 4


# ============================================================================
#  Chapter 3 — Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart
# ============================================================================

# --- Chapter 3: Clebsch–Gordan coefficients, 3j symbols, Landé g --------------
# Angular momenta in units of ħ; j and m may be half-integers (floats such as
# 0.5 or 1.5). Product basis |j1 m1⟩|j2 m2⟩ ordered m1 = j1…−j1 (slow index),
# m2 = j2…−j2 (fast index), the order of kron.


def _half_int_key(*js):
    return tuple(int(round(2 * j)) for j in js)


@lru_cache(maxsize=None)
def _coupled_basis_cached(tj1, tj2):
    j1, j2 = tj1 / 2, tj2 / 2
    a = angular_momentum_matrices(j1)
    b = angular_momentum_matrices(j2)
    d1, d2 = a[0].shape[0], b[0].shape[0]
    jt = [kron(x, np.eye(d2)) + kron(np.eye(d1), y) for x, y in zip(a, b)]
    j2op = sum(x @ x for x in jt)
    jminus = jt[0] - 1j * jt[1]
    mtot = np.real(np.diag(jt[2]))
    m1 = np.repeat(j1 - np.arange(d1), d2)
    cols, labels = [], []
    big_j = j1 + j2
    while big_j >= abs(j1 - j2) - 1e-9:
        idx = np.flatnonzero(np.abs(mtot - big_j) < 1e-9)
        w, v = linalg.eigh(j2op[np.ix_(idx, idx)])
        k = np.argmin(np.abs(w - big_j * (big_j + 1)))
        top = np.zeros(d1 * d2, dtype=complex)
        top[idx] = v[:, k]
        lead = idx[np.argmax(m1[idx])]          # the component with the largest m1
        top *= np.conj(top[lead]) / abs(top[lead])   # Condon–Shortley: ⟨j1 j1; j2 J−j1|J J⟩ > 0
        state, m = top, big_j
        while m >= -big_j - 1e-9:
            cols.append(state)
            labels.append((big_j, m))
            if m - 1 >= -big_j - 1e-9:
                state = jminus @ state / np.sqrt(big_j * (big_j + 1) - m * (m - 1))
            m -= 1
        big_j -= 1
    c = np.real(np.array(cols).T)
    return c, tuple(labels)


def coupled_basis(j1, j2):
    """Clebsch–Gordan matrix C for j1 ⊗ j2: column k is the coupled state
    |J M⟩ = labels[k] written in the product basis (real, Condon–Shortley
    phases). Built by diagonalizing J² in each top-M subspace and lowering
    with J₋. Returns (C, labels) with labels ordered J = j1+j2 … |j1−j2|,
    M = J … −J."""
    c, labels = _coupled_basis_cached(*_half_int_key(j1, j2))
    return c.copy(), list(labels)


def clebsch_gordan(j1, m1, j2, m2, big_j, big_m):
    """⟨j1 m1; j2 m2 | J M⟩ in the Condon–Shortley convention (dimensionless)."""
    if abs(m1 + m2 - big_m) > 1e-9 or not (abs(j1 - j2) - 1e-9 <= big_j <= j1 + j2 + 1e-9):
        return 0.0
    if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(big_m) > big_j + 1e-9:
        return 0.0
    if any(abs(x - round(x)) > 1e-9 for x in (j1 - m1, j2 - m2, big_j - big_m, j1 + j2 - big_j)):
        return 0.0                              # m not in j's ladder, or J not in the series
    c, labels = _coupled_basis_cached(*_half_int_key(j1, j2))
    col = next((k for k, (jj, mm) in enumerate(labels)
                if abs(jj - big_j) < 1e-9 and abs(mm - big_m) < 1e-9), None)
    if col is None:
        return 0.0
    row = int(round(j1 - m1)) * int(round(2 * j2 + 1)) + int(round(j2 - m2))
    return float(c[row, col])


def wigner_3j(j1, j2, j3, m1, m2, m3):
    """Wigner 3j symbol (j1 j2 j3; m1 m2 m3)
    = (−1)^(j1−j2−m3) ⟨j1 m1; j2 m2 | j3 −m3⟩ / √(2 j3 + 1)."""
    phase = (-1) ** int(round(j1 - j2 - m3))
    return phase * clebsch_gordan(j1, m1, j2, m2, j3, -m3) / np.sqrt(2 * j3 + 1)


def spherical_components(vx, vy, vz):
    """Spherical components {+1: −(V_x + iV_y)/√2, 0: V_z, −1: (V_x − iV_y)/√2}
    of a vector operator given as three matrices."""
    return {1: -(vx + 1j * vy) / np.sqrt(2), 0: vz, -1: (vx - 1j * vy) / np.sqrt(2)}


def lande_g_factor(big_j, l, s, g_s=2.0):
    """Landé g_J of an LS-coupled level (g_L = 1, electron spin g-factor g_s):
    g_J = [J(J+1) + L(L+1) − S(S+1)]/[2J(J+1)] + g_s [J(J+1) − L(L+1) + S(S+1)]/[2J(J+1)].
    With g_s = 2 this is 1 + [J(J+1) + S(S+1) − L(L+1)]/[2J(J+1)].
    Undefined for J = 0 (ValueError): a J = 0 level has no Zeeman shift."""
    if big_j == 0:
        raise ValueError("g_J is undefined for J = 0")
    jj, ll, ss = big_j * (big_j + 1), l * (l + 1), s * (s + 1)
    return (jj + ll - ss) / (2 * jj) + g_s * (jj - ll + ss) / (2 * jj)


def bohr_magneton_frequency():
    """μ_B/h = eħ/(2 m_e h) in Hz per tesla (≈ 13.996 GHz/T)."""
    return E_CHARGE * HBAR / (2 * M_E) / H_PLANCK


# ============================================================================
#  Chapter 4 — Time-Dependent Perturbation Theory and Fermi's Golden Rule
# ============================================================================

# --- Chapter 4: time-dependent perturbation theory, golden rule, sudden limit -
# Model calculations use ħ = 1 (energies and rates in the same arbitrary unit,
# times in its inverse). Hydrogenic functions use atomic units (lengths in a₀,
# energies in hartree). spontaneous_emission_rate is SI.


def first_order_transition_probability(coupling, detuning, t):
    """First-order P_{i→f}(t) = 4|V|² sin²(Δt/2)/Δ² (ħ = 1) for a perturbation
    V e^{−iωt} + h.c. with matrix element V and detuning Δ = ω_fi − ω. At
    Δ = 0 it is |V|² t². Vectorized in detuning and t."""
    d = np.asarray(detuning, dtype=float)
    t = np.asarray(t, dtype=float)
    half = d * t / 2
    sinc = np.where(np.abs(half) < 1e-8, 1.0, np.sin(half) / np.where(half == 0, 1.0, half))
    return np.abs(coupling) ** 2 * t**2 * sinc**2


def two_level_exact_transition_probability(coupling, detuning, t):
    """Exact P_{i→f}(t) = (4|V|²/Ω²) sin²(Ωt/2), Ω = √(Δ² + 4|V|²), for the
    two-level H = [[0, V e^{iωt}], [V* e^{−iωt}, ω_fi]] (ħ = 1): Rabi's formula."""
    d = np.asarray(detuning, dtype=float)
    om = np.sqrt(d**2 + 4 * np.abs(coupling) ** 2)
    return 4 * np.abs(coupling) ** 2 / om**2 * np.sin(om * np.asarray(t) / 2) ** 2


def integrate_driven_two_level(coupling, omega_fi, omega, t_final, rtol=1e-10, atol=1e-12):
    """Integrate i dc/dt = H(t) c for H = [[0, V e^{iωt}], [V* e^{−iωt}, ω_fi]]
    (ħ = 1) from c = (1, 0) with an adaptive Runge–Kutta (DOP853). Returns
    the final excited-state probability |c_f(t_final)|²."""
    def rhs(t, y):
        c = y[:2] + 1j * y[2:]
        h = np.array([[0, coupling * np.exp(1j * omega * t)],
                      [np.conj(coupling) * np.exp(-1j * omega * t), omega_fi]])
        dc = -1j * h @ c
        return np.concatenate([dc.real, dc.imag])
    sol = solve_ivp(rhs, (0, t_final), [1, 0, 0, 0], method="DOP853", rtol=rtol, atol=atol)
    c = sol.y[:2, -1] + 1j * sol.y[2:, -1]
    return float(abs(c[1]) ** 2)


def golden_rule_rate(coupling, density_of_states, hbar=1.0):
    """Fermi's golden rule Γ = (2π/ħ)|V|² ρ(E). With ħ = 1, ρ in states per
    unit energy, Γ is in the inverse time unit."""
    return 2 * np.pi * np.abs(coupling) ** 2 * density_of_states / hbar


def discretized_continuum_hamiltonian(n_levels, spacing, coupling, level_energy=0.0):
    """H for a discrete level |0⟩ (index 0, energy level_energy) coupled with
    the same V to a ladder of n_levels equally spaced states E_k = kδ,
    k = −(n−1)/2 … (n−1)/2 (a discretized flat continuum of density 1/δ)."""
    e = spacing * (np.arange(n_levels) - (n_levels - 1) / 2)
    h = np.diag(np.concatenate([[level_energy], e])).astype(float)
    h[0, 1:] = coupling
    h[1:, 0] = coupling
    return h


def survival_probability(hamiltonian, psi0, times, hbar=1.0):
    """|⟨ψ₀|e^{−iHt/ħ}|ψ₀⟩|² for an array of times, with one eigendecomposition."""
    w, v = linalg.eigh(hamiltonian)
    weights = np.abs(v.conj().T @ np.asarray(psi0, dtype=complex)) ** 2
    amp = np.exp(-1j * np.outer(np.asarray(times), w) / hbar) @ weights
    return np.abs(amp) ** 2


def hydrogenic_radial_wavefunction(n, l, r, z=1.0):
    """R_nl(r) of a one-electron atom of nuclear charge Z, atomic units
    (r in a₀, ∫ R² r² dr = 1). Vectorized in r."""
    r = np.asarray(r, dtype=float)
    rho = 2 * z * r / n
    norm = np.sqrt((2 * z / n) ** 3 * special.factorial(n - l - 1) / (2 * n * special.factorial(n + l)))
    return norm * np.exp(-rho / 2) * rho**l * special.eval_genlaguerre(n - l - 1, 2 * l + 1, rho)


def hydrogenic_1s_overlap(z1, z2):
    """⟨1s, Z₁|1s, Z₂⟩ = (2√(Z₁Z₂)/(Z₁ + Z₂))³ (dimensionless closed form)."""
    return (2 * np.sqrt(z1 * z2) / (z1 + z2)) ** 3


def sudden_transition_probability(n_new, n_old, l, z_new, z_old):
    """Sudden-approximation probability |⟨n_new l, Z_new|n_old l, Z_old⟩|² for a
    sudden change of nuclear charge (same l, m), by radial quadrature."""
    f = lambda r: (hydrogenic_radial_wavefunction(n_new, l, r, z_new)
                   * hydrogenic_radial_wavefunction(n_old, l, r, z_old) * r**2)
    val, _ = integrate.quad(f, 0, np.inf, epsabs=1e-13, epsrel=1e-12)
    return val**2


def radial_dipole_integral(n1, l1, n2, l2, z=1.0):
    """∫ R_{n1 l1} R_{n2 l2} r³ dr in a₀ (hydrogenic, by quadrature)."""
    f = lambda r: (hydrogenic_radial_wavefunction(n1, l1, r, z)
                   * hydrogenic_radial_wavefunction(n2, l2, r, z) * r**3)
    val, _ = integrate.quad(f, 0, np.inf, epsabs=1e-13, epsrel=1e-12)
    return val


def spontaneous_emission_rate(omega, dipole_length):
    """Einstein A = ω³ e² |⟨f|r|i⟩|² / (3π ε₀ ħ c³) in s⁻¹, for a transition of
    angular frequency ω (rad/s) and dipole matrix element |⟨f|r|i⟩| in metres
    (summed over the components of r)."""
    return omega**3 * E_CHARGE**2 * dipole_length**2 / (3 * np.pi * sc.epsilon_0 * HBAR * C_LIGHT**3)


# ============================================================================
#  Chapter 5 — Adiabatic Evolution and Geometric Phases
# ============================================================================

# --- Chapter 5: adiabatic evolution and geometric phases ----------------------
# Units: ħ = 1 model units (energies and rates in the same arbitrary unit,
# times in its inverse), except aharonov_bohm_phase, which is SI.


def _ordered_product(steps):
    """U[n-1] ... U[1] U[0] for a stack of matrices of shape (n, d, d), by
    pairwise (tree) multiplication: log2(n) batched matmuls."""
    u = np.asarray(steps)
    while u.shape[0] > 1:
        if u.shape[0] % 2:
            u = np.concatenate([u, np.eye(u.shape[1], dtype=u.dtype)[None]], axis=0)
        u = u[1::2] @ u[0::2]
    return u[0]


def two_level_step_propagators(field, dt):
    """Exact propagators exp(-i dt b·σ) of H = b·σ (ħ = 1), vectorized.
    `field` has shape (n, 3): the vector b at the midpoint of each step, in
    energy units. Returns an array of shape (n, 2, 2)."""
    b = np.atleast_2d(np.asarray(field, dtype=float))
    mag = np.linalg.norm(b, axis=1)
    safe = np.where(mag > 0, mag, 1.0)
    c = np.cos(mag * dt)[:, None, None]
    s = (np.sin(mag * dt) / safe)[:, None, None]
    bs = np.einsum("ni,ijk->njk", b, np.array(PAULI))
    return c * SIGMA_0[None] - 1j * s * bs


def landau_zener_probability(coupling, sweep_rate, hbar=1.0):
    """Landau–Zener probability of staying in the diabatic state (of jumping
    the gap) for H = (αt/2)σ_z + Vσ_x: P = exp(−2πV²/(ħ|α|)).
    V (coupling) is in energy units, α (sweep_rate) in energy per time."""
    return np.exp(-2 * np.pi * np.asarray(coupling) ** 2 / (hbar * np.abs(sweep_rate)))


def landau_zener_numerical(coupling, sweep_rate, t_max=40.0, n_steps=80000):
    """Diabatic-transition probability from integrating the time-dependent
    Schrödinger equation for H(t) = (αt/2)σ_z + Vσ_x (ħ = 1), t ∈ [−T, T].
    Exponential-midpoint (second-order Magnus) steps. Starts in the lower
    adiabatic state at −T and returns the population of the upper adiabatic
    state at +T, the state that continues the initial diabatic one."""
    dt = 2 * t_max / n_steps
    tm = -t_max + dt * (np.arange(n_steps) + 0.5)
    field = np.column_stack([np.full(n_steps, coupling), np.zeros(n_steps),
                             0.5 * sweep_rate * tm])
    u = _ordered_product(two_level_step_propagators(field, dt))

    def adiabatic(t):
        _, v = linalg.eigh(0.5 * sweep_rate * t * SIGMA_Z + coupling * SIGMA_X)
        return v[:, 0], v[:, 1]

    lower_start, _ = adiabatic(-t_max)
    _, upper_end = adiabatic(t_max)
    return float(abs(np.vdot(upper_end, u @ lower_start)) ** 2)


def spin_half_along(theta, phi):
    """Spin-½ state |+n̂⟩ along n̂ = (sinθ cosφ, sinθ sinφ, cosθ) in the gauge
    (cos θ/2, e^{iφ} sin θ/2). Angles in radians; vectorized over phi
    (returns shape (..., 2))."""
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    return np.stack([np.cos(theta / 2) + 0j, np.exp(1j * phi) * np.sin(theta / 2)], axis=-1)


def spin_coherent_state(j, theta, phi):
    """Spin-j state |j, m = j⟩ rotated to point along (θ, φ),
    exp(−iφJ_z) exp(−iθJ_y)|j, j⟩, in the basis m = j … −j: components
    √C(2j, j+m) cos^{j+m}(θ/2) sin^{j−m}(θ/2) e^{−imφ}. Angles in radians;
    vectorized over phi (returns shape (..., 2j+1))."""
    from scipy.special import comb
    dim = int(round(2 * j)) + 1
    m = j - np.arange(dim)
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    amp = (np.sqrt(comb(2 * j, j + m)) * np.cos(theta[..., None] / 2) ** (j + m)
           * np.sin(theta[..., None] / 2) ** (j - m))
    return amp * np.exp(-1j * m * phi[..., None])


def berry_phase_bargmann(states):
    """Discrete Berry phase of a closed loop of states (rows of `states`; the
    loop closes back to states[0]): γ = −arg ∏_k ⟨ψ_k|ψ_{k+1}⟩, in radians,
    in (−π, π]. Gauge invariant: each state appears once as bra and as ket."""
    s = np.asarray(states)
    overlaps = np.einsum("ki,ki->k", s.conj(), np.roll(s, -1, axis=0))
    return float(-np.angle(np.prod(overlaps / np.abs(overlaps))))


def berry_phase_cone(theta, n_points, j=0.5):
    """Discrete Berry phase (radians) of the spin-j coherent state |j, m = j⟩
    carried once around the cone of half-angle θ (n_points equally spaced
    azimuths). The adiabatic limit is −jΩ, Ω = 2π(1 − cos θ), modulo 2π:
    the value is returned in (−π, π], so spin 1 on the equator gives 0 and
    spin 3/2 at θ = π/3 gives +π/2."""
    phis = 2 * np.pi * np.arange(n_points) / n_points
    return berry_phase_bargmann(spin_coherent_state(j, theta, phis))


def rotating_field_phases(omega0, omega, theta, n_steps=20000):
    """Spin ½ in H(t) = (ω₀/2) n̂(t)·σ (ħ = 1), with n̂ on the cone of
    half-angle θ rotating about z at angular frequency ω (rad per time unit).
    Starts in the exactly cyclic state: the eigenvector of the rotating-frame
    Hamiltonian (ω₀n̂(0) − ωẑ)·σ/2 that continues |+n̂(0)⟩. Integrates one
    period T = 2π/ω with exact midpoint steps and returns (total,
    dynamical, geometric, cos θ'): the phases in radians, where the total
    is arg⟨ψ(0)|ψ(T)⟩, the dynamical −∫⟨ψ|H|ψ⟩dt (trapezoid on the step
    grid), the geometric their difference wrapped to (−π, π], and θ' is the
    polar angle of the state's Bloch vector."""
    period = 2 * np.pi / omega
    dt = period / n_steps
    tm = dt * (np.arange(n_steps) + 0.5)
    field = 0.5 * omega0 * np.column_stack([np.sin(theta) * np.cos(omega * tm),
                                            np.sin(theta) * np.sin(omega * tm),
                                            np.full(n_steps, np.cos(theta))])
    steps = two_level_step_propagators(field, dt)
    b_rot = 0.5 * np.array([omega0 * np.sin(theta), 0.0, omega0 * np.cos(theta) - omega])
    _, vecs = linalg.eigh(sum(c * s for c, s in zip(b_rot, PAULI)))
    psi = np.empty((n_steps + 1, 2), complex)
    psi[0] = vecs[:, 1]                            # the upper state, like |+n̂⟩
    for k in range(n_steps):                       # all states are needed for ⟨H⟩
        psi[k + 1] = steps[k] @ psi[k]
    t = dt * np.arange(n_steps + 1)
    sx = 2 * np.real(psi[:, 0].conj() * psi[:, 1])
    sy = 2 * np.imag(psi[:, 0].conj() * psi[:, 1])
    sz = np.abs(psi[:, 0]) ** 2 - np.abs(psi[:, 1]) ** 2
    energy = 0.5 * omega0 * (np.sin(theta) * (np.cos(omega * t) * sx + np.sin(omega * t) * sy)
                             + np.cos(theta) * sz)
    dynamical = -float(np.sum(0.5 * (energy[1:] + energy[:-1])) * dt)
    total = float(np.angle(np.vdot(psi[0], psi[-1])))
    geometric = float(np.angle(np.exp(1j * (total - dynamical))))
    return total, dynamical, geometric, float(sz[0])


def aharonov_bohm_phase(flux, charge=E_CHARGE):
    """Aharonov–Bohm phase qΦ/ħ (radians) for a charge q (C) encircling a
    magnetic flux Φ (Wb). SI units."""
    return charge * np.asarray(flux) / HBAR


def chern_number_lattice(d_vector, n_k=60, band=0):
    """Chern number of one band of a two-band Bloch Hamiltonian H(k) = d(k)·σ
    on the Brillouin zone [−π, π)², by the gauge-invariant plaquette method
    (products of overlaps around each small square, Fukui–Hatsugai–Suzuki).
    `d_vector(kx, ky)` returns the three components (vectorized arrays);
    band 0 is the lower band. Returns a float (an integer up to round-off).
    Fukui–Hatsugai–Suzuki sign: C = (1/2π) Σ arg ∏⟨u|u′⟩, which is minus the
    Berry flux/2π in the convention γ = −arg ∏⟨ψ_k|ψ_{k+1}⟩ of
    berry_phase_bargmann."""
    k = -np.pi + 2 * np.pi * np.arange(n_k) / n_k
    kx, ky = np.meshgrid(k, k, indexing="ij")
    dx, dy, dz = d_vector(kx, ky)
    h = (dx[..., None, None] * SIGMA_X + dy[..., None, None] * SIGMA_Y
         + dz[..., None, None] * SIGMA_Z)
    _, vecs = np.linalg.eigh(h)
    u = vecs[..., band]                                  # shape (n_k, n_k, 2)

    def link(a, b):
        z = np.sum(a.conj() * b, axis=-1)
        return z / np.abs(z)

    u_x = np.roll(u, -1, axis=0)
    u_y = np.roll(u, -1, axis=1)
    u_xy = np.roll(u_x, -1, axis=1)
    flux = np.angle(link(u, u_x) * link(u_x, u_xy) * link(u_xy, u_y) * link(u_y, u))
    return float(flux.sum() / (2 * np.pi))


# ============================================================================
#  Chapter 6 — Scattering Theory in Three Dimensions
# ============================================================================

# --- Chapter 6: scattering theory in three dimensions --------------------------
# Units: ħ = m = 1 model units unless stated (lengths in any unit a, wave
# numbers in 1/a, energies in ħ²/(m a²)); rutherford_cross_section takes
# any consistent units (e.g. MeV and fm with e² = αħc = 1.44 MeV fm).


def radial_phase_shifts(potential, k, l_max, r_max=30.0, n_points=10000, mass=1.0, hbar=1.0):
    """Phase shifts δ_0 … δ_lmax (radians) of a central potential V(r) at wave
    number k, from Numerov integration of u'' = [l(l+1)/r² + 2mV/ħ² − k²]u on
    (0, r_max], all l at once, matched to Riccati–Bessel functions at two
    radii near r_max (where V must be negligible). `potential` is a
    vectorized function of r. Returns δ_l reduced to (−π/2, π/2]. Numerov
    is fourth order in the step h for a smooth V; across a discontinuity
    (a step potential such as the square well) the error is only second
    order, still ~1e-7 at h = 0.002."""
    r, h = np.linspace(0.0, r_max, n_points + 1, retstep=True)
    ls = np.arange(l_max + 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = (ls[None, :] * (ls[None, :] + 1) / r[:, None] ** 2
             + 2 * mass / hbar**2 * np.asarray(potential(r))[:, None] - k**2)   # u'' = w u
    # start from the regular solution u ≈ r^{l+1}(1 + a1 r), a1 = m r V(r)/(ħ²(l+1)) as r → 0
    a1 = mass * r[1] * float(potential(r[1])) / (hbar**2 * (ls + 1))
    u_prev = r[1] ** (ls + 1) * (1 + a1 * r[1])
    u_curr = r[2] ** (ls + 1) * (1 + a1 * r[2])
    c = h * h / 12
    up = 2 * (1 + 5 * c * w)                          # Numerov coefficients, all steps at once
    down = 1 - c * w
    inv = 1 / down
    i1 = n_points - 40
    u_match = None
    for i in range(2, n_points):
        u_prev, u_curr = u_curr, (up[i] * u_curr - down[i - 1] * u_prev) * inv[i + 1]
        if i + 1 == i1:
            u_match = u_curr.copy()
        if i % 64 == 0:                               # rescale large l to avoid overflow
            scale = np.maximum(np.abs(u_curr), 1.0)
            u_prev, u_curr = u_prev / scale, u_curr / scale
            if u_match is not None:
                u_match = u_match / scale
    r1, r2 = r[i1], r[n_points]
    rho = u_curr / u_match
    j1, j2 = special.spherical_jn(ls, k * r1), special.spherical_jn(ls, k * r2)
    y1, y2 = special.spherical_yn(ls, k * r1), special.spherical_yn(ls, k * r2)
    tan_delta = (r2 * j2 - rho * r1 * j1) / (r2 * y2 - rho * r1 * y1)
    return np.arctan(tan_delta)


def hard_sphere_phase_shifts(ka, l_max):
    """Phase shifts of a hard sphere of radius a: tan δ_l = j_l(ka)/y_l(ka).
    Dimensionless ka; returns radians for l = 0 … l_max."""
    ls = np.arange(l_max + 1)
    with np.errstate(over="ignore", invalid="ignore"):
        return np.arctan(special.spherical_jn(ls, ka) / special.spherical_yn(ls, ka))


def partial_wave_amplitude(deltas, k, theta):
    """f(θ) = (1/k) Σ (2l+1) e^{iδ_l} sin δ_l P_l(cos θ), in units of length
    (1/k); vectorized over theta (radians)."""
    deltas = np.asarray(deltas)
    ls = np.arange(deltas.size)
    x = np.cos(np.asarray(theta, dtype=float))
    legendre = special.eval_legendre(ls[:, None], np.atleast_1d(x)[None, :])
    f = ((2 * ls + 1) * np.exp(1j * deltas) * np.sin(deltas)) @ legendre / k
    return f.reshape(np.shape(x))


def partial_wave_cross_section(deltas, k):
    """σ = (4π/k²) Σ (2l+1) sin²δ_l, in units of length²."""
    deltas = np.asarray(deltas)
    ls = np.arange(deltas.size)
    return float(4 * np.pi / k**2 * np.sum((2 * ls + 1) * np.sin(deltas) ** 2))


def integrated_cross_section(amplitude, n_nodes=200):
    """σ = ∫|f|² dΩ for an azimuthally symmetric amplitude f(θ) (a function of
    θ in radians), by Gauss–Legendre quadrature in cos θ. Units of |f|²."""
    x, wts = special.roots_legendre(n_nodes)
    return float(2 * np.pi * np.sum(wts * np.abs(amplitude(np.arccos(x))) ** 2))


def born_amplitude(potential, q, r_max=40.0, n_points=40000, mass=1.0, hbar=1.0):
    """First Born amplitude of a central potential,
    f_B(q) = −(2m/ħ²) ∫₀^∞ r V(r) sin(qr)/q dr, q = 2k sin(θ/2) the momentum
    transfer (1/length). Simpson's rule on (0, r_max]; vectorized over q."""
    from scipy.integrate import simpson
    r = np.linspace(0.0, r_max, n_points + 1)
    q = np.atleast_1d(np.asarray(q, dtype=float))
    with np.errstate(divide="ignore", invalid="ignore"):
        rv = np.nan_to_num(r * np.asarray(potential(r)), nan=0.0, posinf=0.0, neginf=0.0)
    rv[0] = 0.0                                   # r V(r) r sin(qr)/(qr) → 0 at r = 0
    integrand = rv * r * np.sinc(np.outer(q, r) / np.pi)
    return -2 * mass / hbar**2 * simpson(integrand, x=r, axis=-1)


def yukawa_born_amplitude(q, strength, mu, mass=1.0, hbar=1.0):
    """Closed-form Born amplitude of V(r) = g e^{−μr}/r:
    f_B = −2mg/(ħ²(μ² + q²)). Units of length."""
    return -2 * mass * strength / (hbar**2 * (mu**2 + np.asarray(q, dtype=float) ** 2))


def rutherford_cross_section(theta, coupling, energy):
    """Rutherford dσ/dΩ = (Z₁Z₂e²/(4E))² / sin⁴(θ/2); coupling = Z₁Z₂e² and
    energy E in consistent units (MeV fm and MeV give fm² per steradian)."""
    return (coupling / (4 * energy)) ** 2 / np.sin(np.asarray(theta) / 2) ** 4


def square_well_phase_shift(k, depth_k0, radius=1.0):
    """Exact s-wave phase shift (radians, in (−π/2, π/2]) of the attractive well
    V = −ħ²K₀²/(2m) for r < R: tan(kR + δ₀) = (k/k′) tan(k′R), k′² = k² + K₀²."""
    kp = np.sqrt(k**2 + depth_k0**2)
    d = np.arctan(k / kp * np.tan(kp * radius)) - k * radius
    return np.arctan(np.tan(d))


def square_well_scattering_length(depth_k0, radius=1.0):
    """Scattering length of the attractive square well,
    a = R[1 − tan(K₀R)/(K₀R)], in the units of R. Diverges at K₀R = π/2."""
    x = depth_k0 * radius
    return radius * (1 - np.tan(x) / x)


# ============================================================================
#  Chapter 7 — The WKB Approximation and Semiclassical Physics
# ============================================================================

# --- Chapter 7: the WKB approximation and semiclassical physics ----------------
# Units: ħ = m = 1 model units unless stated; the alpha-decay functions use
# MeV, fm and seconds (with ħc = HBARC_MEV_FM and e² = αħc).


@lru_cache(maxsize=None)
def _gauss_legendre_rule(n_nodes):
    """Cached Gauss–Legendre nodes and weights on [−1, 1]."""
    return special.roots_legendre(n_nodes)


def wkb_action(potential, energy, a, b, mass=1.0, hbar=1.0, n_nodes=96, forbidden=False):
    """(1/ħ)∫_a^b |p| dx with |p| = √(2m|E − V|), between two turning points
    a < b, by Gauss–Legendre after x = (a+b)/2 + (b−a)/2·sin φ, which removes
    the square-root endpoint behaviour. forbidden=True integrates
    √(2m(V − E)) (a barrier). Dimensionless (radians)."""
    phi, w = _gauss_legendre_rule(n_nodes)
    phi = phi * np.pi / 2
    x = 0.5 * (a + b) + 0.5 * (b - a) * np.sin(phi)
    diff = np.asarray(potential(x)) - energy
    p = np.sqrt(2 * mass * np.clip(diff if forbidden else -diff, 0.0, None))
    return float(np.sum(w * p * np.cos(phi)) * (np.pi / 2) * 0.5 * (b - a) / hbar)


def turning_points(potential, energy, x_min, x_lo, x_hi):
    """Classical turning points (a, b) of a single well: the roots of
    V(x) = E on either side of the minimum x_min, inside [x_lo, x_hi]."""
    f = lambda x: float(potential(x)) - energy
    return (optimize.brentq(f, x_lo, x_min, xtol=1e-15, rtol=1e-15),
            optimize.brentq(f, x_min, x_hi, xtol=1e-15, rtol=1e-15))


def bohr_sommerfeld_energies(potential, n_levels, x_min, x_lo, x_hi, maslov=0.5,
                             mass=1.0, hbar=1.0, e_max=None):
    """Energies E_n, n = 0 … n_levels−1, of a single well from the
    Bohr–Sommerfeld rule ∮p dx = 2πħ(n + μ), μ = maslov (½ for two smooth
    turning points; μ = 0 gives E₀ = V(x_min)). x_min is the bottom of the
    well and [x_lo, x_hi] must contain both turning points of every level.
    Energy units of V."""
    v0 = float(potential(x_min))

    def loop_action(e):
        a, b = turning_points(potential, e, x_min, x_lo, x_hi)
        return 2 * wkb_action(potential, e, a, b, mass, hbar)

    top = e_max if e_max is not None else min(float(potential(x_lo)), float(potential(x_hi)))
    lo = v0 + 1e-12 * max(1.0, abs(v0))
    levels = []
    for n in range(n_levels):
        target = 2 * np.pi * (n + maslov)
        if target <= loop_action(lo):               # zero action (n + μ = 0): the bottom of the well
            levels.append(v0)
            continue
        levels.append(optimize.brentq(lambda e: loop_action(e) - target,
                                      lo, top - 1e-12 * max(abs(top), 1e-300),
                                      xtol=1e-14, rtol=1e-15))
    return np.array(levels)


def grid_energies(potential, length, n_points, k, mass=1.0, hbar=1.0):
    """Lowest k eigenvalues of −ħ²/(2m) d²/dx² + V on the core's centered
    `grid`, with Dirichlet walls at ±length/2: the second-order
    finite-difference Hamiltonian (as fd_hamiltonian builds it), solved as a
    tridiagonal matrix, then Richardson-extrapolated from n and 2n+1 points
    (the spacing halves), which cancels the O(h²) error. Energy units of V."""
    def lowest(n):
        x, h = grid(n, length)
        t = hbar**2 / (2 * mass * h**2)
        return eigh_tridiagonal(np.asarray(potential(x)) + 2 * t, -t * np.ones(n - 1),
                                select="i", select_range=(0, k - 1))[0]
    return (4 * lowest(2 * n_points + 1) - lowest(n_points)) / 3


def double_well_potential(x, a):
    """V = (x² − a²)²/(8a²): minima at ±a with curvature 1 (ω = 1 for
    m = 1), barrier height a²/8. ħ = m = 1 units."""
    x = np.asarray(x, dtype=float)
    return (x * x - a * a) ** 2 / (8 * a * a)


def double_well_splitting_wkb(a, energy=0.5):
    """The textbook WKB splitting of the double well above,
    ΔE = (ħω/π) exp(−∫|p|dx/ħ) between the inner turning points at
    E = ħω/2. ħ = m = ω = 1. Needs E below the barrier top a²/8, i.e.
    a > 2 for E = ½; otherwise there is no forbidden region (ValueError)."""
    if energy >= a * a / 8:
        raise ValueError(f"energy {energy} is not below the barrier top a^2/8 = {a * a / 8}")
    x0 = np.sqrt(a * a - np.sqrt(8 * a * a * energy))
    return float(np.exp(-wkb_action(lambda x: double_well_potential(x, a), energy, -x0, x0,
                                    forbidden=True)) / np.pi)


def double_well_splitting_instanton(a):
    """Instanton (dilute-gas) splitting of the same double well:
    ΔE = 2ħω √(mωd²/(πħ)) e^{−S₀/ħ} with d = 2a the distance between the
    minima and S₀ = ∫√(2mV)dx = 2a²/3, i.e. ΔE = (4a/√π) e^{−2a²/3}."""
    return float(4 * a / np.sqrt(np.pi) * np.exp(-2 * a * a / 3))


def gamow_exponent(z1, z2, q_mev, radius_fm, mass_mev):
    """2G = (2/ħ)∫_R^b √(2μ(V − Q)) dr for the Coulomb barrier
    V = Z₁Z₂e²/r between the nuclear radius R and the outer turning point
    b = Z₁Z₂e²/Q: 2G = (2√(2μQ)/ħ) b [arccos√x − √(x(1 − x))], x = R/b.
    Q in MeV, R in fm, the reduced mass μc² in MeV. Dimensionless."""
    e2 = ALPHA * HBARC_MEV_FM
    b = z1 * z2 * e2 / q_mev
    x = radius_fm / b
    return 2 * np.sqrt(2 * mass_mev * q_mev) / HBARC_MEV_FM * b * (np.arccos(np.sqrt(x))
                                                                    - np.sqrt(x * (1 - x)))


def alpha_decay_log10_half_life(z_daughter, a_daughter, q_mev, r0_fm=1.2):
    """Gamow-model log₁₀(t½ / s) of an alpha emitter: an alpha particle hitting
    the barrier at the rate v/(2R), each time tunneling with probability
    e^{−2G}, so t½ = ln 2 · (2R/v) e^{2G} and
    log₁₀ t½ = [ln(ln 2) − ln(v/2R) + 2G]/ln 10. R = r0 (A_d^{1/3} + 4^{1/3})
    fm (touching spheres); masses A × 931.494 MeV; nonrelativistic v. A
    one-parameter model: for six emitters from Th-232 to Po-214 it is within
    half a decade of experiment except for Po-210 (N = 126), 1.6 decades off."""
    m_u = 931.494
    mu = 4 * a_daughter * m_u / (4 + a_daughter)
    radius = r0_fm * (a_daughter ** (1 / 3) + 4 ** (1 / 3))
    v = C_LIGHT * np.sqrt(2 * q_mev / mu) * 1e15                  # fm/s
    two_g = gamow_exponent(2, z_daughter, q_mev, radius, mu)
    return (np.log(np.log(2)) - np.log(v / (2 * radius)) + two_g) / np.log(10)


# ============================================================================
#  Chapter 8 — Path Integrals in Quantum Mechanics
# ============================================================================

# --- Chapter 8: path integrals in quantum mechanics -----------------------------
# Units: ħ = m = 1 model units by default (pass mass, hbar, omega to change);
# real times t, imaginary times τ = it and inverse temperatures β = 1/(k_B T)
# all in units of 1/ω.


def free_propagator(xb, xa, t, mass=1.0, hbar=1.0):
    """Free-particle kernel K(x_b, t; x_a, 0) = √(m/(2πiħt)) e^{im(x_b−x_a)²/(2ħt)}
    for t > 0 (units of 1/length). Vectorized over xb, xa."""
    dx = np.asarray(xb, dtype=float) - np.asarray(xa, dtype=float)
    return np.sqrt(mass / (2j * np.pi * hbar * t)) * np.exp(1j * mass * dx**2 / (2 * hbar * t))


def oscillator_classical_action(xb, xa, t, omega=1.0, mass=1.0):
    """Action of the classical oscillator path from x_a at 0 to x_b at t:
    S_cl = mω[(x_a² + x_b²) cos ωt − 2x_a x_b]/(2 sin ωt). Units of
    mass·length²/time (ħ when ħ = m = 1)."""
    s, c = np.sin(omega * t), np.cos(omega * t)
    xa, xb = np.asarray(xa, dtype=float), np.asarray(xb, dtype=float)
    return mass * omega * ((xa**2 + xb**2) * c - 2 * xa * xb) / (2 * s)


def mehler_kernel(xb, xa, t, omega=1.0, mass=1.0, hbar=1.0):
    """Oscillator kernel K(x_b, t; x_a, 0) = √(mω/(2πħ|sin ωt|)) e^{−iπ/4 − iπν/2}
    e^{iS_cl/ħ}, with the Maslov index ν = ⌊ωt/π⌋ (the number of focal points
    passed). Valid for ωt not a multiple of π. Vectorized over xb, xa."""
    nu = np.floor(omega * t / np.pi)
    amp = np.sqrt(mass * omega / (2 * np.pi * hbar * abs(np.sin(omega * t))))
    phase = np.exp(-1j * np.pi / 4 - 1j * np.pi * nu / 2)
    return amp * phase * np.exp(1j * oscillator_classical_action(xb, xa, t, omega, mass) / hbar)


def euclidean_oscillator_kernel(xb, xa, tau, omega=1.0, mass=1.0, hbar=1.0):
    """Imaginary-time kernel ⟨x_b|e^{−τH/ħ}|x_a⟩ of the oscillator (Mehler):
    √(mω/(2πħ sinh ωτ)) exp{−mω[(x_a² + x_b²) cosh ωτ − 2x_a x_b]/(2ħ sinh ωτ)}."""
    s, c = np.sinh(omega * tau), np.cosh(omega * tau)
    xa, xb = np.asarray(xa, dtype=float), np.asarray(xb, dtype=float)
    return (np.sqrt(mass * omega / (2 * np.pi * hbar * s))
            * np.exp(-mass * omega * ((xa**2 + xb**2) * c - 2 * xa * xb) / (2 * hbar * s)))


def time_sliced_kernel(xb, xa, t, n_slices, omega=0.0, gauge_slope=0.0, rule="midpoint",
                       mass=1.0, hbar=1.0):
    """The N-slice path integral K_N(x_b, t; x_a, 0) for L = mẋ²/2 − mω²x²/2
    + λxẋ (λ = gauge_slope, a pure-gauge vector potential in 1D), done
    exactly: every slice is a Gaussian exp{(i/ħ)[A x² + C y² − 2B xy]}
    times √(m/(2πiħε)), and the N − 1 intermediate Fresnel integrals are
    carried out in closed form, one at a time, with the principal square
    root (which tracks the Maslov phase). The potential enters as
    −ε(V(x) + V(y))/2; the vector potential as λ x̄ (y − x) with x̄ the
    midpoint (rule="midpoint") or the prepoint x (rule="prepoint").
    Returns a complex number (units of 1/length)."""
    eps = t / n_slices
    a_s = mass / (2 * eps) - eps * mass * omega**2 / 4
    c_s = a_s
    b_s = mass / (2 * eps)
    if rule == "midpoint":                   # λ(y² − x²)/2
        a_s, c_s = a_s - gauge_slope / 2, c_s + gauge_slope / 2
    elif rule == "prepoint":                 # λx(y − x)
        a_s, b_s = a_s - gauge_slope, b_s - gauge_slope / 2
    else:
        raise ValueError("rule must be 'midpoint' or 'prepoint'")
    pref_s = np.sqrt(mass / (2j * np.pi * hbar * eps))
    a_t, b_t, c_t, pref = a_s, b_s, c_s, pref_s + 0j
    for _ in range(n_slices - 1):
        a = c_t + a_s                                        # coefficient of y²
        pref = pref * pref_s * np.sqrt(1j * np.pi * hbar / (a + 0j))
        a_t, c_t, b_t = a_t - b_t**2 / a, c_s - b_s**2 / a, b_t * b_s / a
    return complex(pref * np.exp(1j / hbar * (a_t * xa**2 + c_t * xb**2 - 2 * b_t * xa * xb)))


def euclidean_transfer_matrix(potential, x, dtau, mass=1.0, hbar=1.0):
    """Symmetric transfer matrix of the discretized Euclidean action on the
    grid x (uniform spacing h): T_ij = h √(m/(2πħΔτ))
    exp{−[m(x_i − x_j)²/(2Δτ) + Δτ(V(x_i) + V(x_j))/2]/ħ}, so that
    Tr Tᴺ ≈ Tr e^{−NΔτH/ħ}. `potential` is a vectorized function of x."""
    x = np.asarray(x, dtype=float)
    h = x[1] - x[0]
    v = np.asarray(potential(x), dtype=float)
    kin = mass * (x[:, None] - x[None, :]) ** 2 / (2 * dtau)
    return h * np.sqrt(mass / (2 * np.pi * hbar * dtau)) * np.exp(
        -(kin + dtau * (v[:, None] + v[None, :]) / 2) / hbar)


def transfer_matrix_spectrum(potential, dtau, length=16.0, n_points=301, k=None, mass=1.0, hbar=1.0):
    """Eigenvalues (descending) of the Euclidean transfer matrix on the core's
    centered grid of n_points in [−length/2, length/2], and the energies
    E_n = −(ħ/Δτ) ln λ_n they imply. Returns (lambdas, energies). The
    kinetic Gaussian of T has width √(ħΔτ/m); the grid spacing h must
    resolve it (rule of thumb h ≲ √(ħΔτ/m)/2), or the rectangle rule fails
    and −(ħ/Δτ) ln λ amplifies the error into O(1) energies (Δτ = 0.001 on
    the default grid would give E₀ = −1.27 for the oscillator). Raises
    ValueError when √(ħΔτ/m) < h."""
    x, h = grid(n_points, length)
    width = np.sqrt(hbar * dtau / mass)
    if width < h:
        raise ValueError(f"the kernel width sqrt(hbar dtau/m) = {width:.4g} is below the grid spacing "
                         f"h = {h:.4g}: refine the grid (n_points) or increase dtau")
    lam = linalg.eigvalsh(euclidean_transfer_matrix(potential, x, dtau, mass, hbar))[::-1]
    if k is not None:
        lam = lam[:k]
    with np.errstate(divide="ignore", invalid="ignore"):   # round-off eigenvalues ≤ 0 give nan
        return lam, -hbar * np.log(lam) / dtau


def transfer_matrix_partition_function(potential, beta, n_slices, length=16.0, n_points=301,
                                       mass=1.0, hbar=1.0):
    """Z = Tr Tᴺ with Δτ = β/N (ħ = 1: β in units of 1/energy), from the
    transfer matrix's eigenvalues: the discretized Euclidean path integral
    over periodic paths x(0) = x(β)."""
    lam, _ = transfer_matrix_spectrum(potential, beta / n_slices, length, n_points, None, mass, hbar)
    lam = lam[lam > 0]
    return float(np.sum(lam**n_slices))


# ============================================================================
#  Chapter 9 — Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects
# ============================================================================

# --- Chapter 9: atomic structure (fine structure, Zeeman, Stark, hyperfine) ---

MC2_EV = M_E * C_LIGHT**2 / EV                     # electron rest energy, eV
RYDBERG_EV = 0.5 * ALPHA**2 * MC2_EV               # infinite-mass Rydberg energy, eV
MU_B_EV_PER_T = sc.physical_constants["Bohr magneton in eV/T"][0]
G_PROTON = sc.physical_constants["proton g factor"][0]
A_ELECTRON = sc.physical_constants["electron mag. mom. anomaly"][0]


def fine_structure_terms(n, l, j, Z=1):
    """The three α² corrections to the Bohr level n of a hydrogen-like ion,
    returned as (relativistic kinetic, spin–orbit, Darwin) in eV, each as a
    first-order expectation value in |n l j⟩ (infinite nuclear mass)."""
    en = -Z**2 * RYDBERG_EV / n**2
    unit = en**2 / MC2_EV                          # E_n²/(mc²)
    rel = -0.5 * unit * (4 * n / (l + 0.5) - 3)
    if l == 0:
        so, darwin = 0.0, 2 * n * unit
    else:
        so = unit * n * (j * (j + 1) - l * (l + 1) - 0.75) / (l * (l + 0.5) * (l + 1))
        darwin = 0.0
    return rel, so, darwin


def fine_structure_energy(n, j, Z=1):
    """E_nj = E_n [1 + (Zα/n)² (n/(j+½) − ¾)] in eV, measured from the
    ionization threshold (infinite nuclear mass). Vectorized over n, j."""
    n = np.asarray(n, dtype=float)
    j = np.asarray(j, dtype=float)
    en = -Z**2 * RYDBERG_EV / n**2
    return en * (1 + (Z * ALPHA / n) ** 2 * (n / (j + 0.5) - 0.75))


def lsj_operators(l, s=0.5):
    """L = (Lx, Ly, Lz) and S = (Sx, Sy, Sz) on the product space of orbital
    l and spin s, basis |m_l⟩⊗|m_s⟩ with m descending; units ħ."""
    lm, sm = angular_momentum_matrices(l), angular_momentum_matrices(s)
    il, is_ = np.eye(int(2 * l + 1)), np.eye(int(round(2 * s + 1)))
    return tuple(np.kron(a, is_) for a in lm), tuple(np.kron(il, a) for a in sm)


def zeeman_hamiltonian(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0):
    """H = ξ L·S + μ_B B (L_z + g_s S_z) on one n l manifold, in eV, for a
    field B (tesla) along z and spin–orbit constant ξ (eV)."""
    lv, sv = lsj_operators(l, s)
    ls = sum(a @ b for a, b in zip(lv, sv))
    return xi_ev * ls + MU_B_EV_PER_T * b_tesla * (lv[2] + g_s * sv[2])


def zeeman_levels(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0):
    """Sorted eigenvalues (eV) of zeeman_hamiltonian; b_tesla may be an array,
    giving shape (len(B), (2l+1)(2s+1))."""
    b = np.atleast_1d(np.asarray(b_tesla, dtype=float))
    out = np.array([linalg.eigvalsh(zeeman_hamiltonian(x, xi_ev, l, s, g_s)) for x in b])
    return out if np.ndim(b_tesla) else out[0]


def zeeman_slopes(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0):
    """dE/dB of each level in units of μ_B (dimensionless), by the
    Hellmann–Feynman theorem ⟨L_z + g_s S_z⟩, sorted by energy at field B."""
    lv, sv = lsj_operators(l, s)
    w, v = linalg.eigh(zeeman_hamiltonian(b_tesla, xi_ev, l, s, g_s))
    mu = lv[2] + g_s * sv[2]
    return np.real(np.einsum("ik,ij,jk->k", v.conj(), mu, v))


def zeeman_weak_field_shift(l, s, j, mj, b_tesla, g_s=2.0):
    """Anomalous-Zeeman shift g_J μ_B B m_j in eV, with the Landé factor
    g_J = [J(J+1)(1 + g_s) + (L(L+1) − S(S+1))(1 − g_s)] / (2J(J+1))
    (lande_g_factor). Zero for J = 0, where m_j = 0."""
    if j == 0:
        return 0.0 * np.asarray(b_tesla, dtype=float)
    return lande_g_factor(j, l, s, g_s) * MU_B_EV_PER_T * np.asarray(b_tesla) * mj


def hydrogen_z_matrix_element(n1, l1, n2, l2, Z=1):
    """⟨n1 l1 m=0| z |n2 l2 m=0⟩ in units of a₀, for l2 = l1 ± 1: the radial
    integral by quadrature times the angular factor ⟨l 0|cos θ|l+1 0⟩ =
    (l+1)/√((2l+1)(2l+3))."""
    if abs(l1 - l2) != 1:
        return 0.0
    lo = min(l1, l2)
    ang = (lo + 1) / np.sqrt((2 * lo + 1) * (2 * lo + 3))
    return ang * radial_dipole_integral(n1, l1, n2, l2, z=Z)     # Chapter 4


def polarizability_1s_pseudospectrum(n_grid=2000, r_max=30.0):
    """Static dipole polarizability of hydrogen 1s (atomic units a₀³, i.e.
    4πε₀a₀³) as the second-order sum α = 2 Σ_k |⟨1s|z|k⟩|²/(E_k − E_1s) over
    the l = 1 eigenstates of a finite-difference radial Hamiltonian in a box
    [0, r_max]: bound states plus a discretized continuum.
    Returns (alpha, energies E_k, contributions) in hartree units."""
    r, h = grid(n_grid, r_max, centered=False)
    e0, u0 = linalg.eigh_tridiagonal(1 / h**2 - 1 / r, -0.5 / h**2 * np.ones(n_grid - 1),
                                     select="i", select_range=(0, 0))
    e1, u1 = linalg.eigh_tridiagonal(1 / h**2 - 1 / r + 1 / r**2, -0.5 / h**2 * np.ones(n_grid - 1))
    radial = (u0[:, 0] * r) @ u1                      # ∫ u_1s r u_k dr (grid-normalized)
    contrib = 2 * (radial**2 / 3) / (e1 - e0[0])      # angular factor |⟨00|cosθ|10⟩|² = 1/3
    return float(contrib.sum()), e1, contrib


def hydrogen_hyperfine_frequency(n=1, reduced_mass=True, anomaly=True):
    """Ground-state-type (s-state) hyperfine splitting of hydrogen in Hz:
    ΔE = (4/3) g_p (m_e/m_p) α⁴ m_e c² / n³, optionally times the reduced-mass
    factor (1 + m_e/m_p)⁻³ and the electron moment (1 + a_e)."""
    de = 4 / 3 * G_PROTON * (M_E / M_P) * ALPHA**4 * MC2_EV / n**3
    if reduced_mass:
        de /= (1 + M_E / M_P) ** 3
    if anomaly:
        de *= 1 + A_ELECTRON
    return de * EV / H_PLANCK


def lamb_shift_s_leading(n, bethe_log):
    """Leading-order (Bethe-type) QED shift of the hydrogen nS level in Hz:
    (4α⁵mc²/(3πn³)) [ln(α⁻²) − ln(k₀/Ry) + 19/30], self-energy plus vacuum
    polarization. bethe_log = ln(k₀/Ry) (2.811769893 for 2S)."""
    de = 4 * ALPHA**5 * MC2_EV / (3 * np.pi * n**3) * (np.log(ALPHA**-2) - bethe_log + 19 / 30)
    return de * EV / H_PLANCK


# ============================================================================
#  Chapter 10 — Open Quantum Systems and Decoherence
# ============================================================================

# --- Chapter 10: open quantum systems (Kraus maps, Lindblad, decoherence) ---
# Qubit convention here: |0⟩ = ground, |1⟩ = excited, σ₋ = |0⟩⟨1|. Units ħ = 1;
# rates and times in any consistent unit (e.g. Γ = 1).

SIGMA_MINUS = np.array([[0, 1], [0, 0]], dtype=complex)   # |0⟩⟨1|, lowers |1⟩ → |0⟩


def apply_kraus(rho, kraus_ops):
    """Φ(ρ) = Σ_k K_k ρ K_k†."""
    return sum(k @ rho @ dagger(k) for k in kraus_ops)


def kraus_amplitude_damping(p):
    """Kraus operators of amplitude damping with decay probability p:
    K₀ = |0⟩⟨0| + √(1−p)|1⟩⟨1|, K₁ = √p |0⟩⟨1|."""
    return [np.array([[1, 0], [0, np.sqrt(1 - p)]], dtype=complex),
            np.sqrt(p) * SIGMA_MINUS]


def kraus_from_unitary(u, env_state, d_sys, d_env):
    """Kraus operators K_k = ⟨k|_E U |e⟩_E of the channel ρ ↦ Tr_E[U(ρ⊗|e⟩⟨e|)U†],
    for U on system ⊗ environment (system first). Returns a list of d_env
    matrices of size d_sys × d_sys."""
    u4 = np.asarray(u).reshape(d_sys, d_env, d_sys, d_env)
    e = np.asarray(env_state)
    return [np.tensordot(u4[:, k, :, :], e, axes=([2], [0])) for k in range(d_env)]


def choi_matrix(channel, d):
    """Choi matrix J = Σ_ij |i⟩⟨j| ⊗ Φ(|i⟩⟨j|) of a linear map Φ on d×d
    matrices (a callable). Φ is completely positive iff J ≥ 0."""
    j = np.zeros((d * d, d * d), dtype=complex)
    for a in range(d):
        for b in range(d):
            e = np.zeros((d, d), dtype=complex)
            e[a, b] = 1
            j += np.kron(e, channel(e))
    return j


def lindblad_superoperator(hamiltonian, jump_ops, rates=None):
    """Matrix 𝓛 with vec(dρ/dt) = 𝓛 vec(ρ) for
    dρ/dt = −i[H, ρ] + Σ_k γ_k (L_k ρ L_k† − ½{L_k†L_k, ρ}),  ħ = 1,
    using row-major vec (ρ.reshape(-1)), so vec(AρB) = (A ⊗ Bᵀ) vec(ρ).
    rates default to 1; a negative rate gives a non-Lindblad generator."""
    h = np.asarray(hamiltonian, dtype=complex)
    d = h.shape[0]
    eye = np.eye(d)
    sup = -1j * (np.kron(h, eye) - np.kron(eye, h.T))
    rates = np.ones(len(jump_ops)) if rates is None else rates
    for g, l in zip(rates, jump_ops):
        l = np.asarray(l, dtype=complex)
        ll = dagger(l) @ l
        sup += g * (np.kron(l, l.conj()) - 0.5 * np.kron(ll, eye) - 0.5 * np.kron(eye, ll.T))
    return sup


def lindblad_rhs(rho, hamiltonian, jump_ops, rates=None):
    """dρ/dt of the master equation (ħ = 1), evaluated directly on matrices."""
    rates = np.ones(len(jump_ops)) if rates is None else rates
    out = -1j * commutator(hamiltonian, rho)
    for g, l in zip(rates, jump_ops):
        out = out + g * (l @ rho @ dagger(l) - 0.5 * anticommutator(dagger(l) @ l, rho))
    return out


def lindblad_propagator(hamiltonian, jump_ops, t, rates=None):
    """The superoperator exp(𝓛t) (row-major vec): ρ(t) = (P @ ρ(0).reshape(-1)).reshape(d, d).
    One matrix exponential serves every initial state."""
    return linalg.expm(lindblad_superoperator(hamiltonian, jump_ops, rates) * t)


def lindblad_evolve(rho0, hamiltonian, jump_ops, times, rates=None):
    """ρ(t) at each of the given increasing times (from t = 0), through the
    exact propagator exp(𝓛 Δt) of the superoperator. Returns (len(times), d, d)."""
    sup = lindblad_superoperator(hamiltonian, jump_ops, rates)
    d = np.asarray(rho0).shape[0]
    v = np.asarray(rho0, dtype=complex).reshape(-1)
    out, t_prev, dt_prev, prop = [], 0.0, None, None
    for t in times:
        dt = t - t_prev
        if dt_prev is None or not np.isclose(dt, dt_prev, rtol=1e-12, atol=1e-15):
            prop, dt_prev = linalg.expm(sup * dt), dt
        v = prop @ v
        out.append(v.reshape(d, d))
        t_prev = t
    return np.array(out)


def lindblad_steady_state(hamiltonian, jump_ops, rates=None):
    """The stationary ρ with 𝓛 vec(ρ) = 0 and Tr ρ = 1 (least squares)."""
    sup = lindblad_superoperator(hamiltonian, jump_ops, rates)
    d = np.asarray(hamiltonian).shape[0]
    a = np.vstack([sup, np.eye(d).reshape(1, -1)])
    b = np.zeros(d * d + 1, dtype=complex)
    b[-1] = 1
    v = linalg.lstsq(a, b)[0]
    rho = v.reshape(d, d)
    return (rho + dagger(rho)) / 2


def driven_two_level_ops(rabi, detuning, gamma, gamma_phi=0.0):
    """(H, jump_ops) of the optical Bloch equations in the rotating frame
    (ħ = 1): H = −Δ|1⟩⟨1| + (Ω/2)σ_x, L₁ = √Γ σ₋, L₂ = √(γ_φ/2) σ_z.
    Frequencies in units of Γ or any common unit."""
    h = -detuning * np.diag([0, 1]).astype(complex) + 0.5 * rabi * SIGMA_X
    jumps = [np.sqrt(gamma) * SIGMA_MINUS]
    if gamma_phi:
        jumps.append(np.sqrt(gamma_phi / 2) * SIGMA_Z)
    return h, jumps


def cavity_annihilation(n_max):
    """Annihilation operator a on the Fock space truncated to n = 0 … n_max−1."""
    return np.diag(np.sqrt(np.arange(1, n_max)), k=1).astype(complex)


def cavity_coherent_state(alpha, n_max):
    """Coherent state |α⟩ in the truncated Fock basis, renormalized."""
    from scipy.special import gammaln
    n = np.arange(n_max)
    c = np.exp(-abs(alpha) ** 2 / 2 - 0.5 * gammaln(n + 1)) * np.power(complex(alpha), n)
    return c / np.linalg.norm(c)


def cat_coherence(rho, alpha_t):
    """Coherence factor c of ρ ∝ |β⟩⟨β| + |−β⟩⟨−β| + c(|β⟩⟨−β| + h.c.),
    β = alpha_t real, from the photon-number parity R = Tr(ρP)/Tr ρ:
    c = (R − e)/(1 − R e), e = exp(−2β²)."""
    parity = np.diag((-1.0) ** np.arange(rho.shape[0]))
    r = np.real(np.trace(rho @ parity) / np.trace(rho))
    e = np.exp(-2 * alpha_t**2)
    return (r - e) / (1 - r * e)


def zeno_survival(n_measurements, total_angle=np.pi):
    """Probability of still finding |0⟩ after a Rabi rotation by total_angle
    about x, interrupted by n projective measurements onto {|0⟩, |1⟩}:
    simulated as n steps of rotation by total_angle/n followed by projection."""
    step = linalg.expm(-0.5j * total_angle / n_measurements * SIGMA_X)
    proj = np.diag([1.0, 0.0]).astype(complex)
    psi = np.array([1.0, 0.0], dtype=complex)
    for _ in range(n_measurements):
        psi = proj @ (step @ psi)
    return float(np.vdot(psi, psi).real)


# ============================================================================
#  Chapter 11 — Quantum Information: Qubits, Gates and Algorithms
# ============================================================================

# --- Chapter 11: quantum information (gates, protocols, algorithms) ---
# Qubit 0 is the most significant (leftmost) factor of the tensor product:
# basis index = Σ_i q_i 2^(n−1−i). States are complex vectors of length 2^n.

GATE_H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
GATE_S = np.diag([1, 1j]).astype(complex)
GATE_T = np.diag([1, np.exp(1j * np.pi / 4)]).astype(complex)
GATE_CNOT = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], dtype=complex)
GATE_CZ = np.diag([1, 1, 1, -1]).astype(complex)
GATE_SWAP = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)


def controlled_phase(phi):
    """Two-qubit controlled phase diag(1, 1, 1, e^{iφ}) (φ in radians)."""
    return np.diag([1, 1, 1, np.exp(1j * phi)]).astype(complex)


def apply_gate(state, gate, targets, n_qubits):
    """Apply a k-qubit gate (2^k × 2^k) to the listed target qubits of an
    n-qubit state vector, by tensor contraction (no 2^n × 2^n matrix)."""
    k = len(targets)
    psi = np.asarray(state, dtype=complex).reshape([2] * n_qubits)
    g = np.asarray(gate, dtype=complex).reshape([2] * (2 * k))
    psi = np.tensordot(g, psi, axes=(list(range(k, 2 * k)), list(targets)))
    return np.moveaxis(psi, list(range(k)), list(targets)).reshape(-1)


def circuit_unitary(gates, n_qubits):
    """The 2^n × 2^n unitary of a gate list [(gate, targets), …] applied in
    order, built column by column from the basis states."""
    dim = 2**n_qubits
    out = np.zeros((dim, dim), dtype=complex)
    for col in range(dim):
        psi = np.zeros(dim, dtype=complex)
        psi[col] = 1
        for g, t in gates:
            psi = apply_gate(psi, g, t, n_qubits)
        out[:, col] = psi
    return out


def teleport(psi):
    """Simulate teleportation of the one-qubit state psi from qubit 0 to
    qubit 2 through the Bell pair (|00⟩+|11⟩)/√2 on qubits 1, 2. Returns a
    list of (m0, m1, probability, Bob's corrected state) for the four
    measurement outcomes; Bob applies X^{m1} then Z^{m0}."""
    bell = np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2)
    state = np.kron(np.asarray(psi, dtype=complex), bell)
    state = apply_gate(state, GATE_CNOT, [0, 1], 3)
    state = apply_gate(state, GATE_H, [0], 3)
    out = []
    for m0 in (0, 1):
        for m1 in (0, 1):
            bob = state.reshape(2, 2, 2)[m0, m1, :]
            prob = float(np.vdot(bob, bob).real)
            bob = bob / np.sqrt(prob)
            if m1:
                bob = SIGMA_X @ bob
            if m0:
                bob = SIGMA_Z @ bob
            out.append((m0, m1, prob, bob))
    return out


def superdense_probabilities():
    """4×4 matrix P[message, outcome] of superdense coding: Alice encodes two
    bits (b0, b1) by Z^{b0} X^{b1} on her half of |Φ⁺⟩, Bob decodes with
    CNOT then H and measures both qubits."""
    bell = np.array([1, 0, 0, 1], dtype=complex) / np.sqrt(2)
    p = np.zeros((4, 4))
    for msg in range(4):
        b0, b1 = msg >> 1, msg & 1
        u = np.linalg.matrix_power(SIGMA_Z, b0) @ np.linalg.matrix_power(SIGMA_X, b1)
        s = apply_gate(bell, u, [0], 2)
        s = apply_gate(apply_gate(s, GATE_CNOT, [0, 1], 2), GATE_H, [0], 2)
        p[msg] = np.abs(s) ** 2
    return p


def deutsch_jozsa_zero_probability(f_values):
    """Probability of measuring |0…0⟩ after H^n, the phase oracle
    (−1)^{f(x)}, and H^n, for f given as its 2^n values (0 or 1)."""
    f = np.asarray(f_values)
    n = int(np.log2(f.size))
    psi = np.zeros(f.size, dtype=complex)
    psi[0] = 1
    for q in range(n):
        psi = apply_gate(psi, GATE_H, [q], n)
    psi = psi * (-1.0) ** f
    for q in range(n):
        psi = apply_gate(psi, GATE_H, [q], n)
    return float(abs(psi[0]) ** 2)


def grover_success(n_qubits, marked, iterations):
    """Probability of measuring a marked item after the given number of
    Grover iterations (phase oracle on `marked`, then inversion about the
    mean), by state-vector simulation from the uniform superposition."""
    dim = 2**n_qubits
    marked = np.atleast_1d(marked)
    psi = np.full(dim, 1 / np.sqrt(dim), dtype=complex)
    sign = np.ones(dim)
    sign[marked] = -1
    for _ in range(iterations):
        psi = sign * psi
        psi = 2 * psi.mean() - psi
    return float(np.sum(np.abs(psi[marked]) ** 2))


def grover_optimal_iterations(n_items, n_marked=1):
    """⌊π/(4θ)⌋ with sin θ = √(M/N): the iteration count that brings the
    state closest to the marked subspace."""
    return int(np.floor(np.pi / (4 * np.arcsin(np.sqrt(n_marked / n_items)))))


def qft_matrix(n_qubits):
    """The quantum Fourier transform F_jk = e^{2πi jk/N}/√N, N = 2^n."""
    dim = 2**n_qubits
    j = np.arange(dim)
    return np.exp(2j * np.pi * np.outer(j, j) / dim) / np.sqrt(dim)


def qft_circuit(n_qubits):
    """The textbook QFT circuit as a gate list: on each qubit j, H then
    controlled phases 2π/2^{k−j+1} from the later qubits k, then the qubit
    order reversed by swaps. n(n+1)/2 H and phase gates, ⌊n/2⌋ swaps."""
    gates = []
    for j in range(n_qubits):
        gates.append((GATE_H, [j]))
        for k in range(j + 1, n_qubits):
            gates.append((controlled_phase(2 * np.pi / 2 ** (k - j + 1)), [k, j]))
    for j in range(n_qubits // 2):
        gates.append((GATE_SWAP, [j, n_qubits - 1 - j]))
    return gates


# ============================================================================
#  Chapter 12 — Relativistic Quantum Mechanics: Klein–Gordon and Dirac
# ============================================================================

# --- Chapter 12: relativistic quantum mechanics (Klein–Gordon and Dirac) ---
# Natural units ħ = c = 1 inside the Dirac matrices (energies and momenta in
# units of the mass when m = 1); hydrogen energies as fractions of mc².

MINKOWSKI_METRIC = np.diag([1.0, -1.0, -1.0, -1.0])


def dirac_gammas(representation="dirac"):
    """The four gamma matrices γ^0…γ^3 as an array of shape (4, 4, 4), in the
    Dirac (standard) representation, γ⁰ = diag(I, −I), γ^i = [[0, σ_i], [−σ_i, 0]],
    or the Weyl (chiral) representation, γ⁰ = [[0, I], [I, 0]], same γ^i."""
    z2 = np.zeros((2, 2), dtype=complex)
    gi = [np.block([[z2, s], [-s, z2]]) for s in PAULI]
    if representation == "dirac":
        g0 = np.block([[SIGMA_0, z2], [z2, -SIGMA_0]])
    elif representation == "weyl":
        g0 = np.block([[z2, SIGMA_0], [SIGMA_0, z2]])
    else:
        raise ValueError(representation)
    return np.array([g0] + gi)


def dirac_gamma5(gammas):
    """γ⁵ = i γ⁰γ¹γ²γ³."""
    return 1j * gammas[0] @ gammas[1] @ gammas[2] @ gammas[3]


def dirac_hamiltonian(p, m, potential=0.0):
    """4×4 Dirac Hamiltonian H = α·p + βm + V (ħ = c = 1, Dirac representation),
    α_i = γ⁰γ^i, β = γ⁰; p is a 3-vector."""
    g = dirac_gammas()
    return sum(p[i] * (g[0] @ g[i + 1]) for i in range(3)) + m * g[0] + potential * np.eye(4)


def dirac_hydrogen_energy(n, j, Z=1, binding=False):
    """Exact Dirac–Coulomb energy (including rest energy) as a fraction of mc²:
    E/mc² = [1 + (Zα/(n − δ))²]^{−1/2}, δ = j + ½ − √((j + ½)² − (Zα)²).
    With binding=True returns 1 − E/mc², computed without cancellation
    (log1p/expm1), for differences at the 10⁻¹⁵ level. nan once Zα > j + ½."""
    n, j = np.asarray(n, dtype=float), np.asarray(j, dtype=float)
    za = Z * ALPHA
    with np.errstate(invalid="ignore"):
        delta = za**2 / (j + 0.5 + np.sqrt((j + 0.5) ** 2 - za**2))
    b = -np.expm1(-0.5 * np.log1p((za / (n - delta)) ** 2))
    return b if binding else 1 - b


def klein_gordon_hydrogen_energy(n, l, Z=1, binding=False):
    """Exact Klein–Gordon (spin-0) Coulomb energy as a fraction of mc²:
    E/mc² = [1 + (Zα)²/(n − l − ½ + √((l + ½)² − (Zα)²))²]^{−1/2};
    binding=True returns 1 − E/mc² without cancellation."""
    n, l = np.asarray(n, dtype=float), np.asarray(l, dtype=float)
    za = Z * ALPHA
    with np.errstate(invalid="ignore"):
        nu = n - l - 0.5 + np.sqrt((l + 0.5) ** 2 - za**2)
    b = -np.expm1(-0.5 * np.log1p(za**2 / nu**2))
    return b if binding else 1 - b


def dirac_step_coefficients(energy, v0, m=1.0, branch="group"):
    """Reflection and transmission (R, T) of a spin-up Dirac plane wave of
    energy E (ħ = c = 1) incident along z on the step V = V₀ θ(z), by
    matching four-spinors at z = 0. The spinors are eigenvectors of the 4×4
    Dirac Hamiltonian (spin-up sector, components 0 and 2); the currents
    are ψ†α_zψ. In the Klein zone V₀ > E + m the transmitted momentum q is
    ambiguous: branch='group' picks the sign that makes the transmitted
    current positive, 'phase' takes q > 0. Returns R, T with R + T = 1;
    (1, 0) in the gap |E − V₀| < m and at its edges V₀ = E ± m, where q = 0
    carries no current."""
    g = dirac_gammas()
    az = g[0] @ g[3]
    sec = [0, 2]

    def spinor(pz, v):
        w, vec = linalg.eigh(dirac_hamiltonian([0, 0, pz], m, v)[np.ix_(sec, sec)])
        u = np.zeros(4, dtype=complex)
        u[sec] = vec[:, int(np.argmin(abs(w - energy)))]
        return u / u[0]

    def current(u):
        return float(np.real(np.vdot(u, az @ u)))

    k = np.sqrt(energy**2 - m**2)
    q2 = (energy - v0) ** 2 - m**2
    if q2 <= 0:                                      # evanescent or q = 0: total reflection
        return 1.0, 0.0
    q = np.sqrt(q2)
    u_in, u_ref = spinor(k, 0.0), spinor(-k, 0.0)
    u_tr = spinor(q, v0)
    if branch == "group" and current(u_tr) < 0:
        u_tr = spinor(-q, v0)
    a = np.array([[u_ref[0], -u_tr[0]], [u_ref[2], -u_tr[2]]])
    b, c = linalg.solve(a, -u_in[sec])
    j_in = current(u_in)
    return abs(b) ** 2 * abs(current(u_ref)) / j_in, abs(c) ** 2 * current(u_tr) / j_in


def dirac_landau_levels(m, qb, n_fock=80):
    """Positive eigenvalues (sorted, ħ = c = 1) of the Dirac Hamiltonian
    α_x π_x + α_y π_y + βm in a uniform field along z, with
    π_x = √(qB/2)(a + a†), π_y = i√(qB/2)(a† − a), [π_x, π_y] = i qB,
    on a Fock space truncated to n_fock levels. Each eigenvector lives on two
    adjacent Fock states; those with most of their weight on the top level
    are dropped. That removes the one truncation artifact, at E = m (built
    on the top state, whose partner is missing), and with it one of the two
    exact eigenvectors of the highest level n = n_fock − 1, so that level
    appears once. The kept levels are exact: √(m² + 2n qB), n = 0 once,
    1 ≤ n < n_fock − 1 twice."""
    a = cavity_annihilation(n_fock)
    px = np.sqrt(qb / 2) * (a + dagger(a))
    py = 1j * np.sqrt(qb / 2) * (dagger(a) - a)
    g = dirac_gammas()
    h = np.kron(px, g[0] @ g[1]) + np.kron(py, g[0] @ g[2]) + m * np.kron(np.eye(n_fock), g[0])
    w, v = linalg.eigh(h)
    top = np.sum(np.abs(v[-4:, :]) ** 2, axis=0)          # weight on Fock level n_fock − 1
    keep = (w > 0) & (top < 0.5)
    return w[keep]


def zitterbewegung_velocity(p, m, times):
    """⟨α_z⟩(t) (velocity in units of c) for the spinor ψ(0) = (1, 0, 0, 0)
    with momentum p along z (ħ = c = 1), evolved with the 4×4 Dirac
    Hamiltonian through the core's evolve(). Vectorized over times."""
    h = dirac_hamiltonian([0, 0, p], m)
    g = dirac_gammas()
    az = g[0] @ g[3]
    psi0 = np.array([1, 0, 0, 0], dtype=complex)
    return np.array([np.real(expectation(az, evolve(h, psi0, t))) for t in np.atleast_1d(times)])
