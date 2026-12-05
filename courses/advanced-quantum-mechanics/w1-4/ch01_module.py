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
    """True if ρ is Hermitian, has trace 1 and no eigenvalue below −tol."""
    rho = np.asarray(rho)
    hermitian = np.allclose(rho, dagger(rho), atol=tol)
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
