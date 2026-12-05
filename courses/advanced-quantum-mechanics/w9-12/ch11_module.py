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
