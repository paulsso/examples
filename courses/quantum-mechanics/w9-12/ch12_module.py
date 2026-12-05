# --- Chapter 12: identical particles, entanglement and Bell's theorem ---------


def box_orbital(n, x, length=1.0):
    """Infinite-well eigenfunction √(2/L) sin(nπx/L) on [0, L]; x and L in
    the same length unit, ψ in length^(−1/2). Vectorized over x."""
    return np.sqrt(2 / length) * np.sin(n * np.pi * np.asarray(x) / length)


def two_particle_box_state(n1, n2, x, kind, length=1.0):
    """Two-particle wave function ψ(x₁, x₂) on the grid x × x (rows x₁) for
    one particle in box state n1 and one in n2 (n1 ≠ n2):
    'distinguishable' ψ_a(x₁)ψ_b(x₂), 'boson' the symmetric and 'fermion'
    the antisymmetric combination, each /√2. Units length^(−1)."""
    a = box_orbital(n1, x, length)
    b = box_orbital(n2, x, length)
    direct, exchange = np.outer(a, b), np.outer(b, a)
    if kind == "distinguishable":
        return direct
    sign = {"boson": 1.0, "fermion": -1.0}[kind]
    return (direct + sign * exchange) / np.sqrt(2)


def mean_square_separation(psi2, x, h):
    """⟨(x₁ − x₂)²⟩ = ∫∫ |ψ(x₁, x₂)|² (x₁ − x₂)² dx₁ dx₂ on the grid x × x
    with spacing h (in units of length²)."""
    sep2 = (x[:, None] - x[None, :]) ** 2
    return float(np.sum(np.abs(psi2) ** 2 * sep2) * h * h)


def slater_determinant(orbitals, positions):
    """Value of the normalized Slater determinant det[φ_i(x_j)]/√N! for N
    orbitals (callables of one coordinate) at N particle positions. It
    changes sign when two positions are swapped and vanishes when two
    orbitals coincide (Pauli exclusion)."""
    from math import factorial
    mat = np.array([[phi(xj) for xj in positions] for phi in orbitals])
    return float(np.linalg.det(mat)) / np.sqrt(factorial(len(orbitals)))


def schmidt_decomposition(psi, dims):
    """Schmidt form |ψ⟩ = Σ_k s_k |a_k⟩|b_k⟩ of a bipartite pure state with
    subsystem dimensions dims = (d_A, d_B), by the SVD of the d_A × d_B
    coefficient matrix. Returns (s, A, B): coefficients s (descending,
    Σ s² = 1), and the vectors a_k = A[:, k], b_k = B[:, k]."""
    u, s, vh = np.linalg.svd(np.asarray(psi).reshape(dims))
    return s, u, vh.T


def entanglement_entropy(psi, dims):
    """Entanglement entropy S = −Σ s_k² log₂ s_k² of a bipartite pure state,
    in bits (0 for a product state, log₂ d for a maximally entangled one)."""
    p = schmidt_decomposition(psi, dims)[0] ** 2
    p = p[p > 1e-300]
    return float(max(0.0, -np.sum(p * np.log2(p))))


def singlet_state():
    """The two-spin singlet (|↑↓⟩ − |↓↑⟩)/√2 in the basis |↑↑⟩, |↑↓⟩, |↓↑⟩, |↓↓⟩."""
    return np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)


def spin_observable(theta, phi=0.0):
    """n·σ for the unit vector n at polar angle θ and azimuth φ (radians):
    the ±1-valued spin measurement along n, as a 2 × 2 matrix."""
    n = (np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta))
    return sum(c * s for c, s in zip(n, PAULI))


def spin_correlation(state, theta_a, theta_b):
    """E(a, b) = ⟨(a·σ) ⊗ (b·σ)⟩ for two spins measured along directions in
    the x–z plane at angles θ_a, θ_b from z (radians). `state` is a 4-vector
    or a 4 × 4 density matrix. For the singlet E = −cos(θ_a − θ_b)."""
    op = kron(spin_observable(theta_a), spin_observable(theta_b))
    return expectation(op, state).real


def chsh_value(state, a, a2, b, b2):
    """CHSH combination S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′) for
    measurement angles in the x–z plane (radians). Local hidden variables
    give |S| ≤ 2; quantum mechanics reaches 2√2 (Tsirelson)."""
    e = lambda x, y: spin_correlation(state, x, y)
    return e(a, b) - e(a, b2) + e(a2, b) + e(a2, b2)


def chsh_local_strategies():
    """All 16 deterministic local strategies: outcomes (A(a), A(a′), B(b),
    B(b′)) ∈ {±1}⁴, and their CHSH values AB − AB′ + A′B + A′B′. Every local
    hidden-variable model is a mixture of these. Returns a list of
    ((A, A′, B, B′), S)."""
    from itertools import product
    return [((p, q, r, s), p * r - p * s + q * r + q * s)
            for p, q, r, s in product((1, -1), repeat=4)]


def bob_state_after_alice_measures(state, theta):
    """Bob's reduced density matrix after Alice measures her spin along the
    angle θ (x–z plane) and the result is not communicated: Σ_± Tr_A[(P_± ⊗ 1)
    ρ (P_± ⊗ 1)], P_± = (1 ± n·σ)/2. Also returns the two outcome
    probabilities and Bob's two conditional states, as (ρ_B, [p₊, p₋],
    [ρ_B|₊, ρ_B|₋])."""
    state = np.asarray(state)
    rho = np.outer(state, state.conj()) if state.ndim == 1 else state
    probs, conds = [], []
    for sign in (1, -1):
        proj = kron((SIGMA_0 + sign * spin_observable(theta)) / 2, SIGMA_0)
        branch = partial_trace(proj @ rho @ proj, (2, 2), keep=[1])
        p = np.trace(branch).real
        probs.append(p)
        conds.append(branch / p)
    return sum(p * c for p, c in zip(probs, conds)), probs, conds
