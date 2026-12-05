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
