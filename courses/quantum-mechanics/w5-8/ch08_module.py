# --- Chapter 8: spin one-half --------------------------------------------------
# Spin operators S = (ħ/2)σ; with the default hbar = 1 they are in units of ħ.
# Angles in radians, fields in tesla, gyromagnetic ratios in rad s⁻¹ T⁻¹.

MU_B = sc.physical_constants["Bohr magneton"][0]        # J/T
MU_N = sc.physical_constants["nuclear magneton"][0]     # J/T


def spin_operators(hbar=1.0):
    """(S_x, S_y, S_z) = (ħ/2)(σ_x, σ_y, σ_z) as 2×2 complex matrices."""
    return tuple(0.5 * hbar * s for s in PAULI)


def spin_state(theta, phi):
    """Spin-up state along n̂ = (sin θ cos φ, sin θ sin φ, cos θ):
    |n̂+⟩ = (cos(θ/2), e^{iφ} sin(θ/2)) in the S_z basis. Angles in radians."""
    return np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)])


def bloch_vector(state):
    """Bloch vector (⟨σ_x⟩, ⟨σ_y⟩, ⟨σ_z⟩) of a normalized spinor or a 2×2
    density matrix. Dimensionless, length 1 for a pure state."""
    return np.array([expectation(s, state).real for s in PAULI])


def spin_projector(theta, phi):
    """Projector |n̂+⟩⟨n̂+| = (1 + n̂·σ)/2 for the '+' outcome along n̂ (radians)."""
    n = (np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta))
    return 0.5 * (SIGMA_0 + sum(ni * s for ni, s in zip(n, PAULI)))


def spin_rotation(angle, axis):
    """Rotation of a spinor by `angle` (radians) about the unit vector `axis`,
    R = exp(−i angle n̂·σ/2) = cos(angle/2) − i sin(angle/2) n̂·σ."""
    n = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    n_sigma = sum(ni * s for ni, s in zip(n, PAULI))
    return np.cos(angle / 2) * SIGMA_0 - 1j * np.sin(angle / 2) * n_sigma


def gyromagnetic_ratio(g_factor, magneton):
    """|γ| = |g| μ/ħ in rad s⁻¹ T⁻¹, for a g-factor quoted against a magneton μ
    (MU_B for the electron, MU_N for nucleons, in J/T)."""
    return abs(g_factor) * magneton / HBAR


def larmor_frequency(gamma, field):
    """Larmor precession frequency f = γB/(2π) in Hz, for γ in rad s⁻¹ T⁻¹ and
    B in tesla. Vectorized over the field."""
    return gamma * np.asarray(field) / (2 * np.pi)
