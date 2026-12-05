# --- Chapter 7: Dirac notation and two-level systems ---------------------------
# Matrices are dimensionless or in the energy unit of the caller; times are in
# ħ/(that unit). With ħ = 1, rates (Ω, Δ) and energies share one unit.


def random_hermitian(n, seed=0):
    """A reproducible random n×n complex Hermitian matrix (GUE-like, entries of
    order 1), from np.random.default_rng(seed). Dimensionless."""
    rng = np.random.default_rng(seed)
    m = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (m + dagger(m)) / 2


def unitary_propagator(hamiltonian, t, hbar=1.0):
    """U(t) = exp(−iHt/ħ) built from the spectral theorem,
    U = Σ_n e^(−iE_n t/ħ) |n⟩⟨n|. H in energy units, t in time units with ħ."""
    w, v = linalg.eigh(hamiltonian)
    return (v * np.exp(-1j * w * t / hbar)) @ dagger(v)


def rabi_hamiltonian(rabi, detuning, hbar=1.0):
    """Two-level Hamiltonian in the rotating frame (rotating-wave approximation),
    H = (ħ/2) [[−Δ, Ω], [Ω, Δ]] in the basis (|g⟩, |e⟩). Ω and Δ are angular
    frequencies (rad per time unit); H is in units of ħ × that rate."""
    return 0.5 * hbar * np.array([[-detuning, rabi], [rabi, detuning]], dtype=complex)


def rabi_probability(t, rabi, detuning):
    """Excited-state probability from |g⟩ at t = 0 (Rabi's formula),
    P(t) = Ω²/(Ω² + Δ²) · sin²(√(Ω² + Δ²) t/2). Vectorized; t in 1/(rate unit)."""
    w = np.sqrt(rabi**2 + detuning**2)
    return rabi**2 / w**2 * np.sin(w * np.asarray(t) / 2) ** 2


def two_level_energies(e1, e2, coupling):
    """Eigenvalues (E₋, E₊) of [[E₁, V], [V*, E₂]]:
    (E₁ + E₂)/2 ∓ √(((E₁ − E₂)/2)² + |V|²). Vectorized; energy units as passed."""
    mean, half = (np.asarray(e1) + e2) / 2, (np.asarray(e1) - e2) / 2
    root = np.sqrt(half**2 + np.abs(coupling) ** 2)
    return mean - root, mean + root


def fix_eigenvector_gauge(vectors):
    """Fix the arbitrary phase of each eigenvector (column): multiply it by the
    phase that makes its largest-magnitude component real and positive.
    Two solvers' outputs can then be compared column by column."""
    v = np.array(vectors, dtype=complex)
    idx = np.argmax(np.abs(v) - 1e-9 * np.arange(v.shape[0])[:, None], axis=0)
    pivots = v[idx, np.arange(v.shape[1])]
    return v * (np.abs(pivots) / pivots)
