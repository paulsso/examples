# --- Chapter 8: the electromagnetic field and photons -----------------------
# Natural units ħ = c = 1 (Heaviside–Lorentz) unless a function says SI.
import math


def photon_polarizations(k3):
    """Two real transverse polarization 3-vectors ε₁, ε₂ for a photon of
    3-momentum k (any units): orthonormal and ⊥ k (Coulomb gauge). Shape (2, 3)."""
    k = np.asarray(k3, dtype=float)
    khat = k / np.linalg.norm(k)
    trial = np.array([1.0, 0.0, 0.0]) if abs(khat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = trial - (trial @ khat) * khat
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(khat, e1)
    return np.array([e1, e2])


def transverse_projector(k3):
    """P^{ij}(k) = δ^{ij} − k^i k^j/|k|², the Coulomb-gauge polarization sum."""
    k = np.asarray(k3, dtype=float)
    return np.eye(3) - np.outer(k, k) / (k @ k)


def photon_gram_matrix(k3, lorenz_subspace=False):
    """Norm (Gram) matrix ⟨ε'|ε⟩ = −g_{μν} ε'^μ* ε^ν of the one-photon states
    ε^μ a_μ†|0⟩ of covariant (Gupta–Bleuler) quantization, [a_μ, a_ν†] = −g_{μν}.
    With lorenz_subspace=True, restricted to an orthonormal (Euclidean) basis
    of the states obeying k·ε = 0, k = (|k|, k) on shell."""
    gram = -np.diag([1.0, -1.0, -1.0, -1.0])
    if not lorenz_subspace:
        return gram
    k3 = np.asarray(k3, dtype=float)
    k_lower = np.concatenate([[np.linalg.norm(k3)], -k3])   # k_μ
    basis = linalg.null_space(k_lower[None, :])             # 4 × 3, columns ε with k_μ ε^μ = 0
    return basis.T @ gram @ basis


def casimir_mode_sum_finite_part(a, delta):
    """Casimir energy per unit area between ideal plates a distance a apart,
    from the regulated zero-point sum (ħ = c = 1): E(δ)/A = Σ'_{n≥0} f(n) with
    f(n) = (1/2π) ∫_{κ_n}^∞ ω² e^{−δω} dω, κ_n = nπ/a (the n = 0 term, one
    polarization, weighted ½), minus the bulk term 3a/(π²δ⁴). Tends to
    −π²/(720a³) as δ → 0. a and δ in the same length unit; returns energy/area
    in (length)⁻³."""
    n_max = int(60 * a / (np.pi * delta)) + 10
    kappa = np.pi * np.arange(n_max + 1) / a
    g = np.exp(-delta * kappa) * (kappa**2 / delta + 2 * kappa / delta**2 + 2 / delta**3)
    weights = np.ones(n_max + 1)
    weights[0] = 0.5
    total = math.fsum(weights * g / (2 * np.pi))
    return total - 3 * a / (np.pi**2 * delta**4)


def casimir_energy_per_area_si(a):
    """Ideal-plate Casimir energy per area E/A = −π²ħc/(720 a³) in J/m², a in m."""
    return -np.pi**2 * HBAR * C_LIGHT / (720 * np.asarray(a, dtype=float) ** 3)


def casimir_pressure_si(a):
    """Magnitude of the attractive Casimir pressure P = π²ħc/(240 a⁴) in Pa, a in m."""
    return np.pi**2 * HBAR * C_LIGHT / (240 * np.asarray(a, dtype=float) ** 4)
