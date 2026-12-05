# --- Chapter 5: the harmonic oscillator ---------------------------------------
# Oscillator units throughout: ħ = m = ω = 1, so lengths are in units of
# √(ħ/(mω)), momenta in √(ħmω), energies in ħω and times in 1/ω.

from scipy import special


def ladder_operators(n_levels):
    """Truncated annihilation and creation matrices (a, a†) in the number
    basis |0⟩ … |n_levels − 1⟩: a|n⟩ = √n |n−1⟩. Dimensionless."""
    a = np.diag(np.sqrt(np.arange(1, n_levels, dtype=float)), k=1).astype(complex)
    return a, dagger(a)


def oscillator_xp_matrices(n_levels):
    """Truncated position and momentum matrices in the number basis,
    x = (a + a†)/√2 and p = i(a† − a)/√2, in oscillator units
    (x in √(ħ/mω), p in √(ħmω))."""
    a, ad = ladder_operators(n_levels)
    return (a + ad) / np.sqrt(2), 1j * (ad - a) / np.sqrt(2)


def oscillator_energy(n, omega=1.0, hbar=1.0):
    """E_n = ħω(n + ½). Vectorized over n; units of ħ·ω as passed
    (ħω in oscillator units with the defaults)."""
    return hbar * omega * (np.asarray(n, dtype=float) + 0.5)


def hermite_function(n, x):
    """Normalized oscillator eigenfunction ψ_n(x) = (2ⁿ n! √π)^(−1/2) H_n(x) e^(−x²/2),
    x in units of √(ħ/mω). Vectorized over x; computed by the stable
    three-term recurrence ψ_{k+1} = √(2/(k+1)) x ψ_k − √(k/(k+1)) ψ_{k−1},
    so it does not overflow for large n."""
    x = np.asarray(x, dtype=float)
    prev = np.zeros_like(x)
    cur = np.pi ** -0.25 * np.exp(-x**2 / 2)
    for k in range(n):
        prev, cur = cur, np.sqrt(2 / (k + 1)) * x * cur - np.sqrt(k / (k + 1)) * prev
    return cur


def coherent_state(alpha, n_levels):
    """Number-basis amplitudes of the coherent state |α⟩ = e^(−|α|²/2) Σ αⁿ/√n! |n⟩,
    truncated to n_levels levels (dimensionless; renormalize if the tail matters)."""
    n = np.arange(n_levels)
    log_mag = n * np.log(abs(alpha) + 1e-300) - 0.5 * special.gammaln(n + 1) - abs(alpha) ** 2 / 2
    return np.exp(log_mag) * np.exp(1j * n * np.angle(alpha))


def coherent_wavefunction(alpha, x):
    """Position-space coherent state ψ_α(x) = π^(−1/4) exp(−(x − x₀)²/2 + i p₀ x − i x₀p₀/2),
    x₀ = √2 Re α, p₀ = √2 Im α, in oscillator units. Vectorized over x."""
    x = np.asarray(x, dtype=float)
    alpha = complex(alpha)
    x0, p0 = np.sqrt(2) * alpha.real, np.sqrt(2) * alpha.imag
    return np.pi ** -0.25 * np.exp(-((x - x0) ** 2) / 2 + 1j * p0 * x - 0.5j * x0 * p0)


def fd_oscillator_levels(n_points, length, k=4):
    """Lowest k eigenvalues of the finite-difference H = p²/2 + x²/2 on
    n_points interior points of the box [−L/2, L/2] (oscillator units).
    Returns (energies, h)."""
    x, h = grid(n_points, length)
    w, _ = eigenstates(fd_hamiltonian(x**2 / 2, h), k=k)
    return w, h
