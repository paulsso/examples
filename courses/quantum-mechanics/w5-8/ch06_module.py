# --- Chapter 6: scattering in one dimension -----------------------------------
# Model units ħ = m = 1 by default; pass mass and hbar (SI, energies in J,
# lengths in m) for physical problems. Plane waves e^{±ikx}, k = √(2m(E − V))/ħ.

from scipy import integrate


def _scattering_wavenumber(energy, potential, mass, hbar):
    """k = √(2m(E − V))/ħ, imaginary (i κ, κ > 0) where E < V."""
    return np.sqrt(2 * mass * (np.asarray(energy, dtype=complex) - potential)) / hbar


def step_amplitudes(energy, v0, mass=1.0, hbar=1.0):
    """Reflection and transmission amplitudes (r, t) of the step V = 0 (x < 0),
    V = v0 (x > 0) for a wave e^{ik₁x} incident from the left:
    r = (k₁ − k₂)/(k₁ + k₂), t = 2k₁/(k₁ + k₂). Complex; vectorized over energy."""
    k1, k2 = _scattering_wavenumber(energy, 0.0, mass, hbar), _scattering_wavenumber(energy, v0, mass, hbar)
    return (k1 - k2) / (k1 + k2), 2 * k1 / (k1 + k2)


def step_coefficients(energy, v0, mass=1.0, hbar=1.0):
    """Reflection and transmission probabilities (R, T) of the potential step,
    with the flux factor T = (k₂/k₁)|t|² (T = 0 below the step). Vectorized."""
    r, t = step_amplitudes(energy, v0, mass, hbar)
    k1, k2 = _scattering_wavenumber(energy, 0.0, mass, hbar), _scattering_wavenumber(energy, v0, mass, hbar)
    return np.abs(r) ** 2, np.real(k2) / np.real(k1) * np.abs(t) ** 2


def barrier_transmission(energy, v0, width, mass=1.0, hbar=1.0):
    """Closed-form transmission probability of the rectangular barrier V = v0
    on [0, width] (V = 0 outside), for any E > 0: the sinh² form below the top,
    the sin² form above it, and 1/(1 + m v0 a²/(2ħ²)) at E = v0. Vectorized."""
    e = np.asarray(energy, dtype=float)
    q2 = 2 * mass * (e - v0) / hbar**2                     # q² (> 0 above, < 0 below)
    qa = np.sqrt(np.abs(q2)) * width
    with np.errstate(divide="ignore", invalid="ignore"):
        s = np.where(q2 < 0, np.sinh(qa) ** 2, np.sin(qa) ** 2)
        inv = 1 + v0**2 * s / (4 * e * np.abs(e - v0))
    at_top = 1 + mass * v0 * width**2 / (2 * hbar**2)
    return 1 / np.where(q2 == 0, at_top, inv)


def transfer_matrix_scattering(energy, edges, potentials, mass=1.0, hbar=1.0):
    """(R, T) for a piecewise-constant potential by transfer matrices.
    edges: the M interface positions x₁ < … < x_M; potentials: the M + 1 region
    values V₀ (x < x₁), …, V_M (x > x_M). Matches ψ and ψ′ at every edge.
    The energy must differ from every V_j. Scalar energy; units as passed."""
    edges = np.asarray(edges, dtype=float)
    k = _scattering_wavenumber(energy, np.asarray(potentials, dtype=float), mass, hbar)

    a, b = 1.0 + 0j, 0.0j                     # outgoing wave only on the right
    for j in range(len(edges) - 1, -1, -1):   # walk the matching leftwards
        x, kl, kr = edges[j], k[j], k[j + 1]
        psi = a * np.exp(1j * kr * x) + b * np.exp(-1j * kr * x)            # ψ at the edge
        dpsi = 1j * kr * (a * np.exp(1j * kr * x) - b * np.exp(-1j * kr * x))  # ψ′ at the edge
        a = 0.5 * (psi + dpsi / (1j * kl)) * np.exp(-1j * kl * x)           # invert the 2×2
        b = 0.5 * (psi - dpsi / (1j * kl)) * np.exp(1j * kl * x)            # matching matrix
    a_in, b_out = a, b
    r = abs(b_out / a_in) ** 2
    t = (k[-1].real / k[0].real) * abs(1 / a_in) ** 2 if k[-1].real > 0 else 0.0
    return float(r), float(t)


def wkb_transmission(energy, x, potential, mass=1.0, hbar=1.0):
    """WKB tunneling estimate T ≈ exp(−2∫κ dx), κ = √(2m(V − E))/ħ, integrated
    (trapezoid rule) over the forbidden region of the sampled potential V(x)."""
    kappa = np.sqrt(2 * mass * np.clip(np.asarray(potential) - energy, 0.0, None)) / hbar
    return float(np.exp(-2 * integrate.trapezoid(kappa, x)))
