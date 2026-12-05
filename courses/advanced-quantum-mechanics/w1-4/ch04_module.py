# --- Chapter 4: time-dependent perturbation theory, golden rule, sudden limit -
# Model calculations use ħ = 1 (energies and rates in the same arbitrary unit,
# times in its inverse). Hydrogenic functions use atomic units (lengths in a₀,
# energies in hartree). spontaneous_emission_rate is SI.
from scipy import integrate, special
from scipy.integrate import solve_ivp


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
