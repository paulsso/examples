# --- Chapter 11: perturbation theory and the variational principle -----------
from scipy import integrate, optimize


def oscillator_basis_xp(size, omega=1.0):
    """Position and momentum matrices x = (a + a†)/√(2Ω), p = i√(Ω/2)(a† − a)
    in the first `size` number states of an oscillator of frequency Ω
    (ħ = m = 1). Products such as x⁴ are exact in the upper-left block only:
    build them at size + 4 and truncate."""
    x, p = oscillator_xp_matrices(size)        # Chapter 5, frequency 1
    return x.real / np.sqrt(omega), p * np.sqrt(omega)


def quartic_oscillator_levels(lam, omega2=1.0, size=120, basis_omega=None, k=4):
    """Lowest k levels of H = p²/2 + ω²x²/2 + λx⁴ (ħ = m = 1) by exact
    diagonalization in a truncated oscillator basis of frequency Ω
    (default: Ω = 1, or Ω = λ^(1/3) when ω² = 0, the pure quartic). Matrix
    products are built at size + 4 so the kept block is exact."""
    if basis_omega is None:
        basis_omega = 1.0 if omega2 > 0 else 2 * lam ** (1 / 3)
    x, p = oscillator_basis_xp(size + 4, basis_omega)
    x2 = x @ x
    ham = (p @ p).real / 2 + omega2 * x2 / 2 + lam * x2 @ x2
    return linalg.eigvalsh(ham[:size, :size])[:k]


def rayleigh_schrodinger_series(h0_diag, v, order, state=0):
    """Energy coefficients E⁽⁰⁾ … E⁽ᵒʳᵈᵉʳ⁾ of non-degenerate Rayleigh–
    Schrödinger perturbation theory for H = H₀ + λV, H₀ diagonal with
    entries h0_diag, by the standard recursion (intermediate normalization
    ⟨state|ψ⁽ᵏ⁾⟩ = 0 for k ≥ 1):
        E⁽ᵏ⁾ = ⟨0|V|ψ⁽ᵏ⁻¹⁾⟩,
        ψ⁽ᵏ⁾ = (E₀ − H₀)⁻¹ Q [V ψ⁽ᵏ⁻¹⁾ − Σ_(j=1..k) E⁽ʲ⁾ ψ⁽ᵏ⁻ʲ⁾].
    Units are those of H. Exact if the basis holds every state the series
    reaches (for x⁴ at order k: number states up to 4k)."""
    h0 = np.asarray(h0_diag, dtype=float)
    e0 = h0[state]
    denom = e0 - h0
    denom[state] = np.inf                      # Q: project out the unperturbed state
    psi = [np.eye(h0.size)[state]]
    energies = [e0]
    for k in range(1, order + 1):
        energies.append(float(psi[0] @ v @ psi[k - 1]))
        rhs = v @ psi[k - 1] - sum(energies[j] * psi[k - j] for j in range(1, k + 1))
        psi.append(rhs / denom)
    return np.array(energies)


def gaussian_trial_energy(a, lam, omega2=1.0):
    """⟨H⟩ for H = p²/2 + ω²x²/2 + λx⁴ (ħ = m = 1) in the normalized trial
    state ψ ∝ e^(−a x²): ⟨p²⟩/2 = a/2, ⟨x²⟩ = 1/(4a), ⟨x⁴⟩ = 3/(16a²), so
        E(a) = a/2 + ω²/(8a) + 3λ/(16a²).  Vectorized over a."""
    a = np.asarray(a, dtype=float)
    return a / 2 + omega2 / (8 * a) + 3 * lam / (16 * a**2)


def gaussian_variational_ground(lam, omega2=1.0):
    """Minimize gaussian_trial_energy over the width parameter a > 0.
    Returns (a*, E*) — E* is an upper bound to the true ground energy."""
    res = optimize.minimize_scalar(lambda la: gaussian_trial_energy(np.exp(la), lam, omega2),
                                   bracket=(-3.0, 0.0, 3.0), tol=1e-12)
    return float(np.exp(res.x)), float(res.fun)


def hydrogen_z_matrix_element(n1, l1, m1, n2, l2, m2):
    """⟨n1 l1 m1|z|n2 l2 m2⟩ for hydrogen in units of a₀, by quadrature: the
    radial integral ∫ R₁ R₂ r³ dr (quad) times the angular integral
    ∫ Y₁* cos θ Y₂ dΩ (Gauss–Legendre in cos θ, trapezoid in φ)."""
    if m1 != m2:
        return 0.0
    radial = integrate.quad(lambda r: hydrogen_radial_function(n1, l1, r)
                            * hydrogen_radial_function(n2, l2, r) * r**3, 0, np.inf)[0]
    u, w = np.polynomial.legendre.leggauss(l1 + l2 + 4)
    phi = 2 * np.pi * np.arange(2 * (abs(m1) + 2)) / (2 * (abs(m1) + 2))
    th, ph = np.meshgrid(np.arccos(u), phi, indexing="ij")
    ang = np.sum(np.conj(spherical_harmonic(l1, m1, th, ph)) * np.cos(th)
                 * spherical_harmonic(l2, m2, th, ph) * w[:, None]) * 2 * np.pi / phi.size
    return float(radial * ang.real)


def stark_matrix_n2():
    """The matrix of z (units of a₀) in the degenerate n = 2 shell of
    hydrogen, basis (2s, 2p₀, 2p₊₁, 2p₋₁). Degenerate perturbation theory
    diagonalizes e·F·z in this block (linear Stark effect)."""
    basis = [(2, 0, 0), (2, 1, 0), (2, 1, 1), (2, 1, -1)]
    return np.array([[hydrogen_z_matrix_element(*a, *b) for b in basis] for a in basis])


def helium_variational_energy(zeta, z=2):
    """⟨H⟩ in hartree for a helium-like atom (nuclear charge Z) with the
    trial ψ = φ_ζ(r₁)φ_ζ(r₂), φ_ζ a hydrogenic 1s orbital of exponent ζ:
        E(ζ) = ζ² − 2Zζ + 5ζ/8   (kinetic, nuclear, electron repulsion).
    The minimum is at ζ = Z − 5/16. ζ = Z gives first-order perturbation
    theory, −Z² + 5Z/8."""
    return zeta**2 - 2 * z * zeta + 5 * zeta / 8


def hartree_potential(r, dx, density):
    """Electrostatic potential (hartree, r in a₀) of a spherical charge
    distribution with radial density ρ(r) (∫ ρ dr = 1, e.g. ρ = u²) on a
    log grid from log_grid:  V(r) = (1/r)∫₀ʳ ρ dr′ + ∫ᵣ^∞ ρ/r′ dr′."""
    w = density * r * dx                                    # ρ dr on the log grid
    inner = np.cumsum(w) - w / 2
    outer = np.cumsum((w / r)[::-1])[::-1] - w / (2 * r)
    return inner / r + outer


def helium_hartree(z=2, n=4000, r_min=1e-10, iterations=40, tol=1e-12):
    """Self-consistent Hartree (= Hartree–Fock for the 1s² ground state)
    energy of a two-electron atom, in hartree, on the log grid: each 1s
    electron moves in −Z/r plus the Hartree potential of the other. Returns
    (E_total, orbital energy ε, iterations used); E = 2ε − J, J = ∫ρ V_H dr.
    The error is O(dx²) from the grid; extrapolate in n for more digits."""
    r, dx = log_grid(n, r_min)
    v_h = np.zeros(n)
    e_old = 0.0
    for it in range(1, iterations + 1):
        eps, u, _, _ = radial_levels_log(lambda rr, vh=v_h: -z / rr + vh, 0, k=1, n=n,
                                         r_min=r_min, shift=-z**2)
        rho = u[:, 0] ** 2
        v_h = hartree_potential(r, dx, rho)
        e_tot = 2 * eps[0] - float(np.sum(rho * v_h * r) * dx)
        if abs(e_tot - e_old) < tol:
            break
        e_old = e_tot
    return e_tot, float(eps[0]), it


def quartic_ground_state_on_grid(lam, omega2=1.0, n=3000, length=12.0):
    """Ground state of H = p²/2 + ω²x²/2 + λx⁴ (ħ = m = 1) from the core's
    finite-difference Hamiltonian on n points of [−L/2, L/2] (error O(h²)).
    Returns (x, h, ψ, E₀) with Σ ψ² h = 1 and ψ > 0."""
    x, h = grid(n, length)
    ham = fd_hamiltonian(omega2 * x**2 / 2 + lam * x**4, h)
    w, v = linalg.eigh_tridiagonal(np.diag(ham), np.diag(ham, 1), select="i", select_range=(0, 0))
    psi = v[:, 0] / np.sqrt(h)
    return x, h, psi * np.sign(psi[n // 2]), float(w[0])
