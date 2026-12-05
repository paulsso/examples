# --- Chapter 8: path integrals in quantum mechanics -----------------------------
# Units: ħ = m = 1 model units by default (pass mass, hbar, omega to change);
# real times t, imaginary times τ = it and inverse temperatures β = 1/(k_B T)
# all in units of 1/ω.


def free_propagator(xb, xa, t, mass=1.0, hbar=1.0):
    """Free-particle kernel K(x_b, t; x_a, 0) = √(m/(2πiħt)) e^{im(x_b−x_a)²/(2ħt)}
    for t > 0 (units of 1/length). Vectorized over xb, xa."""
    dx = np.asarray(xb, dtype=float) - np.asarray(xa, dtype=float)
    return np.sqrt(mass / (2j * np.pi * hbar * t)) * np.exp(1j * mass * dx**2 / (2 * hbar * t))


def oscillator_classical_action(xb, xa, t, omega=1.0, mass=1.0):
    """Action of the classical oscillator path from x_a at 0 to x_b at t:
    S_cl = mω[(x_a² + x_b²) cos ωt − 2x_a x_b]/(2 sin ωt). Units of
    mass·length²/time (ħ when ħ = m = 1)."""
    s, c = np.sin(omega * t), np.cos(omega * t)
    xa, xb = np.asarray(xa, dtype=float), np.asarray(xb, dtype=float)
    return mass * omega * ((xa**2 + xb**2) * c - 2 * xa * xb) / (2 * s)


def mehler_kernel(xb, xa, t, omega=1.0, mass=1.0, hbar=1.0):
    """Oscillator kernel K(x_b, t; x_a, 0) = √(mω/(2πħ|sin ωt|)) e^{−iπ/4 − iπν/2}
    e^{iS_cl/ħ}, with the Maslov index ν = ⌊ωt/π⌋ (the number of focal points
    passed). Valid for ωt not a multiple of π. Vectorized over xb, xa."""
    nu = np.floor(omega * t / np.pi)
    amp = np.sqrt(mass * omega / (2 * np.pi * hbar * abs(np.sin(omega * t))))
    phase = np.exp(-1j * np.pi / 4 - 1j * np.pi * nu / 2)
    return amp * phase * np.exp(1j * oscillator_classical_action(xb, xa, t, omega, mass) / hbar)


def euclidean_oscillator_kernel(xb, xa, tau, omega=1.0, mass=1.0, hbar=1.0):
    """Imaginary-time kernel ⟨x_b|e^{−τH/ħ}|x_a⟩ of the oscillator (Mehler):
    √(mω/(2πħ sinh ωτ)) exp{−mω[(x_a² + x_b²) cosh ωτ − 2x_a x_b]/(2ħ sinh ωτ)}."""
    s, c = np.sinh(omega * tau), np.cosh(omega * tau)
    xa, xb = np.asarray(xa, dtype=float), np.asarray(xb, dtype=float)
    return (np.sqrt(mass * omega / (2 * np.pi * hbar * s))
            * np.exp(-mass * omega * ((xa**2 + xb**2) * c - 2 * xa * xb) / (2 * hbar * s)))


def time_sliced_kernel(xb, xa, t, n_slices, omega=0.0, gauge_slope=0.0, rule="midpoint",
                       mass=1.0, hbar=1.0):
    """The N-slice path integral K_N(x_b, t; x_a, 0) for L = mẋ²/2 − mω²x²/2
    + λxẋ (λ = gauge_slope, a pure-gauge vector potential in 1D), done
    exactly: every slice is a Gaussian exp{(i/ħ)[A x² + C y² − 2B xy]}
    times √(m/(2πiħε)), and the N − 1 intermediate Fresnel integrals are
    carried out in closed form, one at a time, with the principal square
    root (which tracks the Maslov phase). The potential enters as
    −ε(V(x) + V(y))/2; the vector potential as λ x̄ (y − x) with x̄ the
    midpoint (rule="midpoint") or the prepoint x (rule="prepoint").
    Returns a complex number (units of 1/length)."""
    eps = t / n_slices
    a_s = mass / (2 * eps) - eps * mass * omega**2 / 4
    c_s = a_s
    b_s = mass / (2 * eps)
    if rule == "midpoint":                   # λ(y² − x²)/2
        a_s, c_s = a_s - gauge_slope / 2, c_s + gauge_slope / 2
    elif rule == "prepoint":                 # λx(y − x)
        a_s, b_s = a_s - gauge_slope, b_s - gauge_slope / 2
    else:
        raise ValueError("rule must be 'midpoint' or 'prepoint'")
    pref_s = np.sqrt(mass / (2j * np.pi * hbar * eps))
    a_t, b_t, c_t, pref = a_s, b_s, c_s, pref_s + 0j
    for _ in range(n_slices - 1):
        a = c_t + a_s                                        # coefficient of y²
        pref = pref * pref_s * np.sqrt(1j * np.pi * hbar / (a + 0j))
        a_t, c_t, b_t = a_t - b_t**2 / a, c_s - b_s**2 / a, b_t * b_s / a
    return complex(pref * np.exp(1j / hbar * (a_t * xa**2 + c_t * xb**2 - 2 * b_t * xa * xb)))


def euclidean_transfer_matrix(potential, x, dtau, mass=1.0, hbar=1.0):
    """Symmetric transfer matrix of the discretized Euclidean action on the
    grid x (uniform spacing h): T_ij = h √(m/(2πħΔτ))
    exp{−[m(x_i − x_j)²/(2Δτ) + Δτ(V(x_i) + V(x_j))/2]/ħ}, so that
    Tr Tᴺ ≈ Tr e^{−NΔτH/ħ}. `potential` is a vectorized function of x."""
    x = np.asarray(x, dtype=float)
    h = x[1] - x[0]
    v = np.asarray(potential(x), dtype=float)
    kin = mass * (x[:, None] - x[None, :]) ** 2 / (2 * dtau)
    return h * np.sqrt(mass / (2 * np.pi * hbar * dtau)) * np.exp(
        -(kin + dtau * (v[:, None] + v[None, :]) / 2) / hbar)


def transfer_matrix_spectrum(potential, dtau, length=16.0, n_points=301, k=None, mass=1.0, hbar=1.0):
    """Eigenvalues (descending) of the Euclidean transfer matrix on the core's
    centered grid of n_points in [−length/2, length/2], and the energies
    E_n = −(ħ/Δτ) ln λ_n they imply. Returns (lambdas, energies)."""
    x, _ = grid(n_points, length)
    lam = linalg.eigvalsh(euclidean_transfer_matrix(potential, x, dtau, mass, hbar))[::-1]
    if k is not None:
        lam = lam[:k]
    with np.errstate(divide="ignore", invalid="ignore"):   # round-off eigenvalues ≤ 0 give nan
        return lam, -hbar * np.log(lam) / dtau


def transfer_matrix_partition_function(potential, beta, n_slices, length=16.0, n_points=301,
                                       mass=1.0, hbar=1.0):
    """Z = Tr Tᴺ with Δτ = β/N (ħ = 1: β in units of 1/energy), from the
    transfer matrix's eigenvalues: the discretized Euclidean path integral
    over periodic paths x(0) = x(β)."""
    lam, _ = transfer_matrix_spectrum(potential, beta / n_slices, length, n_points, None, mass, hbar)
    lam = lam[lam > 0]
    return float(np.sum(lam**n_slices))
