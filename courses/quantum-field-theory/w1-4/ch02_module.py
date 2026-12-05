# --- Chapter 2: classical fields on a lattice, Noether charges, T^{μν} --------
# Natural units ħ = c = 1. Lattice spacing a and mass m in the same units
# (lengths in 1/m when m = 1). Fields are complex arrays on a periodic chain.


def lattice_kg_stiffness(n, a, m, periodic=True):
    """n×n matrix K of the chain of masses and springs that discretizes the
    Klein–Gordon field: φ̈ = −Kφ with K = (2/a² + m²)·1 − (1/a²)(shift + shift⁻¹).
    Periodic ring by default, fixed (Dirichlet) ends otherwise. Units 1/length²."""
    k = (2.0 / a**2 + m**2) * np.eye(n) - (np.eye(n, k=1) + np.eye(n, k=-1)) / a**2
    if periodic:
        k[0, -1] = k[-1, 0] = -1.0 / a**2
    return k


def lattice_kg_dispersion(k, a, m):
    """Lattice Klein–Gordon dispersion ω(k) = √(m² + (2/a)² sin²(ka/2)), natural units."""
    return np.sqrt(m**2 + (2.0 / a * np.sin(np.asarray(k) * a / 2.0)) ** 2)


def lattice_laplacian(phi, a):
    """Periodic second difference (φ_{j+1} − 2φ_j + φ_{j−1})/a²."""
    return (np.roll(phi, -1) - 2.0 * phi + np.roll(phi, 1)) / a**2


def lattice_field_force(phi, a, m, lam):
    """−∂H/∂φ* for the complex scalar with V = m²|φ|² + (λ/4)|φ|⁴:
    ∇²φ − m²φ − (λ/2)|φ|²φ on the periodic lattice."""
    force = lattice_laplacian(phi, a) - m**2 * phi
    return force - 0.5 * lam * np.abs(phi) ** 2 * phi if lam else force


def lattice_field_energy(phi, v, a, m, lam):
    """Noether energy H = a Σ_j [ |φ̇|² + |φ_{j+1} − φ_j|²/a² + m²|φ|² + (λ/4)|φ|⁴ ]
    of the complex lattice field (v = φ̇), natural units."""
    grad = (np.roll(phi, -1) - phi) / a
    dens = np.abs(v) ** 2 + np.abs(grad) ** 2 + m**2 * np.abs(phi) ** 2 + 0.25 * lam * np.abs(phi) ** 4
    return float(a * np.sum(dens))


def lattice_field_charge(phi, v, a):
    """U(1) Noether charge Q = a Σ_j i(φ*φ̇ − φφ̇*) = −2a Σ_j Im(φ*φ̇)
    (positive for positive-frequency e^{−iωt} fields)."""
    return float(-2.0 * a * np.sum(np.imag(np.conj(phi) * v)))


def leapfrog_field(phi, v, dt, nsteps, a, m, lam, record_every=0):
    """Velocity-Verlet (kick–drift–kick) evolution of the complex lattice field.
    Returns (phi, v) after nsteps, and, if record_every > 0, the arrays of
    energy and charge sampled every record_every steps (including t = 0)."""
    phi, v = np.array(phi, dtype=complex), np.array(v, dtype=complex)
    energies, charges = [], []
    f = lattice_field_force(phi, a, m, lam)
    for step in range(nsteps):
        if record_every and step % record_every == 0:
            energies.append(lattice_field_energy(phi, v, a, m, lam))
            charges.append(lattice_field_charge(phi, v, a))
        v += 0.5 * dt * f
        phi += dt * v
        f = lattice_field_force(phi, a, m, lam)
        v += 0.5 * dt * f
    if record_every:
        energies.append(lattice_field_energy(phi, v, a, m, lam))
        charges.append(lattice_field_charge(phi, v, a))
        return phi, v, np.array(energies), np.array(charges)
    return phi, v


def em_field_strength(dA):
    """F_{μν} = ∂_μA_ν − ∂_νA_μ from the 4×4 gradient dA[μ, ν] = ∂_μ A_ν (lower indices)."""
    dA = np.asarray(dA, dtype=float)
    return dA - dA.T


def em_canonical_stress_tensor(dA):
    """Canonical Noether tensor of L = −¼F²: T_c^{μν} = −F^{μλ} ∂^ν A_λ + ¼ g^{μν} F_{αβ}F^{αβ}
    (upper indices; natural Heaviside–Lorentz units). Not symmetric, not gauge invariant."""
    g = METRIC
    f_low = em_field_strength(dA)
    f_up = g @ f_low @ g
    d_up = g @ np.asarray(dA, dtype=float)          # ∂^ν A_λ as [ν, λ]
    return -f_up @ d_up.T + 0.25 * g * np.sum(f_low * f_up)


def em_belinfante_stress_tensor(dA):
    """Belinfante (symmetric, gauge-invariant) tensor
    T^{μν} = F^{μλ} F_λ^{ ν} + ¼ g^{μν} F_{αβ}F^{αβ}; T^{00} = ½(E² + B²), T^{0i} = (E × B)^i."""
    g = METRIC
    f_low = em_field_strength(dA)
    f_up = g @ f_low @ g
    return f_up @ f_low @ g + 0.25 * g * np.sum(f_low * f_up)


def em_gradient_for_fields(e_field, b_field):
    """A gradient dA[μ, ν] = ∂_μA_ν of a static potential with uniform E and B:
    A⁰ = −E·x, A = ½ B × x (so E = −∇A⁰ − ∂_t A and B = ∇ × A)."""
    e, b = np.asarray(e_field, float), np.asarray(b_field, float)
    d_up = np.zeros((4, 4))                          # d_up[μ, ν] = ∂_μ A^ν
    d_up[1:, 0] = -e
    eps = np.zeros((3, 3, 3))
    eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1.0
    eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1.0
    # A^j = ½ ε_{jkl} B_k x_l  ⇒  ∂_l A^j = ½ ε_{jkl} B_k
    d_up[1:, 1:] = 0.5 * np.einsum("jkl,k->lj", eps, b)
    return d_up @ METRIC                             # lower the second index
