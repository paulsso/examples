from scipy import special

# --- Chapter 1: natural units, the Lorentz group, the √(p² + m²) amplitude ---
# Natural units ħ = c = 1 unless a docstring says otherwise. Four-vectors are
# arrays (..., 4) with components (x⁰, x¹, x², x³); the metric is (+, −, −, −).

METRIC = np.diag([1.0, -1.0, -1.0, -1.0])     # g_{μν} = g^{μν}, signature (+, −, −, −)
HBARC_GEV_FM = HBARC_MEV_FM * 1e-3            # ħc ≈ 0.1973 GeV fm
GEV_INV2_MB = HBARC_GEV_FM**2 * 10.0          # 1 GeV⁻² ≈ 0.3894 mb (1 fm² = 10 mb)
M_E_MEV = sc.physical_constants["electron mass energy equivalent in MeV"][0]  # 0.511 MeV


def compton_wavelength_fm(mass_mev):
    """Reduced Compton wavelength ħ/(mc) = ħc/(mc²) in fm, for a rest energy in MeV."""
    return HBARC_MEV_FM / np.asarray(mass_mev, dtype=float)


def minkowski_dot(a, b):
    """a·b = a⁰b⁰ − a·b for four-vectors stored along the last axis (any units)."""
    a, b = np.asarray(a), np.asarray(b)
    return a[..., 0] * b[..., 0] - np.sum(a[..., 1:] * b[..., 1:], axis=-1)


def boost_matrix(rapidity, direction=(1.0, 0.0, 0.0)):
    """4×4 pure boost Λ^μ_ν with rapidity η (dimensionless, v = tanh η) along
    the unit vector `direction`. Acts on contravariant components x^μ."""
    n = np.asarray(direction, dtype=float)
    n = n / np.linalg.norm(n)
    ch, sh = np.cosh(rapidity), np.sinh(rapidity)
    lam = np.eye(4)
    lam[0, 0] = ch
    lam[0, 1:] = lam[1:, 0] = sh * n
    lam[1:, 1:] += (ch - 1.0) * np.outer(n, n)
    return lam


def rotation_matrix(angle, axis=(0.0, 0.0, 1.0)):
    """4×4 spatial rotation by `angle` (radians) about `axis` (Rodrigues)."""
    n = np.asarray(axis, dtype=float)
    n = n / np.linalg.norm(n)
    k = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    lam = np.eye(4)
    lam[1:, 1:] = np.eye(3) + np.sin(angle) * k + (1 - np.cos(angle)) * (k @ k)
    return lam


def is_lorentz(lam, tol=1e-12):
    """True if Λᵀ g Λ = g to within tol (the defining property of the Lorentz group)."""
    return bool(np.max(np.abs(lam.T @ METRIC @ lam - METRIC)) <= tol)


def velocity_addition(v1, v2):
    """Collinear relativistic velocity addition (v1 + v2)/(1 + v1 v2), in units of c."""
    return (v1 + v2) / (1.0 + v1 * v2)


def boost_rotation_decomposition(lam):
    """Polar decomposition Λ = B R of a proper orthochronous Lorentz matrix into a
    pure boost B (symmetric) and a rotation R. Returns (B, R, rotation angle in rad)."""
    u = lam[:, 0]                      # Λ maps the rest frame (1,0,0,0) to u = γ(1, v)
    gamma, v = u[0], u[1:] / u[0]
    b = boost_matrix(np.arctanh(np.linalg.norm(v)), v) if np.linalg.norm(v) > 0 else np.eye(4)
    binv = METRIC @ b.T @ METRIC        # Λ⁻¹ = g Λᵀ g
    r = binv @ lam
    angle = np.arccos(np.clip((np.trace(r[1:, 1:]) - 1.0) / 2.0, -1.0, 1.0))
    return b, r, float(angle)


def radial_fourier_3d(f, r, pmax, panel=0.25, order=20):
    """(1/(2π² r)) ∫₀^pmax p sin(pr) f(p) dp, the 3D Fourier integral
    ∫ d³p/(2π)³ e^{ip·x} f(|p|) of a radial function, by Gauss–Legendre panels.
    f must be vectorized and may be complex; p and r in natural units."""
    x, w = np.polynomial.legendre.leggauss(order)
    edges = np.arange(0.0, pmax + panel, panel)
    mid, half = 0.5 * (edges[1:] + edges[:-1]), 0.5 * np.diff(edges)
    p = (mid[:, None] + half[:, None] * x[None, :]).ravel()
    wt = (half[:, None] * w[None, :]).ravel()
    return np.sum(wt * p * np.sin(p * r) * f(p)) / (2 * np.pi**2 * r)


def sqrt_hamiltonian_amplitude(t, r, m):
    """U(t, r) = ⟨x|e^{−iHt}|0⟩ for H = √(p² + m²) in 3D (natural units), in
    closed form i m² t K₂(m s)/(2π² s²), s = √(r² − t²). Valid for spacelike
    separation, and for complex t = t − iε (the regulated amplitude)."""
    t = np.asarray(t, dtype=complex)
    s = np.sqrt(r**2 - t**2)
    return 1j * m**2 * t * special.kv(2, m * s) / (2 * np.pi**2 * s**2)


def sqrt_hamiltonian_amplitude_numeric(t, r, m, eps):
    """The same amplitude by direct momentum integration with the convergence
    factor e^{−εE}, E = √(p² + m²): equals U(t − iε, r)."""
    f = lambda p: np.exp(-(eps + 1j * t) * np.sqrt(p**2 + m**2))
    return radial_fourier_3d(f, r, pmax=45.0 / eps)
