# --- Chapter 9: angular momentum in three dimensions -------------------------
from scipy import special


def angular_momentum_ladders(j):
    """Raising and lowering matrices (J₊, J₋) for angular momentum j (integer
    or half-integer), in units of ħ. Basis order m = j, j − 1, …, −j, with
    ⟨m + 1|J₊|m⟩ = √(j(j + 1) − m(m + 1)) (Condon–Shortley: real, positive)."""
    two_j = int(round(2 * j))
    if abs(two_j - 2 * j) > 1e-12 or two_j < 0:
        raise ValueError("j must be a non-negative integer or half-integer")
    m = j - np.arange(two_j + 1)                     # j, j-1, ..., -j
    jp = np.zeros((two_j + 1, two_j + 1), dtype=complex)
    for k in range(1, two_j + 1):                    # |m_k> -> |m_k + 1> = |m_{k-1}>
        jp[k - 1, k] = np.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    return jp, dagger(jp)


def angular_momentum_matrices(j):
    """(J_x, J_y, J_z) for angular momentum j as (2j+1)×(2j+1) complex
    matrices in units of ħ, basis m = j, …, −j. For j = ½ these are σ/2."""
    jp, jm = angular_momentum_ladders(j)
    jz = np.diag(j - np.arange(jp.shape[0])).astype(complex)
    return (jp + jm) / 2, (jp - jm) / 2j, jz


def spherical_harmonic(l, m, theta, phi):
    """Y_l^m(θ, φ) with the Condon–Shortley phase; θ is the polar angle and φ
    the azimuth, in radians; dimensionless (normalized on the unit sphere).
    Wraps scipy.special.sph_harm_y(l, m, θ, φ): degree first, polar angle
    first. Vectorized over θ and φ."""
    return special.sph_harm_y(l, m, theta, phi)


def spherical_harmonic_gram(lmax, n_theta=None, n_phi=None):
    """Overlap matrix G[a, b] = ∫ Y_a* Y_b dΩ over all (l, m) with l ≤ lmax,
    by Gauss–Legendre quadrature in cos θ and the trapezoid rule in φ, both
    exact for these integrands at the default sizes. Returns (G, labels),
    labels = [(l, m), …] in order. Dimensionless; G should be the identity."""
    n_theta = n_theta or lmax + 2
    n_phi = n_phi or 2 * lmax + 2
    u, w_u = np.polynomial.legendre.leggauss(n_theta)          # u = cos θ
    phi = 2 * np.pi * np.arange(n_phi) / n_phi
    theta_g, phi_g = np.meshgrid(np.arccos(u), phi, indexing="ij")
    weights = np.outer(w_u, np.full(n_phi, 2 * np.pi / n_phi))
    labels = [(l, m) for l in range(lmax + 1) for m in range(-l, l + 1)]
    ys = np.array([spherical_harmonic(l, m, theta_g, phi_g).ravel() for l, m in labels])
    gram = (ys.conj() * weights.ravel()) @ ys.T
    return gram, labels


def centrifugal_potential(l, r, mass=1.0, hbar=1.0):
    """The centrifugal barrier l(l + 1)ħ²/(2 m r²) of the radial equation,
    in the units of ħ and m (default ħ = m = 1); r > 0, vectorized."""
    return l * (l + 1) * hbar**2 / (2 * mass * np.asarray(r, dtype=float) ** 2)


def radial_levels_uniform(potential, l, r_max, n, k=5, mass=1.0, hbar=1.0):
    """Lowest k energies of the radial equation for u(r) = r R(r),
        −ħ²/(2m) u″ + [V(r) + l(l+1)ħ²/(2mr²)] u = E u,  u(0) = u(r_max) = 0,
    on n uniform interior points of (0, r_max) with the core's
    fd_hamiltonian (second order). `potential` is a callable V(r). Units of
    ħ and m (default ħ = m = 1). Returns (energies, eigenvectors, r, h)."""
    r, h = grid(n, r_max, centered=False)
    v = potential(r) + centrifugal_potential(l, r, mass, hbar)
    ham = fd_hamiltonian(v, h, mass, hbar)              # tridiagonal: use the fast solver
    w, vec = linalg.eigh_tridiagonal(np.diag(ham), np.diag(ham, 1),
                                     select="i", select_range=(0, k - 1))
    return w, vec / np.sqrt(h), r, h


def vector_model_angle(l, m):
    """The 'cone' half-angle arccos(m/√(l(l+1))) between L and the z axis in
    the vector model, in radians. It is never zero for l > 0."""
    return np.arccos(m / np.sqrt(l * (l + 1)))
