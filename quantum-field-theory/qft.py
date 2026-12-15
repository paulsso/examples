"""qft.py — the shared code of the An Introduction to Quantum Field Theory course.

The chapter notebooks (notebooks/chNN-*.ipynb) import this module, and
theory_examples.py checks every number THEORY.md quotes through it.
Units: SI where constants appear; model units (ħ = m = 1, or natural
units) inside the calculations, as each function's docstring says.
"""

# ============================================================================
#  Shared core: constants, grids, Hamiltonians, time evolution, spins.
#  Chapter functions follow below, one block per chapter.
# ============================================================================

import numpy as np
from scipy import constants as sc
import functools
import itertools
import math
import warnings
from fractions import Fraction

from scipy import integrate, linalg, optimize, special

# --- Physical constants (CODATA 2022, via scipy.constants) ------------------
HBAR = sc.hbar                 # J s
H_PLANCK = sc.h                # J s
C_LIGHT = sc.c                 # m/s
K_B = sc.k                     # J/K
E_CHARGE = sc.e                # C
M_E = sc.m_e                   # kg
M_P = sc.m_p                   # kg
ALPHA = sc.fine_structure      # ≈ 1/137.036
EV = sc.eV                     # J per eV
A0 = sc.physical_constants["Bohr radius"][0]                  # m
HARTREE_EV = sc.physical_constants["Hartree energy in eV"][0]  # ≈ 27.211 eV
HBARC_MEV_FM = sc.hbar * sc.c / (1e6 * sc.eV) * 1e15          # ≈ 197.327 MeV fm


# --- Grids and Hamiltonians (units ħ = m = 1 unless stated) ------------------
def grid(n, length, centered=True):
    """n equally spaced interior points of a box of the given length.
    Returns (x, h). With centered=True the box is [-L/2, L/2]."""
    h = length / (n + 1)
    x = h * np.arange(1, n + 1) - (length / 2 if centered else 0.0)
    return x, h


def fd_hamiltonian(potential, h, mass=1.0, hbar=1.0):
    """Second-order finite-difference H = -ħ²/(2m) d²/dx² + V on a uniform
    grid with Dirichlet walls. `potential` is the array V(x_i). Dense."""
    v = np.asarray(potential, dtype=float)
    n = v.size
    t = hbar**2 / (2 * mass * h**2)
    return np.diag(v + 2 * t) - t * np.eye(n, k=1) - t * np.eye(n, k=-1)


def eigenstates(hamiltonian, k=None, h=None):
    """Lowest k eigenvalues and eigenvectors (columns) of a Hermitian matrix.
    With the grid spacing h, eigenvectors are normalized so sum |ψ|² h = 1."""
    w, v = linalg.eigh(hamiltonian)
    if k is not None:
        w, v = w[:k], v[:, :k]
    if h is not None:
        v = v / np.sqrt(h)
    return w, v


def evolve(hamiltonian, psi0, t, hbar=1.0):
    """ψ(t) = exp(-iHt/ħ) ψ(0) through the eigendecomposition of H."""
    w, v = linalg.eigh(hamiltonian)
    return v @ (np.exp(-1j * w * t / hbar) * (v.conj().T @ psi0))


def norm_on_grid(psi, h):
    return float(np.sum(np.abs(psi) ** 2) * h)


# --- Linear algebra helpers ---------------------------------------------------
def dagger(a):
    return np.conj(np.transpose(a))


def commutator(a, b):
    return a @ b - b @ a


def anticommutator(a, b):
    return a @ b + b @ a


def kron(*ops):
    out = np.array([[1.0 + 0j]])
    for op in ops:
        out = np.kron(out, op)
    return out


def expectation(op, state):
    """⟨ψ|A|ψ⟩ for a state vector, or Tr(ρA) for a density matrix."""
    state = np.asarray(state)
    if state.ndim == 1:
        return complex(np.vdot(state, op @ state))
    return complex(np.trace(state @ op))


def partial_trace(rho, dims, keep):
    """Reduced density matrix of the subsystems listed in `keep`."""
    dims = list(dims)
    n = len(dims)
    rho = np.asarray(rho).reshape(dims + dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    for count, i in enumerate(sorted(trace_out, reverse=True)):
        m = n - count  # current number of subsystems
        rho = np.trace(rho, axis1=i, axis2=i + m)
    d = int(np.prod([dims[i] for i in keep]))
    return rho.reshape(d, d)


# --- Spin ½ -------------------------------------------------------------------
SIGMA_0 = np.eye(2, dtype=complex)
SIGMA_X = np.array([[0, 1], [1, 0]], dtype=complex)
SIGMA_Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
SIGMA_Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = (SIGMA_X, SIGMA_Y, SIGMA_Z)

# ============================================================================
#  Chapter 1 — Why Fields: Relativity, Causality and Natural Units
# ============================================================================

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
    the unit vector `direction`. Acts on contravariant components x^μ. Applied
    to a particle at rest it sets it moving with velocity +v n (active
    reading); read as a change of frame, x' = Λx gives t' = γ(t + v n·x), the
    coordinates of an observer moving with velocity −v n (passive reading)."""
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


# ============================================================================
#  Chapter 2 — Classical Field Theory and Noether's Theorem
# ============================================================================

# --- Chapter 2: classical fields on a lattice, Noether charges, T^{μν} --------
# Natural units ħ = c = 1. Lattice spacing a and mass m in the same units
# (lengths in 1/m when m = 1). Fields are complex arrays on a periodic chain.


def lattice_kg_stiffness(n, a, m, periodic=True):
    """n×n matrix K of the chain of masses and springs that discretizes the
    Klein–Gordon field: φ̈ = −Kφ with K = (2/a² + m²)·1 − (1/a²)(shift + shift⁻¹).
    Periodic ring by default (correct for every n ≥ 1: a ring of one site has
    K = m², of two sites a doubled bond), fixed (Dirichlet) ends otherwise.
    Units 1/length²."""
    eye = np.eye(n)
    if periodic:
        hops = np.roll(eye, 1, axis=0) + np.roll(eye, -1, axis=0)
    else:
        hops = np.eye(n, k=1) + np.eye(n, k=-1)
    return (2.0 / a**2 + m**2) * eye - hops / a**2


def lattice_kg_dispersion(k, a, m):
    """Lattice Klein–Gordon dispersion ω(k) = √(m² + (2/a)² sin²(ka/2)), natural units."""
    return np.sqrt(m**2 + (2.0 / a * np.sin(np.asarray(k) * a / 2.0)) ** 2)


def lattice_laplacian(phi, a):
    """Periodic second difference (φ_{j+1} − 2φ_j + φ_{j−1})/a²."""
    return (np.roll(phi, -1) - 2.0 * phi + np.roll(phi, 1)) / a**2


def lattice_field_force(phi, a, m, lam):
    """The right-hand side of the equation of motion φ̈_j = −(1/a) ∂H/∂φ_j* for the
    complex lattice scalar with H of lattice_field_energy (V = m²|φ|² + (λ/4)|φ|⁴):
    (∇²φ − m²φ − (λ/2)|φ|²φ)_j, with ∇² the periodic second difference."""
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


# ============================================================================
#  Chapter 3 — Canonical Quantization of the Free Scalar Field
# ============================================================================

# --- Chapter 3: the quantized chain, Fock space and the Casimir energy --------
# Natural units ħ = c = 1; lattice quantities in units of the spacing a, or
# with the length L of the box set to 1, as each docstring says.


def chain_zero_point_energy(stiffness):
    """Ground-state energy E₀ = ½ Σ_k ω_k of the quantized chain φ̈ = −Kφ,
    from the normal-mode frequencies ω_k = √(eigenvalues of K). Eigenvalues within
    rounding of zero (|ω²| ≤ n·ε_machine·max ω²) are set to 0, so the zero mode of
    a massless ring, which rounding leaves at ±10⁻¹⁶, counts as ω = 0 exactly
    instead of giving NaN or 10⁻⁸. Units of 1/length."""
    w2 = linalg.eigvalsh(stiffness)
    w2[np.abs(w2) <= w2.size * np.finfo(float).eps * np.abs(w2).max()] = 0.0
    return 0.5 * float(np.sum(np.sqrt(w2)))


def chain_fock_hamiltonian(stiffness, nmax):
    """H = Σ_j ½π_j² + ½ Σ_ij K_ij φ_i φ_j for a chain of n unit-mass oscillators,
    written in the truncated Fock basis of the uncoupled sites (nmax levels each):
    φ_j = (b_j + b_j†)/√(2Ω_j), π_j = i√(Ω_j/2)(b_j† − b_j), Ω_j = √K_jj.
    Returns a dense real symmetric (nmax^n)² matrix (ħ = 1)."""
    k = np.asarray(stiffness, dtype=float)
    n = k.shape[0]
    om = np.sqrt(np.diag(k))
    b = np.diag(np.sqrt(np.arange(1.0, nmax)), 1)
    num = np.diag(np.arange(nmax, dtype=float))
    x = b + b.T                                   # √(2Ω) φ on one site
    eye = np.eye(nmax)

    def site(op, j):
        return kron(*[op if i == j else eye for i in range(n)]).real

    h = sum(om[j] * site(num + 0.5 * eye, j) for j in range(n))   # diagonal terms are exact
    for i in range(n):
        for j in range(i + 1, n):
            ops = [eye] * n
            ops[i], ops[j] = x, x
            h = h + k[i, j] * kron(*ops).real / (2.0 * np.sqrt(om[i] * om[j]))
    return h


def casimir_lattice_energy(n, a=1.0):
    """Zero-point energy of the massless chain with n interior sites and fixed
    ends, L = (n + 1)a, by diagonalizing K. Natural units, energy in 1/a."""
    return chain_zero_point_energy(lattice_kg_stiffness(n, a, 0.0, periodic=False))


def casimir_lattice_closed_form(n, a=1.0):
    """Closed form of the same sum, ½Σ_j (2/a) sin(jπ/(2(n+1))) = (1/(2a))[cot(πa/(4L)) − 1]."""
    length = (n + 1) * a
    return (1.0 / np.tan(np.pi * a / (4.0 * length)) - 1.0) / (2.0 * a)


def casimir_cutoff_energy(length, eps):
    """E(L, ε) = ½ Σ_n ω_n e^{−εω_n}, ω_n = nπ/L: the regulated zero-point energy of a
    massless field between Dirichlet points a distance L apart (natural units),
    summed term by term up to n = 60L/(πε), where the damping e^{−εω_n} has
    fallen below e^{−60} ≈ 10⁻²⁶."""
    t = eps * np.pi / length
    n = np.arange(1, int(60.0 / t) + 2, dtype=float)
    return float(0.5 * np.pi / length * np.sum(n * np.exp(-n * t)))


def casimir_cutoff_finite_part(length, eps):
    """E(L, ε) minus its divergent bulk term L/(2πε²); tends to −π/(24L) as ε → 0."""
    return casimir_cutoff_energy(length, eps) - length / (2.0 * np.pi * eps**2)


# ============================================================================
#  Chapter 4 — Causality, Propagators and the Feynman iε
# ============================================================================

# --- Chapter 4: correlators, the commutator and propagators -------------------
# Natural units ħ = c = 1; t, r in 1/m when m = 1. D(x) = ⟨0|φ(x)φ(0)|0⟩.


def wightman_function(t, r, m):
    """D(t, r) = ⟨0|φ(t, x)φ(0)|0⟩ of the free scalar of mass m > 0 (natural units):
    m K₁(m s)/(4π² s), s = √(r² − t²). Exact for spacelike (t, r); for complex
    t = t − iε it is the regulated function, analytic in the lower half t-plane."""
    t = np.asarray(t, dtype=complex)
    s = np.sqrt(r**2 - t**2)
    return m * special.kv(1, m * s) / (4 * np.pi**2 * s)


def wightman_equal_time_numeric(r, m):
    """D(0, r) by numerical k-integration: (1/(4π² r)) ∫₀^∞ (p/E) sin(pr) dp, with
    E = √(p² + m²). The massless part ∫ sin(pr) dp = 1/r (Abel limit) is done
    analytically and the decaying rest, ∫ (p/E − 1) sin(pr) dp, by QUADPACK's
    Fourier quadrature (QAWF)."""
    rest, _ = integrate.quad(lambda p: p / np.sqrt(p * p + m * m) - 1.0, 0.0, np.inf,
                             weight="sin", wvar=r, limlst=200)
    return (1.0 / r + rest) / (4 * np.pi**2 * r)


def pauli_jordan_numeric(t, r, m, eps):
    """⟨0|[φ(t, x), φ(0)]|0⟩ regulated by e^{−εE}, by numerical k-integration:
    −2i ∫ d³p/((2π)³ 2E) e^{ip·x} sin(Et) e^{−εE}. Equals D(t − iε, r) − D(−t − iε, r)."""
    f = lambda p: -1j * np.sin(np.sqrt(p**2 + m**2) * t) * np.exp(-eps * np.sqrt(p**2 + m**2)) \
        / np.sqrt(p**2 + m**2)
    return radial_fourier_3d(f, r, pmax=45.0 / eps)


def pauli_jordan(t, r, m):
    """The ε → 0 commutator ⟨0|[φ(t, x), φ(0)]|0⟩ off the light cone: zero for
    r > |t|, and +i sgn(t) m J₁(mσ)/(4πσ), σ = √(t² − r²), inside it."""
    t, r = np.asarray(t, float), np.asarray(r, float)
    sigma = np.sqrt(np.maximum(t**2 - r**2, 1e-300))
    inside = 1j * np.sign(t) * m * special.j1(m * sigma) / (4 * np.pi * sigma)
    return np.where(t**2 > r**2, inside, 0.0 + 0.0j)


def mode_propagator(t, omega, eps, kind="feynman"):
    """Closed-form Green's functions of one field mode, G(t) = ∫ dk₀/(2π) e^{−ik₀t} G̃(k₀),
    at finite ε (natural units; ε has units of ω² for feynman, of ω otherwise):
      feynman  G̃ = i/(k₀² − ω² + iε)     → e^{−iω'|t|}/(2ω'),  ω'² = ω² − iε, Im ω' ≤ 0
      retarded G̃ = i/((k₀ + iε)² − ω²)   → −i θ(t) e^{−εt} sin(ωt)/ω
      advanced G̃ = i/((k₀ − iε)² − ω²)   → +i θ(−t) e^{εt} sin(ωt)/ω.
    The Feynman root is the one with non-positive imaginary part, so the formula
    is the real-axis integral for both signs of ε: for ε > 0 it is the principal
    root and the function decays; for ε < 0 it is minus the principal root and the
    formula gives the anti-Feynman function −G_F(t)* (taken at |ε|), which also
    decays. All three satisfy (d²/dt² + ω²) G = −i δ(t) as ε → 0."""
    t = np.asarray(t, dtype=float)
    if kind == "feynman":
        w = np.sqrt(omega**2 - 1j * eps + 0j)
        w = np.where(w.imag > 0, -w, w)           # the root with Im w <= 0
        return np.exp(-1j * w * np.abs(t)) / (2 * w)
    if kind == "retarded":
        return np.where(t > 0, -1j * np.exp(-eps * np.abs(t)) * np.sin(omega * t) / omega, 0.0)
    if kind == "advanced":
        return np.where(t < 0, 1j * np.exp(-eps * np.abs(t)) * np.sin(omega * t) / omega, 0.0)
    raise ValueError(kind)


def mode_propagator_numeric(t, omega, eps, kind="feynman"):
    """The same Green's function by numerical k₀-integration along the real axis,
    with no contour: QUADPACK on [−K, K] (the near-poles at ±ω flagged) plus the
    1/k₀² tails by Fourier quadrature (QAWF). t is a float. Reliable (agrees with
    the closed forms to 1e-9) for |eps| ≥ 1e-3 in units of ω² (feynman) or ω;
    below that the peaks at ±ω are too narrow for the quadrature, which returns
    wrong values (at t = 1, ω = 1, ε = 1e-4: Im −0.58 instead of −0.42), so a
    warning is issued."""
    if abs(eps) < 1e-3:
        warnings.warn(f"mode_propagator_numeric: |eps| = {abs(eps):g} < 1e-3 is below the "
                      "reliable range of the quadrature; use mode_propagator", RuntimeWarning, stacklevel=2)
    if kind == "feynman":
        gt = lambda k: 1j / (k * k - omega**2 + 1j * eps)
    else:
        s = 1j * eps if kind == "retarded" else -1j * eps
        gt = lambda k: 1j / ((k + s) ** 2 - omega**2)
    cut = 4.0 * omega + 10.0

    def fourier(part, trig):        # ∫_{−∞}^{∞} part(G̃(k)) trig(kt) dk
        g = lambda k: part(gt(k))
        mid, _ = integrate.quad(lambda k: g(k) * trig(k * t), -cut, cut, points=[-omega, omega],
                                limit=500, epsabs=1e-13, epsrel=1e-12)
        if t == 0.0:
            return mid + 2 * integrate.quad(lambda k: 0.5 * (g(k) + g(-k)), cut, np.inf)[0] \
                if trig is np.cos else mid
        w = "cos" if trig is np.cos else "sin"
        right = integrate.quad(g, cut, np.inf, weight=w, wvar=abs(t))[0]
        left = integrate.quad(lambda k: g(-k), cut, np.inf, weight=w, wvar=abs(t))[0]
        sign = 1.0 if (trig is np.cos or t > 0) else -1.0
        return mid + sign * (right + (left if trig is np.cos else -left))

    cos_part = fourier(np.real, np.cos) + 1j * fourier(np.imag, np.cos)
    sin_part = fourier(np.real, np.sin) + 1j * fourier(np.imag, np.sin)
    return (cos_part - 1j * sin_part) / (2 * np.pi)


# ============================================================================
#  Chapter 5 — Interacting Fields, Wick's Theorem and Feynman Diagrams
# ============================================================================

# --- Chapter 5: interacting fields, Wick's theorem, Feynman diagrams ---------



def phi4_zero_dim_coefficient(n):
    """Coefficient c_n of λⁿ in the zero-dimensional φ⁴ "partition function"
    Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!}/√(2π) = Σ c_n λⁿ, as an exact Fraction:
    c_n = (−1)ⁿ (4n − 1)!! / (4!ⁿ n!). Dimensionless."""
    n = int(n)
    double_fact = 1
    for k in range(4 * n - 1, 0, -2):
        double_fact *= k
    return Fraction((-1) ** n * double_fact, 24**n * math.factorial(n))


def phi4_zero_dim_partition(lam):
    """Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!}/√(2π) by adaptive quadrature (λ ≥ 0).
    Dimensionless; vectorized over λ."""
    def one(l):
        f = lambda x: math.exp(-0.5 * x * x - l * x**4 / 24.0)
        val, _ = integrate.quad(f, -np.inf, np.inf, epsabs=1e-14, epsrel=1e-13)
        return val / math.sqrt(2 * math.pi)
    return np.vectorize(one, otypes=[float])(lam)


def phi4_zero_dim_partition_bessel(lam):
    """The same Z(λ) in closed form, λ > 0:
    Z = ½√(12/λ) e^{3/(4λ)} K_{1/4}(3/(4λ)) / √(2π). Dimensionless; vectorized."""
    lam = np.asarray(lam, dtype=float)
    z = 3.0 / (4.0 * lam)
    return 0.5 * np.sqrt(12.0 / lam) * special.kve(0.25, z) / math.sqrt(2 * math.pi)


def phi4_zero_dim_partial_sums(lam, n_max):
    """Partial sums S_N = Σ_{n=0}^{N} c_n λⁿ for N = 0 … n_max (array of length
    n_max + 1). Dimensionless."""
    terms = np.array([float(phi4_zero_dim_coefficient(n)) * lam**n for n in range(n_max + 1)])
    return np.cumsum(terms)


def phi4_optimal_truncation(lam, n_max=60):
    """Optimal truncation of the asymptotic series: the order n* of the smallest
    term |c_n λⁿ| (n ≥ 1), that term, and the partial sum S_{n*−1} that stops
    just before it. Returns (n_star, smallest_term, partial_sum). The error of
    S_{n*−1} is below the smallest term, but S_{n*} itself can be marginally
    better (at λ = 0.1: n* = 15, S_14 is off by 2.25e-8 and S_15 by 2.18e-8)."""
    terms = np.array([abs(float(phi4_zero_dim_coefficient(n))) * lam**n for n in range(n_max + 1)])
    n_star = int(np.argmin(terms[1:]) + 1)
    return n_star, float(terms[n_star]), float(phi4_zero_dim_partial_sums(lam, n_star - 1)[-1])


def _wick_matchings(items):
    """All perfect matchings (Wick contractions) of a list of field labels."""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for i in range(len(rest)):
        for tail in _wick_matchings(rest[:i] + rest[i + 1:]):
            yield [(first, rest[i])] + tail


@functools.lru_cache(maxsize=None)
def _phi4_wick_classes(n_vertices, n_external):
    """Cached core of phi4_wick_diagrams: ((canonical edges, count), …),
    largest count first."""
    # node ids: externals 0 … E−1, vertices E … E+n−1; one entry per field
    fields = list(range(n_external)) + [n_external + v for v in range(n_vertices) for _ in range(4)]
    names = [f"e{i}" for i in range(n_external)] + [f"v{v}" for v in range(n_vertices)]
    relabel = [list(range(n_external)) + [n_external + q for q in p]
               for p in itertools.permutations(range(n_vertices))]
    classes = {}
    for matching in _wick_matchings(list(range(len(fields)))):
        pairs = [(fields[a], fields[b]) for a, b in matching]
        key = min(tuple(sorted((min(r[a], r[b]), max(r[a], r[b])) for a, b in pairs)) for r in relabel)
        classes[key] = classes.get(key, 0) + 1
    out = [(tuple((names[a], names[b]) for a, b in key), count) for key, count in classes.items()]
    return tuple(sorted(out, key=lambda kv: (-kv[1], kv[0])))


def phi4_wick_diagrams(n_vertices, n_external):
    """Enumerate every Wick contraction of ⟨φ(x₁)…φ(x_E) (φ⁴)ⁿ⟩ and group the
    contractions into Feynman diagrams (graphs with labelled external points
    and unlabelled vertices). Returns a list of dicts, one per diagram:
      'edges'     — the canonical multigraph, tuple of (a, b) with 'e0', … for
                    external points and 'v0', … for vertices;
      'count'     — number of contractions giving this diagram;
      'weight'    — count/(4!ⁿ n!) as a Fraction = 1/S (S the symmetry factor);
      'connected' — True if the graph is connected;
      'vacuum_free' — True if every vertex is joined to an external point.
    Practical for 4n + E ≤ 14."""
    classes = _phi4_wick_classes(int(n_vertices), int(n_external))
    norm = 24**n_vertices * math.factorial(n_vertices)
    out = []
    for edges, count in classes:
        nodes = {f"e{i}" for i in range(n_external)} | {f"v{v}" for v in range(n_vertices)}
        adj = {x: set() for x in nodes}
        for a, b in edges:
            adj[a].add(b)
            adj[b].add(a)

        def component(start):
            seen, stack = {start}, [start]
            while stack:
                for y in adj[stack.pop()]:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
            return seen
        start = "e0" if n_external else "v0"
        connected = component(start) == nodes if nodes else True
        reach = set().union(*(component(f"e{i}") for i in range(n_external))) if n_external else set()
        vacuum_free = all(f"v{v}" in reach for v in range(n_vertices))
        out.append({"edges": edges, "count": count, "weight": Fraction(count, norm),
                    "connected": connected, "vacuum_free": vacuum_free})
    return out


# ============================================================================
#  Chapter 6 — Scattering: The S-Matrix, LSZ and Cross Sections
# ============================================================================

# --- Chapter 6: the S-matrix, phase space and cross sections ----------------
# Natural units ħ = c = 1, metric (+, −, −, −). Four-vectors are arrays whose
# last axis is (E, p_x, p_y, p_z).

GEV2_TO_MB = GEV_INV2_MB                       # 1 GeV⁻² in mb (≈ 0.3894), Chapter 1's constant


def kallen(a, b, c):
    """Källén triangle function λ(a, b, c) = a² + b² + c² − 2ab − 2bc − 2ca
    (arguments are squared masses, GeV² → GeV⁴). Vectorized."""
    return a * a + b * b + c * c - 2 * a * b - 2 * b * c - 2 * c * a


def cm_momentum(sqrt_s, m1, m2):
    """|p*| of either particle in the CM frame of a two-body state of invariant
    mass √s: √λ(s, m₁², m₂²)/(2√s). Energies in GeV (or any unit)."""
    s = np.asarray(sqrt_s, dtype=float) ** 2
    return np.sqrt(kallen(s, m1 * m1, m2 * m2)) / (2 * np.sqrt(s))


def two_body_phase_space(sqrt_s, m1, m2):
    """Lorentz-invariant two-body phase space ∫dΠ₂ = |p*|/(4π√s) for
    distinguishable particles. Dimensionless in natural units."""
    return cm_momentum(sqrt_s, m1, m2) / (4 * np.pi * np.asarray(sqrt_s, dtype=float))


def two_body_phase_space_mc(sqrt_s, m1, m2, rapidity=0.0, n=2_000_000, eps=0.01, seed=1):
    """Monte Carlo estimate of ∫dΠ₂ = ∫d³p₁/((2π)³2E₁) d³p₂/((2π)³2E₂) (2π)⁴δ⁴(P − p₁ − p₂)
    in a frame where the pair moves along z with the given rapidity. The δ³ is
    used to set p₂ = P − p₁; the remaining energy δ is a box of half-width
    eps·√s. p₁ is drawn uniformly in a box that contains the shell. Returns
    (estimate, standard error). Natural units. The run quoted in THEORY.md and
    DOCUMENTATION.md passes seed=5; the default seed is 1."""
    rng = np.random.default_rng(seed)
    ch, sh = np.cosh(rapidity), np.sinh(rapidity)
    big_e, big_p = sqrt_s * ch, sqrt_s * sh
    p_star = cm_momentum(sqrt_s, m1, m2)
    e1_star = np.sqrt(m1 * m1 + p_star**2)
    pad = 0.05 * p_star + 2 * eps * sqrt_s * ch
    lo = np.array([-p_star - pad, -p_star - pad, -ch * p_star + sh * e1_star - pad])
    hi = np.array([p_star + pad, p_star + pad, ch * p_star + sh * e1_star + pad])
    p1 = lo + (hi - lo) * rng.random((n, 3))
    p2 = -p1
    p2[:, 2] += big_p
    e1 = np.sqrt(m1 * m1 + np.sum(p1**2, axis=1))
    e2 = np.sqrt(m2 * m2 + np.sum(p2**2, axis=1))
    half = eps * sqrt_s
    inside = np.abs(big_e - e1 - e2) < half
    volume = float(np.prod(hi - lo))
    f = np.where(inside, 2 * np.pi / (2 * half) / ((2 * np.pi) ** 3 * 4 * e1 * e2), 0.0) * volume
    return float(f.mean()), float(f.std(ddof=1) / np.sqrt(n))


def mandelstam_invariants(p1, p2, p3, p4):
    """s = (p₁ + p₂)², t = (p₁ − p₃)², u = (p₁ − p₄)² for 1 + 2 → 3 + 4."""
    p1, p2, p3, p4 = map(np.asarray, (p1, p2, p3, p4))
    s = minkowski_dot(p1 + p2, p1 + p2)
    t = minkowski_dot(p1 - p3, p1 - p3)
    u = minkowski_dot(p1 - p4, p1 - p4)
    return s, t, u


def dsigma_domega_cm(msq, sqrt_s, m_in, m_out):
    """CM differential cross section dσ/dΩ = |M|² |p_f| / (64π² s |p_i|) for
    2 → 2 with equal masses in each pair (GeV⁻² when |M|² is dimensionless)."""
    flux = 4 * cm_momentum(sqrt_s, m_in, m_in) * np.asarray(sqrt_s, dtype=float)
    return msq * two_body_phase_space(sqrt_s, m_out, m_out) / (4 * np.pi) / flux


def cross_section_2to2(msq_of_cos, sqrt_s, m_in, m_out, identical_final=False):
    """Total cross section of 1 + 2 → 3 + 4 from the general formula
    σ = (1/(4|p_i|√s)) ∫|M|² dΠ₂ with dΠ₂ = |p_f| dΩ/(16π²√s), integrating
    |M|²(cos θ) numerically over the CM solid angle; a factor ½ for identical
    final particles. msq_of_cos is a function of cos θ. Returns σ in GeV⁻²
    for energies in GeV."""
    flux = 4 * cm_momentum(sqrt_s, m_in, m_in) * sqrt_s
    angular, _ = integrate.quad(lambda c: 2 * np.pi * msq_of_cos(c), -1.0, 1.0, epsabs=0, epsrel=1e-12)
    sigma = angular * two_body_phase_space(sqrt_s, m_out, m_out) / (4 * np.pi) / flux
    return sigma / 2 if identical_final else sigma


def two_body_decay_width(msq, big_m, m1, m2, identical=False):
    """Decay rate Γ = |p*| |M|² / (8π M²) of a particle of mass M into two
    bodies (|M|² constant, already spin-summed/averaged); ½ for identical
    daughters. GeV for masses in GeV."""
    width = cm_momentum(big_m, m1, m2) * msq / (8 * np.pi * big_m**2)
    return width / 2 if identical else width


# ============================================================================
#  Chapter 7 — The Dirac Field
# ============================================================================

# --- Chapter 7: the Dirac field ---------------------------------------------
# Natural units ħ = c = 1, metric (+, −, −, −), Dirac representation unless
# stated. Spinors are normalized to ū u = 2m, v̄ v = −2m.


def dirac_gamma_matrices(representation="dirac"):
    """γ^μ, μ = 0…3, as an array of shape (4, 4, 4). 'dirac': γ⁰ = diag(1, −1)
    (2×2 blocks), γⁱ = [[0, σⁱ], [−σⁱ, 0]]. 'weyl' (chiral): γ⁰ = [[0, 1], [1, 0]],
    γⁱ = [[0, σⁱ], [−σⁱ, 0]]. Dimensionless."""
    zero, one = np.zeros((2, 2), complex), SIGMA_0
    if representation == "dirac":
        g0 = np.block([[one, zero], [zero, -one]])
    elif representation == "weyl":
        g0 = np.block([[zero, one], [one, zero]])
    else:
        raise ValueError(representation)
    gs = [np.block([[zero, s], [-s, zero]]) for s in PAULI]
    return np.array([g0] + gs)


def dirac_gamma5(representation="dirac"):
    """γ⁵ = iγ⁰γ¹γ²γ³ (Hermitian, squares to 1). Dimensionless."""
    g = dirac_gamma_matrices(representation)
    return 1j * g[0] @ g[1] @ g[2] @ g[3]


def feynman_slash(p, representation="dirac"):
    """p̸ = γ^μ p_μ = p⁰γ⁰ − p·γ for a four-vector p = (p⁰, p¹, p², p³)."""
    g = dirac_gamma_matrices(representation)
    p = np.asarray(p, dtype=complex)
    return p[0] * g[0] - p[1] * g[1] - p[2] * g[2] - p[3] * g[3]


def dirac_bar(psi, representation="dirac"):
    """Dirac adjoint ψ̄ = ψ†γ⁰ as a row vector. γ⁰ is taken in `representation`
    ("dirac" by default, or "weyl"); it must be the one the spinor is written
    in, since γ⁰ differs between the two representations."""
    return np.conj(psi) @ dirac_gamma_matrices(representation)[0]


def dirac_spinor_u(p3, m, s):
    """Positive-energy spinor u(p, s), Dirac representation, s = 0 (spin up
    along z) or 1 (down): u = (√(E + m) χ_s, (σ·p) χ_s/√(E + m)). ū u = 2m.
    p3 is the 3-momentum (GeV); returns a complex 4-vector."""
    p3 = np.asarray(p3, dtype=float)
    e = np.sqrt(m * m + p3 @ p3)
    chi = np.eye(2, dtype=complex)[s]
    sp = p3[0] * SIGMA_X + p3[1] * SIGMA_Y + p3[2] * SIGMA_Z
    return np.concatenate([np.sqrt(e + m) * chi, sp @ chi / np.sqrt(e + m)])


def dirac_spinor_v(p3, m, s):
    """Negative-energy spinor v(p, s) = ((σ·p) η_s/√(E + m), √(E + m) η_s),
    Dirac representation, with η_s = (0, 1), (−1, 0) for s = 0, 1 so that
    v(p, s) = iγ²u(p, s)*. v̄ v = −2m."""
    p3 = np.asarray(p3, dtype=float)
    e = np.sqrt(m * m + p3 @ p3)
    eta = np.array([[0, 1], [-1, 0]], dtype=complex)[s]
    sp = p3[0] * SIGMA_X + p3[1] * SIGMA_Y + p3[2] * SIGMA_Z
    return np.concatenate([sp @ eta / np.sqrt(e + m), np.sqrt(e + m) * eta])


def dirac_spin_sum(p3, m, kind="u"):
    """Σ_s u ū (kind 'u') or Σ_s v v̄ (kind 'v') as a 4×4 matrix."""
    f = dirac_spinor_u if kind == "u" else dirac_spinor_v
    return sum(np.outer(f(p3, m, s), dirac_bar(f(p3, m, s))) for s in (0, 1))


def spinor_lorentz_generators(representation="dirac"):
    """S^{μν} = (i/4)[γ^μ, γ^ν], shape (4, 4, 4, 4)."""
    g = dirac_gamma_matrices(representation)
    return np.array([[0.25j * commutator(g[m], g[n]) for n in range(4)] for m in range(4)])


def spinor_transformation(omega, representation="dirac"):
    """S(Λ) = exp(−(i/2) ω_{μν} S^{μν}) for an antisymmetric 4×4 array ω_{μν}
    (lower indices). A boost of rapidity η along x has ω_{01} = −ω_{10} = η;
    a rotation by θ about z has ω_{12} = −ω_{21} = θ."""
    gen = spinor_lorentz_generators(representation)
    return linalg.expm(-0.5j * np.einsum("mn,mnab->ab", np.asarray(omega, float), gen))


def vector_transformation(omega):
    """The vector representation Λ = exp(ω^μ_ν) for the same ω_{μν}: Λ^μ_ν,
    with ω^μ_ν = g^{μρ} ω_{ρν}."""
    return linalg.expm(METRIC @ np.asarray(omega, float))


def jordan_wigner_annihilators(n_modes):
    """Fermionic annihilation operators c_j (j = 0 … n−1) on the 2ⁿ-dimensional
    Fock space, built by the Jordan–Wigner construction
    c_j = Z ⊗ … ⊗ Z ⊗ a ⊗ 1 ⊗ … ⊗ 1, a = |0⟩⟨1|. They satisfy {c_i, c_j†} = δ_ij."""
    a = np.array([[0, 1], [0, 0]], dtype=complex)
    ident = np.eye(2, dtype=complex)
    return [kron(*([SIGMA_Z] * j + [a] + [ident] * (n_modes - j - 1))) for j in range(n_modes)]


def lattice_dirac_fock_hamiltonian(momenta, m):
    """Second-quantized free Dirac Hamiltonian in 1 + 1 dimensions,
    H = Σ_k Σ_ab c†_{k a} h(k)_{ab} c_{k b} with h(k) = k σ_x + m σ_z (α = σ_x,
    β = σ_z), for the listed momenta, built with Jordan–Wigner fermions.
    Returns (H, number operator N, single-particle energies). Natural units."""
    momenta = list(momenta)
    c = jordan_wigner_annihilators(2 * len(momenta))
    dim = c[0].shape[0]
    ham = np.zeros((dim, dim), complex)
    single = []
    for i, k in enumerate(momenta):
        h = k * SIGMA_X + m * SIGMA_Z
        single.extend(np.linalg.eigvalsh(h))
        for a in range(2):
            for b in range(2):
                if h[a, b] != 0:
                    ham += h[a, b] * dagger(c[2 * i + a]) @ c[2 * i + b]
    number = sum(dagger(cj) @ cj for cj in c)
    return ham, number, np.sort(np.array(single))


# ============================================================================
#  Chapter 8 — The Electromagnetic Field and Photons
# ============================================================================

# --- Chapter 8: the electromagnetic field and photons -----------------------
# Natural units ħ = c = 1 (Heaviside–Lorentz) unless a function says SI.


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
    gram = -METRIC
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


# ============================================================================
#  Chapter 9 — Quantum Electrodynamics at Tree Level
# ============================================================================

# --- Chapter 9: Quantum electrodynamics at tree level -------------------------
#  Natural units ħ = c = 1, energies and momenta in GeV, metric (+, −, −, −).
#  Four-vectors are arrays (E, p_x, p_y, p_z). Gamma matrices in the Dirac
#  representation, built from the core's Pauli matrices.

GEV2_TO_NB = GEV_INV2_MB * 1e6                 # 1 GeV⁻² = 0.389379 mb = 3.89379e5 nb
QUARK_CHARGES = {"u": Fraction(2, 3), "d": Fraction(-1, 3), "s": Fraction(-1, 3),
                 "c": Fraction(2, 3), "b": Fraction(-1, 3), "t": Fraction(2, 3)}


def qed_cm_kinematics(sqrt_s, m_in, m_out, theta):
    """Four-momenta (p1, p2, p3, p4) in GeV for a + b → c + d in the CM frame,
    masses m_in (a, b) and m_out (c, d); p1 along +z, p3 at angle theta (rad)
    in the x–z plane."""
    e = sqrt_s / 2
    pi = np.sqrt(e**2 - m_in**2)
    pf = np.sqrt(e**2 - m_out**2)
    n = np.array([np.sin(theta), 0.0, np.cos(theta)])
    p1 = np.array([e, 0, 0, pi])
    p2 = np.array([e, 0, 0, -pi])
    p3 = np.concatenate([[e], pf * n])
    p4 = np.concatenate([[e], -pf * n])
    return p1, p2, p3, p4


def ee_mumu_msq_spinors(p1, p2, p3, p4, m_e, m_mu, e=1.0):
    """Spin-averaged ¼Σ|M|² for e⁻(p1) e⁺(p2) → μ⁻(p3) μ⁺(p4), from the 16
    explicit spinor amplitudes M = (e²/s)[v̄₂γ^μu₁][ū₃γ_μv₄]. Dimensionless."""
    g = dirac_gamma_matrices()
    s = minkowski_dot(p1 + p2, p1 + p2)
    total = 0.0
    for s1 in (0, 1):
        for s2 in (0, 1):
            j_e = np.array([dirac_bar(dirac_spinor_v(np.asarray(p2)[1:], m_e, s2)) @ g[mu] @ dirac_spinor_u(np.asarray(p1)[1:], m_e, s1)
                            for mu in range(4)])
            for s3 in (0, 1):
                for s4 in (0, 1):
                    j_m = np.array([dirac_bar(dirac_spinor_u(np.asarray(p3)[1:], m_mu, s3)) @ g[mu] @ dirac_spinor_v(np.asarray(p4)[1:], m_mu, s4)
                                    for mu in range(4)])
                    amp = e**2 / s * (j_e @ METRIC @ j_m)
                    total += abs(amp) ** 2
    return total / 4


def ee_mumu_msq_traces(p1, p2, p3, p4, m_e, m_mu, e=1.0):
    """¼Σ|M|² for e⁻e⁺ → μ⁻μ⁺ from the trace form
    (e⁴/4s²) Tr[(p̸₂ − m_e)γ^μ(p̸₁ + m_e)γ^ν] Tr[(p̸₃ + m_μ)γ_μ(p̸₄ − m_μ)γ_ν],
    with the traces taken numerically. Dimensionless."""
    g = dirac_gamma_matrices()
    one = np.eye(4)
    a = feynman_slash(p2) - m_e * one
    b = feynman_slash(p1) + m_e * one
    c = feynman_slash(p3) + m_mu * one
    d = feynman_slash(p4) - m_mu * one
    le = np.array([[np.trace(a @ g[m] @ b @ g[n]) for n in range(4)] for m in range(4)])
    lm = np.array([[np.trace(c @ g[m] @ d @ g[n]) for n in range(4)] for m in range(4)])
    s = minkowski_dot(p1 + p2, p1 + p2)
    return float(np.real(np.sum(le * (METRIC @ lm @ METRIC)))) * e**4 / (4 * s**2)


def ee_mumu_msq_massless(s, t, u, e=1.0):
    """¼Σ|M|² = 2e⁴(t² + u²)/s² for e⁺e⁻ → μ⁺μ⁻ with all masses neglected.
    Mandelstam variables in GeV²; dimensionless."""
    return 2 * e**4 * (t**2 + u**2) / s**2


def ee_mumu_dcs(sqrt_s, cos_theta, m_mu=0.0, alpha=ALPHA):
    """dσ/dΩ in GeV⁻²/sr for e⁺e⁻ → μ⁺μ⁻ (m_e = 0):
    (α²/4s) β [1 + 4m²/s + (1 − 4m²/s) cos²θ], β = √(1 − 4m²/s)."""
    s = sqrt_s**2
    r = 4 * m_mu**2 / s
    beta = np.sqrt(1 - r)
    return alpha**2 / (4 * s) * beta * (1 + r + (1 - r) * np.asarray(cos_theta) ** 2)


def ee_mumu_sigma(sqrt_s, m_mu=0.0, alpha=ALPHA):
    """Total σ(e⁺e⁻ → μ⁺μ⁻) in GeV⁻² (multiply by GEV2_TO_NB for nb):
    (4πα²/3s) β(3 − β²)/2, which is 4πα²/(3s) for m_μ → 0."""
    s = np.asarray(sqrt_s, dtype=float) ** 2
    beta = np.sqrt(np.clip(1 - 4 * m_mu**2 / s, 0, None))
    return 4 * np.pi * alpha**2 / (3 * s) * beta * (3 - beta**2) / 2


def r_ratio(flavours, n_colours=3):
    """Parton-model R = σ(e⁺e⁻ → hadrons)/σ(e⁺e⁻ → μ⁺μ⁻) = N_c Σ_q Q_q², for a
    string of quark flavours such as "uds". Returned exactly, as a Fraction."""
    return n_colours * sum(QUARK_CHARGES[q] ** 2 for q in flavours)


# ============================================================================
#  Chapter 10 — More QED Processes: Compton, Mott and Bhabha
# ============================================================================

# --- Chapter 10: Compton, Mott and Bhabha scattering ---------------------------
#  Natural units ħ = c = 1 (GeV) unless a docstring says otherwise; photon
#  energies often as k = ω/m, the energy in units of the electron rest energy.
#  Uses dirac_gamma_matrices, dirac_spinor_u, dirac_spinor_v and dirac_bar from Chapter 7.
R_E_CLASSICAL = sc.physical_constants["classical electron radius"][0]   # m, = α ħ/(m_e c)
LAMBDA_COMPTON = sc.physical_constants["Compton wavelength"][0]         # m, = h/(m_e c)
M_E_GEV = M_E_MEV * 1e-3                                                # GeV, Chapter 1's M_E_MEV


def thomson_cross_section():
    """σ_T = (8π/3) r_e² in barns (1 b = 10⁻²⁸ m²)."""
    return 8 * np.pi / 3 * R_E_CLASSICAL**2 / 1e-28


def compton_energy_ratio(k, theta):
    """ω'/ω = 1/(1 + k(1 − cos θ)) for a photon of energy k = ω/m scattered
    through theta (rad) off an electron at rest. Dimensionless."""
    return 1.0 / (1.0 + k * (1.0 - np.cos(theta)))


def compton_shift(theta):
    """Wavelength shift λ' − λ = λ_c(1 − cos θ) in metres."""
    return LAMBDA_COMPTON * (1.0 - np.cos(theta))


def klein_nishina_dcs(k, theta):
    """Klein–Nishina dσ/dΩ in units of r_e² per steradian (lab frame):
    ½ P²(P + 1/P − sin²θ), P = ω'/ω. Reduces to ½(1 + cos²θ) as k → 0."""
    p = compton_energy_ratio(k, theta)
    return 0.5 * p**2 * (p + 1 / p - np.sin(theta) ** 2)


def klein_nishina_total(k):
    """Total Klein–Nishina cross section in units of r_e², k = ω/m:
    2π{(1+k)/k³ [2k(1+k)/(1+2k) − ln(1+2k)] + ln(1+2k)/(2k) − (1+3k)/(1+2k)²}.
    Relative rounding error ≈ 10⁻¹⁶/k²; tends to 8π/3 as k → 0."""
    k = np.asarray(k, dtype=float)
    l = np.log1p(2 * k)
    return 2 * np.pi * ((1 + k) / k**3 * (2 * k * (1 + k) / (1 + 2 * k) - l)
                        + l / (2 * k) - (1 + 3 * k) / (1 + 2 * k) ** 2)


def compton_msq_spinors(k, theta, m=1.0, e=1.0):
    """Spin- and polarization-averaged |M|² for γ e⁻ → γ e⁻ in the electron rest
    frame, from explicit spinors and transverse polarization vectors (photon
    energy ω = k m, along +z; scattered into the x–z plane at theta). Both
    diagrams, M = −e² ε'*_ν ε_μ ū'[γ^ν(p̸+k̸+m)γ^μ/(2p·k) + γ^μ(p̸−k̸'+m)γ^ν/(−2p·k')]u.
    Dimensionless."""
    one = np.eye(4)
    w = k * m
    wp = w * compton_energy_ratio(k, theta)
    n = np.array([np.sin(theta), 0.0, np.cos(theta)])
    p = np.array([m, 0.0, 0.0, 0.0])
    kk = np.array([w, 0.0, 0.0, w])
    kp = np.concatenate([[wp], wp * n])
    pp = p + kk - kp
    pols_in = [np.array([0, 1.0, 0, 0]), np.array([0, 0, 1.0, 0])]
    e1 = np.array([np.cos(theta), 0.0, -np.sin(theta)])
    pols_out = [np.concatenate([[0.0], e1]), np.array([0, 0, 1.0, 0])]
    prop_s = (feynman_slash(p + kk) + m * one) / (2 * minkowski_dot(p, kk))
    prop_u = (feynman_slash(p - kp) + m * one) / (-2 * minkowski_dot(p, kp))
    total = 0.0
    for s in (0, 1):
        u = dirac_spinor_u(np.asarray(p)[1:], m, s)
        for sp in (0, 1):
            ub = dirac_bar(dirac_spinor_u(np.asarray(pp)[1:], m, sp))
            for eps in pols_in:
                for epsp in pols_out:
                    a, b = feynman_slash(eps), feynman_slash(epsp)     # real polarizations: ε* = ε
                    amp = -e**2 * ub @ (b @ prop_s @ a + a @ prop_u @ b) @ u
                    total += abs(amp) ** 2
    return total / 4


def rutherford_dcs(p, theta, Z=1, m=M_E_GEV, alpha=ALPHA):
    """Rutherford cross section with relativistic kinematics, for a spinless
    charge of momentum p (GeV) off a static charge Ze: Z²α²E²/(4p⁴ sin⁴(θ/2)),
    in GeV⁻²/sr."""
    e = np.sqrt(p**2 + m**2)
    return Z**2 * alpha**2 * e**2 / (4 * p**4 * np.sin(theta / 2) ** 4)


def mott_dcs(p, theta, Z=1, m=M_E_GEV, alpha=ALPHA):
    """Mott cross section for an electron of momentum p (GeV) off a static
    charge Ze: Rutherford × (1 − β² sin²(θ/2)), in GeV⁻²/sr."""
    beta2 = p**2 / (p**2 + m**2)
    return rutherford_dcs(p, theta, Z, m, alpha) * (1 - beta2 * np.sin(theta / 2) ** 2)


def mott_spin_factor_spinors(p, theta, m=M_E_GEV):
    """½Σ_spins |ū(p')γ⁰u(p)|² / (4E²) from explicit spinors, for elastic
    scattering of momentum p (GeV) through theta off a static source.
    Dimensionless; the Mott factor 1 − β² sin²(θ/2) in closed form."""
    g0 = dirac_gamma_matrices()[0]
    e = np.sqrt(p**2 + m**2)
    pi = np.array([e, 0.0, 0.0, p])
    pf = np.array([e, p * np.sin(theta), 0.0, p * np.cos(theta)])
    total = sum(abs(dirac_bar(dirac_spinor_u(np.asarray(pf)[1:], m, b)) @ g0 @ dirac_spinor_u(np.asarray(pi)[1:], m, a)) ** 2
                for a in (0, 1) for b in (0, 1))
    return total / 2 / (4 * e**2)


def bhabha_msq_spinors(p1, p2, p3, p4, m=M_E_GEV, e=1.0, relative_sign=-1):
    """¼Σ|M|² for e⁻(p1) e⁺(p2) → e⁻(p3) e⁺(p4) from explicit spinors:
    M = e²{[ū₃γ^μu₁][v̄₂γ_μv₄]/t + relative_sign·[ū₃γ^μv₄][v̄₂γ_μu₁]/s}.
    Fermi statistics fixes relative_sign = −1. Dimensionless."""
    g = dirac_gamma_matrices()
    p1, p2, p3, p4 = map(np.asarray, (p1, p2, p3, p4))
    s, t = minkowski_dot(p1 + p2, p1 + p2), minkowski_dot(p1 - p3, p1 - p3)
    cur = lambda bra, ket: np.array([bra @ g[mu] @ ket for mu in range(4)])
    total = 0.0
    for a in (0, 1):
        u1 = dirac_spinor_u(np.asarray(p1)[1:], m, a)
        for b in (0, 1):
            vb2 = dirac_bar(dirac_spinor_v(np.asarray(p2)[1:], m, b))
            for c in (0, 1):
                ub3 = dirac_bar(dirac_spinor_u(np.asarray(p3)[1:], m, c))
                for dd in (0, 1):
                    v4 = dirac_spinor_v(np.asarray(p4)[1:], m, dd)
                    tch = cur(ub3, u1) @ METRIC @ cur(vb2, v4) / t
                    sch = cur(ub3, v4) @ METRIC @ cur(vb2, u1) / s
                    total += abs(e**2 * (tch + relative_sign * sch)) ** 2
    return total / 4


def bhabha_msq_massless(s, t, u, e=1.0):
    """¼Σ|M|² for Bhabha scattering, masses neglected (GeV² arguments):
    2e⁴[(s² + u²)/t² + 2u²/(st) + (t² + u²)/s²] = t-channel + interference + s-channel."""
    return 2 * e**4 * ((s**2 + u**2) / t**2 + 2 * u**2 / (s * t) + (t**2 + u**2) / s**2)


def bhabha_dcs(sqrt_s, cos_theta, alpha=ALPHA):
    """Bhabha dσ/dΩ in the CM frame, masses neglected, GeV⁻²/sr:
    |M|²/(64π²s) with e² = 4πα."""
    s = sqrt_s**2
    c = np.asarray(cos_theta)
    t, u = -s / 2 * (1 - c), -s / 2 * (1 + c)
    return bhabha_msq_massless(s, t, u, e=np.sqrt(4 * np.pi * alpha)) / (64 * np.pi**2 * s)


# ============================================================================
#  Chapter 11 — Radiative Corrections: Loops, Regularization and Running α
# ============================================================================

# --- Chapter 11: Radiative corrections, running α and g − 2 --------------------
#  Natural units ħ = c = 1, masses and momenta in GeV. Π̂ denotes the
#  renormalized one-loop vacuum polarization at spacelike q² = −Q² (Π̂(0) = 0).

M_Z_GEV = 91.1876                       # Z boson mass, GeV (LEP average; PDG through 2023)
LEPTON_MASSES_GEV = {
    "e": M_E_GEV,
    "mu": sc.physical_constants["muon mass energy equivalent in MeV"][0] * 1e-3,
    "tau": sc.physical_constants["tau mass energy equivalent in MeV"][0] * 1e-3,
}
# Mass-independent QED coefficients of a_e = Σ C_n (α/π)ⁿ: C₁ = 1/2 (Schwinger 1948),
# C₂ closed form (Petermann 1957, Sommerfield 1957), C₃ (Laporta & Remiddi 1996),
# C₄ (Laporta 2017).
A_E_C3 = 1.181241456587
A_E_C4 = -1.912245764926


def euclidean_bubble_cutoff(cutoff, m):
    """∫ d⁴k_E/(2π)⁴ 1/(k² + m²)² with |k_E| < Λ, closed form
    [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/(16π²). Dimensionless (Λ, m in GeV)."""
    x = (np.asarray(cutoff, dtype=float) / m) ** 2
    return (np.log1p(x) - x / (1 + x)) / (16 * np.pi**2)


def _ch11_bubble_integral(z):
    """6∫₀¹ x(1−x) ln(1 + x(1−x) z) dx for z = Q²/m² ≥ 0 (dimensionless):
    closed form for z ≥ 0.1, the convergent power series below."""
    z = np.atleast_1d(np.asarray(z, dtype=float))
    out = np.empty_like(z)
    big = z >= 0.1
    r = 4 / z[big]
    beta = np.sqrt(1 + r)
    out[big] = -5 / 3 + r + (1 - r / 2) * beta * np.log((beta + 1) * (beta + 1) / r)
    zs = z[~big]
    series = np.zeros_like(zs)
    for j in range(1, 12):
        c = math.factorial(j + 1) ** 2 / math.factorial(2 * j + 3)
        series += (-1) ** (j + 1) * zs**j / j * c
    out[~big] = 6 * series
    return out


def vacuum_polarization(q, m, charge=1.0, n_colours=1, alpha=ALPHA):
    """One-loop renormalized vacuum polarization Π̂(−Q²) of a fermion of mass m
    (GeV), electric charge `charge` (units of e) and n_colours colours, at
    spacelike momentum transfer Q = q (GeV). Dimensionless:
    (α/3π) N_c Q_f² [−5/3 + r + (1 − r/2)β ln((β+1)/(β−1))], r = 4m²/Q², β = √(1+r).
    → (α/3π) N_c Q_f² [ln(Q²/m²) − 5/3] for Q ≫ m, (α/15π) N_c Q_f² Q²/m² for Q ≪ m."""
    z = (np.asarray(q, dtype=float) / m) ** 2
    res = alpha / (3 * np.pi) * n_colours * charge**2 * _ch11_bubble_integral(z)
    return res if np.ndim(q) else float(res[0])


def vacuum_polarization_leading_log(q, m, charge=1.0, n_colours=1, alpha=ALPHA):
    """Leading-log Π̂(−Q²) ≈ (α/3π) N_c Q_f² ln(Q²/m²). Dimensionless."""
    return alpha / (3 * np.pi) * n_colours * charge**2 * np.log((np.asarray(q, dtype=float) / m) ** 2)


def alpha_running(q, fermions=None, leading_log=True, alpha=ALPHA):
    """Effective coupling α(Q²) = α/(1 − Σ_f Π̂_f(−Q²)) at spacelike Q = q (GeV).
    `fermions` is a list of (mass GeV, charge, colours); default the three
    charged leptons. leading_log=True uses (α/3π) N_c Q_f² ln(Q²/m_f²)."""
    if fermions is None:
        fermions = [(mass, -1.0, 1) for mass in LEPTON_MASSES_GEV.values()]
    pol = vacuum_polarization_leading_log if leading_log else vacuum_polarization
    total = sum(pol(q, mf, qf, nc, alpha) for mf, qf, nc in fermions)
    return alpha / (1 - total)


def electron_anomaly_c2():
    """C₂ = 197/144 + π²/12 − (π²/2) ln 2 + (3/4) ζ(3) = −0.328478966, the
    two-loop coefficient of (α/π)² in a_e. Dimensionless."""
    return 197 / 144 + np.pi**2 / 12 - np.pi**2 / 2 * np.log(2) + 0.75 * special.zeta(3)


def electron_anomaly_qed(order, alpha=ALPHA):
    """Mass-independent QED part of a_e = (g − 2)/2 through (α/π)^order,
    order = 1…4. Order 1 is Schwinger's α/2π. Dimensionless."""
    coeffs = [0.5, electron_anomaly_c2(), A_E_C3, A_E_C4]
    x = alpha / np.pi
    return sum(c * x ** (n + 1) for n, c in enumerate(coeffs[:order]))


def electron_anomaly_heavy_vp(m_heavy, alpha=ALPHA):
    """Leading contribution to a_e of a heavy-lepton (mass m_heavy, GeV)
    vacuum-polarization loop on the internal photon of the one-loop vertex, (1/45)(m_e/M)² (α/π)²
    valid for M ≫ m_e. Dimensionless."""
    return (LEPTON_MASSES_GEV["e"] / m_heavy) ** 2 / 45 * (alpha / np.pi) ** 2


def isr_radiator(sqrt_s, m=None, alpha=ALPHA):
    """Soft-photon radiator β = (2α/π)[ln(s/m²) − 1] of an e⁺e⁻ (or ff̄) initial
    state at CM energy sqrt_s (GeV): the soft-photon spectrum is dP ≈ β dω/ω,
    so β is the emission probability per unit of ln ω. Dimensionless."""
    m = LEPTON_MASSES_GEV["e"] if m is None else m
    return 2 * alpha / np.pi * (np.log(sqrt_s**2 / m**2) - 1)


# ============================================================================
#  Chapter 12 — Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism
# ============================================================================

# --- Chapter 12: Spontaneous symmetry breaking and the Higgs mechanism --------
#  Natural units ħ = c = 1, masses in GeV (or in units of μ for the toy
#  potentials). Uses the core's Pauli matrices for the SU(2) generators and
#  M_Z_GEV from Chapter 11.

G_FERMI = sc.physical_constants["Fermi coupling constant"][0]   # GeV⁻² (G_F/(ħc)³)


def mexican_hat_potential(phi, mu=1.0, lam=1.0):
    """O(N) potential V(φ) = −½μ²|φ|² + ¼λ|φ|⁴ for a real N-vector φ (the
    last axis of `phi`). Units: μ in mass units, λ dimensionless, V in mass⁴."""
    r2 = np.sum(np.asarray(phi, dtype=float) ** 2, axis=-1)
    return -0.5 * mu**2 * r2 + 0.25 * lam * r2**2


def mexican_hat_minimum(n, mu=1.0, lam=1.0, seed=0):
    """Numerically minimize the O(n) potential from a seeded random start.
    Returns the minimizing n-vector (mass units). Its length is the vev
    v = μ/√λ; its direction is an accident of the start."""
    rng = np.random.default_rng(seed)
    x0 = rng.normal(size=n)
    res = optimize.minimize(lambda p: mexican_hat_potential(p, mu, lam), x0,
                            jac=lambda p: (-mu**2 + lam * p @ p) * p,
                            method="BFGS", options={"gtol": 1e-12})
    return res.x


def hessian_fd(func, x0, h=1e-4):
    """Central-difference Hessian ∂²f/∂x_i∂x_j of a scalar function at x0.
    Returns an (n, n) symmetric array in the units of f/x²."""
    x0 = np.asarray(x0, dtype=float)
    n = x0.size
    e = np.eye(n) * h
    hess = np.empty((n, n))
    for i in range(n):
        for j in range(i, n):
            hess[i, j] = hess[j, i] = (func(x0 + e[i] + e[j]) - func(x0 + e[i] - e[j])
                                       - func(x0 - e[i] + e[j]) + func(x0 - e[i] - e[j])) / (4 * h * h)
    return hess


def mexican_hat_spectrum(n, mu=1.0, lam=1.0, seed=0):
    """Squared masses (ascending) of the n fluctuation modes about the
    numerical minimum of the O(n) potential: eigenvalues of the
    finite-difference Hessian. Expect n − 1 zeros (Goldstones) and 2μ²."""
    vmin = mexican_hat_minimum(n, mu, lam, seed)
    return linalg.eigvalsh(hessian_fd(lambda p: mexican_hat_potential(p, mu, lam), vmin))


def gauge_boson_mass_matrix(generators, vacuum):
    """Gauge-boson mass² matrix M²_ab = Φ₀†{X_a, X_b}Φ₀ from |D_μΦ|² with
    D_μ = ∂_μ − i Σ_a A^a_μ X_a, for Hermitian generators X_a that include
    their couplings (e.g. g σ_a/2, g′Y) and the complex vacuum vector Φ₀
    (GeV). Returns a real symmetric matrix in GeV²; its eigenvalues are m²."""
    phi = np.asarray(vacuum, dtype=complex)
    k = len(generators)
    m2 = np.empty((k, k))
    for a in range(k):
        for b in range(k):
            m2[a, b] = np.real(phi.conj() @ anticommutator(generators[a], generators[b]) @ phi)
    return m2


def electroweak_vev(g_fermi=G_FERMI):
    """Higgs vacuum expectation value v = (√2 G_F)^(−1/2) in GeV."""
    return (np.sqrt(2) * g_fermi) ** -0.5


def electroweak_tree_level(alpha_mz, m_z=None, g_fermi=G_FERMI):
    """Tree-level electroweak parameters from the inputs (α(M_Z), G_F, M_Z):
    sin²2θ_W = 4πα/(√2 G_F M_Z²). Returns a dict with v, sin2_theta_w, g, g_prime,
    m_w (GeV) and the SU(2)×U(1) generators acting on the Higgs doublet."""
    m_z = M_Z_GEV if m_z is None else m_z
    v = electroweak_vev(g_fermi)
    s2 = 4 * np.pi * alpha_mz / (np.sqrt(2) * g_fermi * m_z**2)
    sw2 = (1 - np.sqrt(1 - s2)) / 2
    e = np.sqrt(4 * np.pi * alpha_mz)
    g, gp = e / np.sqrt(sw2), e / np.sqrt(1 - sw2)
    gens = [g * s / 2 for s in PAULI] + [gp * 0.5 * SIGMA_0]          # hypercharge Y = ½
    return {"v": v, "sin2_theta_w": sw2, "g": g, "g_prime": gp,
            "m_w": g * v / 2, "generators": gens}


def higgs_doublet_vacuum(v):
    """Higgs doublet vacuum Φ₀ = (0, v/√2) (GeV), complex 2-vector."""
    return np.array([0.0, v / np.sqrt(2)], dtype=complex)
