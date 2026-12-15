"""qm.py — the shared code of the An Introduction to Quantum Mechanics course.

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
from scipy import integrate, linalg, optimize, sparse, special
from scipy.sparse.linalg import eigsh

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


def _fd_lowest_levels(potential, h, k=None, mass=1.0, hbar=1.0, vectors=False):
    """Lowest k eigenvalues (all if k is None), and with vectors=True the
    eigenvectors, of fd_hamiltonian(potential, h, mass, hbar). The matrix is
    tridiagonal, so its two diagonals go straight to linalg.eigh_tridiagonal
    (O(n·k), no dense n × n matrix)."""
    v = np.asarray(potential, dtype=float)
    t = hbar**2 / (2 * mass * h**2)
    select, rng = ("a", None) if k is None else ("i", (0, k - 1))
    return linalg.eigh_tridiagonal(v + 2 * t, np.full(v.size - 1, -t), eigvals_only=not vectors,
                                   select=select, select_range=rng)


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
    """ψ(t) = exp(-iHt/ħ) ψ(0) through the eigendecomposition of H. It
    re-diagonalizes H on every call; for many time steps build
    unitary_propagator(H, dt) once and apply it repeatedly."""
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


def _polar_unit(theta, phi):
    """Unit vector (sin θ cos φ, sin θ sin φ, cos θ); angles in radians."""
    return (np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta))


def _n_sigma(n):
    """n·σ = n_x σ_x + n_y σ_y + n_z σ_z for a 3-vector n, as a 2×2 matrix."""
    return sum(ni * s for ni, s in zip(n, PAULI))

# ============================================================================
#  Chapter 1 — Why Quantum: Planck, Photons and de Broglie Waves
# ============================================================================

# --- Chapter 1: blackbody radiation, photons, de Broglie waves ---------------
# SI units throughout (frequencies in Hz, wavelengths in m, temperatures in K),
# except where a name says _ev (electronvolts).


def planck_radiance_nu(nu, temperature):
    """Planck's spectral radiance B_ν(T) = (2hν³/c²) / (e^{hν/kT} − 1),
    in W m⁻² sr⁻¹ Hz⁻¹. ν in Hz, T in K; vectorized over ν."""
    nu = np.asarray(nu, dtype=float)
    x = H_PLANCK * nu / (K_B * temperature)
    return 2 * H_PLANCK * nu**3 / C_LIGHT**2 / np.expm1(x)


def rayleigh_jeans_radiance_nu(nu, temperature):
    """Classical (equipartition) radiance B_ν = 2ν²kT/c², in W m⁻² sr⁻¹ Hz⁻¹.
    The hν ≪ kT limit of planck_radiance_nu; it grows without bound as ν²."""
    nu = np.asarray(nu, dtype=float)
    return 2 * nu**2 * K_B * temperature / C_LIGHT**2


def planck_radiance_lambda(wavelength, temperature):
    """Planck's spectral radiance per unit wavelength,
    B_λ(T) = (2hc²/λ⁵) / (e^{hc/λkT} − 1), in W m⁻² sr⁻¹ m⁻¹. λ in m, T in K."""
    lam = np.asarray(wavelength, dtype=float)
    x = H_PLANCK * C_LIGHT / (lam * K_B * temperature)
    return 2 * H_PLANCK * C_LIGHT**2 / lam**5 / np.expm1(x)


def wien_peak_x(power=5):
    """Root x > 0 of x = power·(1 − e^{−x}) (dimensionless x = hc/(λkT) or hν/kT).
    power=5 locates the peak of B_λ (x = 4.965…), power=3 that of B_ν (2.821…)."""
    return optimize.brentq(lambda x: x - power * (1 - np.exp(-x)), 0.5, 20.0, xtol=1e-15)


def wien_displacement_constant():
    """Wien's constant b = λ_max·T = hc/(x k_B), x = 4.965…, in m K."""
    return H_PLANCK * C_LIGHT / (wien_peak_x(5) * K_B)


def planck_integral():
    """∫₀^∞ x³/(eˣ − 1) dx by adaptive quadrature (dimensionless; exactly π⁴/15)."""
    value, _ = integrate.quad(lambda x: x**3 * np.exp(-x) / -np.expm1(-x) if x > 0 else 0.0,
                              0.0, np.inf, epsabs=1e-13, epsrel=1e-13)
    return value


def stefan_boltzmann_from_planck():
    """σ = 2π k⁴ I / (h³c²) with I = ∫x³/(eˣ−1)dx computed numerically,
    in W m⁻² K⁻⁴ (total emitted flux σT⁴ = π ∫B_ν dν)."""
    return 2 * np.pi * K_B**4 * planck_integral() / (H_PLANCK**3 * C_LIGHT**2)


def photon_energy_ev(wavelength):
    """Photon energy E = hc/λ in eV, λ in m. Vectorized."""
    return H_PLANCK * C_LIGHT / (np.asarray(wavelength, dtype=float) * EV)


def stopping_voltage(wavelength, work_function_ev):
    """Einstein's photoelectric law: eV_s = hc/λ − φ. Returns V_s in volts
    (0 below threshold). λ in m, φ in eV. Vectorized over λ."""
    return np.maximum(photon_energy_ev(wavelength) - work_function_ev, 0.0)


def de_broglie_wavelength(kinetic_energy_ev, mass=M_E, relativistic=False):
    """de Broglie wavelength λ = h/p in m for a particle of the given kinetic
    energy (eV) and mass (kg). Non-relativistic p = √(2mK) by default;
    relativistic=True uses p c = √(K² + 2K mc²)."""
    k = np.asarray(kinetic_energy_ev, dtype=float) * EV
    if relativistic:
        p = np.sqrt(k**2 + 2 * k * mass * C_LIGHT**2) / C_LIGHT
    else:
        p = np.sqrt(2 * mass * k)
    return H_PLANCK / p


def double_slit_intensity(y, wavelength, slit_separation, screen_distance, slit_width=0.0):
    """Fraunhofer two-slit intensity on a screen, normalized to 1 at y = 0:
    cos²(π d sinθ/λ) · sinc²(π w sinθ/λ), sinθ = y/√(y² + L²).
    All lengths in m; vectorized over the screen coordinate y."""
    y = np.asarray(y, dtype=float)
    s = y / np.hypot(y, screen_distance)
    envelope = np.sinc(slit_width * s / wavelength) ** 2   # np.sinc(u) = sin(πu)/(πu)
    return np.cos(np.pi * slit_separation * s / wavelength) ** 2 * envelope


def fringe_spacing(wavelength, slit_separation, screen_distance):
    """Small-angle bright-fringe spacing Δy = λL/d, in m."""
    return wavelength * screen_distance / slit_separation


# ============================================================================
#  Chapter 2 — The Wave Function and the Schrödinger Equation
# ============================================================================

# --- Chapter 2: the wave function, free Gaussian packets, probability current --
# Model units ħ = m = 1 by default (pass mass, hbar to change them); x and t
# in the same units, so a velocity is x/t and a wave number 1/x.


def fft_periodic_grid(n, length):
    """n points of a periodic box [−L/2, L/2) (the last point is not repeated),
    and the matching angular wave numbers k for np.fft. Returns (x, dx, k)."""
    dx = length / n
    x = (np.arange(n) - n // 2) * dx
    k = 2 * np.pi * np.fft.fftfreq(n, dx)
    return x, dx, k


def gaussian_packet(x, sigma0, k0=0.0, x0=0.0):
    """Normalized Gaussian ψ(x) = (2πσ₀²)^(−1/4) exp(−(x−x₀)²/(4σ₀²) + ik₀x).
    σ₀ is the standard deviation of |ψ|²; k₀ the mean wave number (1/length)."""
    x = np.asarray(x, dtype=float)
    return (2 * np.pi * sigma0**2) ** -0.25 * np.exp(-(x - x0) ** 2 / (4 * sigma0**2) + 1j * k0 * x)


def free_gaussian_exact(x, t, sigma0, k0=0.0, x0=0.0, mass=1.0, hbar=1.0):
    """Closed-form free evolution of gaussian_packet: with
    s_t = σ₀(1 + iħt/(2mσ₀²)),
    ψ(x,t) = (2πσ₀²)^(−1/4) √(σ₀/s_t)
             · exp(−(x − x₀ − ħk₀t/m)²/(4σ₀s_t) + ik₀x − iħk₀²t/(2m))."""
    x = np.asarray(x, dtype=float)
    st = sigma0 * (1 + 1j * hbar * t / (2 * mass * sigma0**2))
    phase = 1j * k0 * x - 1j * hbar * k0**2 * t / (2 * mass)
    return ((2 * np.pi * sigma0**2) ** -0.25 * np.sqrt(sigma0 / st)
            * np.exp(-(x - x0 - hbar * k0 * t / mass) ** 2 / (4 * sigma0 * st) + phase))


def gaussian_width(t, sigma0, mass=1.0, hbar=1.0):
    """σ(t) = σ₀ √(1 + (ħt/(2mσ₀²))²), the position spread of a free Gaussian.
    Vectorized over t."""
    t = np.asarray(t, dtype=float)
    return sigma0 * np.sqrt(1 + (hbar * t / (2 * mass * sigma0**2)) ** 2)


def free_evolve_fft(psi, dx, t, mass=1.0, hbar=1.0):
    """Exact free propagation on a periodic grid: multiply each Fourier
    component by e^{−iħk²t/(2m)}. Unitary to round-off; exact for any t as
    long as ψ stays clear of the box edges. dx is the grid spacing."""
    k = 2 * np.pi * np.fft.fftfreq(len(psi), dx)
    return np.fft.ifft(np.exp(-1j * hbar * k**2 * t / (2 * mass)) * np.fft.fft(psi))


def position_moments(psi, x):
    """(norm, ⟨x⟩, Δx) of ψ on a uniform grid x (Riemann sums; ⟨x⟩ and Δx
    use |ψ|²/norm). Length units of x."""
    dx = x[1] - x[0]
    rho = np.abs(psi) ** 2
    norm = float(np.sum(rho) * dx)
    mean = float(np.sum(x * rho) * dx / norm)
    spread = float(np.sqrt(np.sum((x - mean) ** 2 * rho) * dx / norm))
    return norm, mean, spread


def probability_current(psi, dx, mass=1.0, hbar=1.0, spectral=True):
    """j = (ħ/m) Im(ψ* ∂ψ/∂x) on a uniform grid (probability per unit time).
    spectral=True takes ∂ψ/∂x by FFT (exact for a periodic, band-limited ψ,
    as on fft_periodic_grid); spectral=False uses second-order central
    differences (np.gradient), with relative error ≈ (k dx)²/6."""
    psi = np.asarray(psi, dtype=complex)
    if spectral:
        k = 2 * np.pi * np.fft.fftfreq(len(psi), dx)
        dpsi = np.fft.ifft(1j * k * np.fft.fft(psi))
    else:
        dpsi = np.gradient(psi, dx)
    return hbar / mass * np.imag(np.conj(psi) * dpsi)


# ============================================================================
#  Chapter 3 — Observables, Operators and Uncertainty
# ============================================================================

# --- Chapter 3: observables, momentum space, uncertainty -----------------------
# Model units ħ = 1 by default; x in length units, p in ħ/length.


def momentum_distribution(psi, x, hbar=1.0, pad=1):
    """Momentum-space wave function by FFT of ψ on a uniform grid x, zero-padded
    to pad·len(ψ) points. Returns (p, φ(p)) sorted by p, with φ normalized so
    that Σ|φ|² Δp = 1. p in units of ħ/length."""
    n = len(psi) * pad
    dx = x[1] - x[0]
    padded = np.zeros(n, dtype=complex)
    padded[: len(psi)] = psi
    k = 2 * np.pi * np.fft.fftfreq(n, dx)
    phi = np.fft.fft(padded) * dx * np.exp(-1j * k * x[0]) / np.sqrt(2 * np.pi * hbar)
    order = np.argsort(k)
    p = hbar * k[order]
    phi = phi[order]
    dp = p[1] - p[0]
    return p, phi / np.sqrt(np.sum(np.abs(phi) ** 2) * dp)


def momentum_spread_fft(psi, x, hbar=1.0, pad=1):
    """(⟨p⟩, Δp) from the FFT momentum distribution (spectral accuracy for
    smooth ψ that vanishes at the grid ends). Units ħ/length."""
    p, phi = momentum_distribution(psi, x, hbar, pad)
    w = np.abs(phi) ** 2
    w = w / w.sum()
    mean = float(np.sum(p * w))
    return mean, float(np.sqrt(np.sum((p - mean) ** 2 * w)))


def momentum_spread_fd(psi, h, hbar=1.0):
    """(⟨p⟩, Δp) with finite differences, taking ψ = 0 just outside the grid
    (Dirichlet walls): ⟨p⟩ = −iħ Σ ψ*ψ′ h (central difference) and
    ⟨p²⟩ = ħ² Σ |ψ_{j+1} − ψ_j|²/h, which equals ψ†(2·T_fd)ψ h for the
    kinetic part of fd_hamiltonian. Units ħ/length."""
    psi = np.asarray(psi, dtype=complex)
    norm = np.sum(np.abs(psi) ** 2) * h
    ext = np.concatenate(([0], psi, [0]))
    dpsi = (ext[2:] - ext[:-2]) / (2 * h)
    mean = float(np.real(-1j * hbar * np.sum(np.conj(psi) * dpsi) * h / norm))
    p2 = float(hbar**2 * np.sum(np.abs(np.diff(ext)) ** 2) / h / norm)
    return mean, float(np.sqrt(p2 - mean**2))


def fd_momentum_matrix(n, h, hbar=1.0):
    """Hermitian central-difference momentum matrix P = −iħ d/dx on n grid
    points with Dirichlet walls (n × n, complex). Units ħ/length."""
    return -1j * hbar * (np.eye(n, k=1) - np.eye(n, k=-1)) / (2 * h)


def operator_spread(op, state):
    """ΔA = √(⟨A²⟩ − ⟨A⟩²) for a Hermitian matrix A and a normalized state
    vector (same units as A)."""
    mean = expectation(op, state).real
    return float(np.sqrt(max(expectation(op @ op, state).real - mean**2, 0.0)))


def robertson_bound(a, b, state):
    """Right-hand side of Robertson's inequality, ½|⟨[A, B]⟩|, for matrices
    A, B and a normalized state vector (units of A·B)."""
    return 0.5 * abs(expectation(commutator(a, b), state))


# ============================================================================
#  Chapter 4 — Square Wells and Bound States
# ============================================================================

# --- Chapter 4: square wells and bound states ---------------------------------
# Model units ħ = m = 1 by default (pass mass, hbar for SI). The finite well is
# V(x) = −V₀ for |x| < a, 0 outside (half-width a); bound energies are negative.


def infinite_well_energy(n, length, mass=1.0, hbar=1.0):
    """E_n = n²π²ħ²/(2mL²) for a box of width L (energy units of ħ²/(mL²)).
    Vectorized over n = 1, 2, …"""
    n = np.asarray(n, dtype=float)
    return n**2 * np.pi**2 * hbar**2 / (2 * mass * length**2)


def finite_well_z0(a, v0, mass=1.0, hbar=1.0):
    """Dimensionless well strength z₀ = a√(2mV₀)/ħ."""
    return a * np.sqrt(2 * mass * v0) / hbar


def finite_well_bound_count(z0):
    """Number of bound states ⌈2z₀/π⌉ of a finite well (at least 1 for z₀ > 0)."""
    return int(np.ceil(2 * z0 / np.pi))


def finite_well_energies(a, v0, mass=1.0, hbar=1.0):
    """Bound-state energies of the finite square well, by root finding (brentq)
    on z = a√(2m(E + V₀))/ħ: even states z tan z = √(z₀² − z²), odd states
    −z cot z = √(z₀² − z²), the k-th root lying in [kπ/2, min((k+1)π/2, z₀)].
    Returns the energies E = ħ²z²/(2ma²) − V₀ (ascending, all < 0)."""
    z0 = finite_well_z0(a, v0, mass, hbar)
    zs = []
    for k in range(finite_well_bound_count(z0)):
        lo = k * np.pi / 2
        hi = min((k + 1) * np.pi / 2, z0)
        if k % 2 == 0:
            f = lambda z: z * np.sin(z) - np.sqrt(z0**2 - z**2) * np.cos(z)
        else:
            f = lambda z: -z * np.cos(z) - np.sqrt(z0**2 - z**2) * np.sin(z)
        if f(lo) * f(hi) > 0:          # root at the threshold z = z₀ exactly
            continue
        zs.append(optimize.brentq(f, lo, hi, xtol=1e-15))
    z = np.array(zs)
    return hbar**2 * z**2 / (2 * mass * a**2) - v0


def finite_well_potential(x, a, v0, edge_average=True):
    """Sampled well −V₀ for |x| < a, 0 outside. With edge_average=True a grid
    point lying exactly on an edge |x| = a gets the mean −V₀/2, which restores
    second-order convergence of fd_hamiltonian; False samples the step naively."""
    x = np.asarray(x, dtype=float)
    v = np.where(np.abs(x) < a, -v0, 0.0)
    if edge_average:
        on_edge = np.isclose(np.abs(x), a, rtol=0, atol=1e-9 * max(a, 1.0))
        v[on_edge] = -v0 / 2
    return v


def finite_well_fd_energies(a, v0, box_length, n, k=None, edge_average=True, mass=1.0, hbar=1.0):
    """Lowest k eigenvalues (all if k is None) of fd_hamiltonian for the finite
    well centred in a Dirichlet box of the given length, on n interior points
    (spacing box_length/(n+1)). The matrix is tridiagonal, so its eigenvalues
    come from linalg.eigh_tridiagonal in O(n·k). Returns (energies, h)."""
    x, h = grid(n, box_length)
    w = _fd_lowest_levels(finite_well_potential(x, a, v0, edge_average), h, k, mass, hbar)
    return w, h


def delta_well_energy(alpha, mass=1.0, hbar=1.0):
    """The single bound state of V = −α δ(x): E = −mα²/(2ħ²)."""
    return -mass * alpha**2 / (2 * hbar**2)


# ============================================================================
#  Chapter 5 — The Harmonic Oscillator
# ============================================================================

# --- Chapter 5: the harmonic oscillator ---------------------------------------
# Oscillator units throughout: ħ = m = ω = 1, so lengths are in units of
# √(ħ/(mω)), momenta in √(ħmω), energies in ħω and times in 1/ω.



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
    Returns (energies, h). Solved in tridiagonal form (_fd_lowest_levels)."""
    x, h = grid(n_points, length)
    return _fd_lowest_levels(x**2 / 2, h, k), h


# ============================================================================
#  Chapter 6 — Scattering in One Dimension: Steps, Barriers and Tunneling
# ============================================================================

# --- Chapter 6: scattering in one dimension -----------------------------------
# Model units ħ = m = 1 by default; pass mass and hbar (SI, energies in J,
# lengths in m) for physical problems. Plane waves e^{±ikx}, k = √(2m(E − V))/ħ.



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
    values V₀ (x < x₁), …, V_M (x > x_M). Matches ψ and ψ′ at every edge. The
    waves of each region, e^{±ik_j (x − x_ref)}, are referred to the region's
    own left edge (the right edge for the leftmost region), so only layer
    widths enter the exponentials and a forbidden layer far from the origin
    cannot overflow. The energy must differ from every V_j. Scalar energy;
    units as passed."""
    edges = np.asarray(edges, dtype=float)
    k = _scattering_wavenumber(energy, np.asarray(potentials, dtype=float), mass, hbar)

    a, b = 1.0 + 0j, 0.0j                     # outgoing wave only on the right
    for j in range(len(edges) - 1, -1, -1):   # walk the matching leftwards
        kl, kr = k[j], k[j + 1]
        d = edges[j] - edges[j - 1] if j > 0 else 0.0   # left layer's width
        psi, dpsi = a + b, 1j * kr * (a - b)            # ψ, ψ′ at the edge
        a = 0.5 * (psi + dpsi / (1j * kl)) * np.exp(-1j * kl * d)   # invert the 2×2
        b = 0.5 * (psi - dpsi / (1j * kl)) * np.exp(1j * kl * d)    # matching matrix
    a_in, b_out = a, b
    r = abs(b_out / a_in) ** 2
    t = (k[-1].real / k[0].real) * abs(1 / a_in) ** 2 if k[-1].real > 0 else 0.0
    return float(r), float(t)


def wkb_transmission(energy, x, potential, mass=1.0, hbar=1.0):
    """WKB tunneling estimate T ≈ exp(−2∫κ dx), κ = √(2m(V − E))/ħ, integrated
    (trapezoid rule) over the forbidden region of the sampled potential V(x)."""
    kappa = np.sqrt(2 * mass * np.clip(np.asarray(potential) - energy, 0.0, None)) / hbar
    return float(np.exp(-2 * integrate.trapezoid(kappa, x)))


# ============================================================================
#  Chapter 7 — Dirac Notation and Two-Level Systems
# ============================================================================

# --- Chapter 7: Dirac notation and two-level systems ---------------------------
# Matrices are dimensionless or in the energy unit of the caller; times are in
# ħ/(that unit). With ħ = 1, rates (Ω, Δ) and energies share one unit.


def random_hermitian(n, seed=0):
    """A reproducible random n×n complex Hermitian matrix (GUE-like, entries of
    order 1), from np.random.default_rng(seed). Dimensionless."""
    rng = np.random.default_rng(seed)
    m = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return (m + dagger(m)) / 2


def unitary_propagator(hamiltonian, t, hbar=1.0):
    """U(t) = exp(−iHt/ħ) built from the spectral theorem,
    U = Σ_n e^(−iE_n t/ħ) |n⟩⟨n|. H in energy units, t in time units with ħ."""
    w, v = linalg.eigh(hamiltonian)
    return (v * np.exp(-1j * w * t / hbar)) @ dagger(v)


def rabi_hamiltonian(rabi, detuning, hbar=1.0):
    """Two-level Hamiltonian in the rotating frame (rotating-wave approximation),
    H = (ħ/2)(Ωσx + Δσz) = (ħ/2) [[Δ, Ω], [Ω, −Δ]] in the basis (|g⟩, |e⟩),
    with the detuning Δ = ω − ω₀ (drive minus transition frequency). Ω and Δ
    are angular frequencies (rad per time unit); H is in units of ħ × that rate."""
    return 0.5 * hbar * np.array([[detuning, rabi], [rabi, -detuning]], dtype=complex)


def rabi_probability(t, rabi, detuning):
    """Excited-state probability from |g⟩ at t = 0 (Rabi's formula),
    P(t) = Ω²/(Ω² + Δ²) · sin²(√(Ω² + Δ²) t/2). Vectorized; t in 1/(rate unit)."""
    w = np.sqrt(rabi**2 + detuning**2)
    return rabi**2 / w**2 * np.sin(w * np.asarray(t) / 2) ** 2


def two_level_energies(e1, e2, coupling):
    """Eigenvalues (E₋, E₊) of [[E₁, V], [V*, E₂]]:
    (E₁ + E₂)/2 ∓ √(((E₁ − E₂)/2)² + |V|²). Vectorized; energy units as passed."""
    mean, half = (np.asarray(e1) + e2) / 2, (np.asarray(e1) - e2) / 2
    root = np.sqrt(half**2 + np.abs(coupling) ** 2)
    return mean - root, mean + root


def fix_eigenvector_gauge(vectors):
    """Fix the arbitrary phase of each eigenvector (column): multiply it by the
    phase that makes its largest-magnitude component real and positive; a tie
    (to 10⁻⁹ of the column's largest magnitude, whatever its norm) goes to the
    earlier component. Two solvers' outputs can then be compared column by
    column, if no two components are nearly equal in size."""
    v = np.array(vectors, dtype=complex)
    mag = np.abs(v)
    scale = np.maximum(mag.max(axis=0), np.finfo(float).tiny)
    idx = np.argmax(mag / scale - 1e-9 * np.arange(v.shape[0])[:, None], axis=0)
    pivots = v[idx, np.arange(v.shape[1])]
    return v * (np.abs(pivots) / pivots)


# ============================================================================
#  Chapter 8 — Spin One-Half
# ============================================================================

# --- Chapter 8: spin one-half --------------------------------------------------
# Spin operators S = (ħ/2)σ; with the default hbar = 1 they are in units of ħ.
# Angles in radians, fields in tesla, gyromagnetic ratios in rad s⁻¹ T⁻¹.

MU_B = sc.physical_constants["Bohr magneton"][0]        # J/T
MU_N = sc.physical_constants["nuclear magneton"][0]     # J/T
G_ELECTRON = sc.physical_constants["electron g factor"][0]   # ≈ −2.00231930
G_PROTON = sc.physical_constants["proton g factor"][0]       # ≈ 5.58569469


def spin_operators(hbar=1.0):
    """(S_x, S_y, S_z) = (ħ/2)(σ_x, σ_y, σ_z) as 2×2 complex matrices."""
    return tuple(0.5 * hbar * s for s in PAULI)


def spin_state(theta, phi):
    """Spin-up state along n̂ = (sin θ cos φ, sin θ sin φ, cos θ):
    |n̂+⟩ = (cos(θ/2), e^{iφ} sin(θ/2)) in the S_z basis. Angles in radians."""
    return np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)])


def bloch_vector(state):
    """Bloch vector (⟨σ_x⟩, ⟨σ_y⟩, ⟨σ_z⟩) of a normalized spinor or a 2×2
    density matrix. Dimensionless, length 1 for a pure state."""
    return np.array([expectation(s, state).real for s in PAULI])


def spin_projector(theta, phi):
    """Projector |n̂+⟩⟨n̂+| = (1 + n̂·σ)/2 for the '+' outcome along n̂ (radians)."""
    return 0.5 * (SIGMA_0 + _n_sigma(_polar_unit(theta, phi)))


def spin_rotation(angle, axis):
    """Rotation of a spinor by `angle` (radians) about the unit vector `axis`,
    R = exp(−i angle n̂·σ/2) = cos(angle/2) − i sin(angle/2) n̂·σ."""
    n = np.asarray(axis, dtype=float) / np.linalg.norm(axis)
    return np.cos(angle / 2) * SIGMA_0 - 1j * np.sin(angle / 2) * _n_sigma(n)


def gyromagnetic_ratio(g_factor, magneton):
    """|γ| = |g| μ/ħ in rad s⁻¹ T⁻¹, for a g-factor quoted against a magneton μ
    (MU_B for the electron, MU_N for nucleons, in J/T)."""
    return abs(g_factor) * magneton / HBAR


def larmor_frequency(gamma, field):
    """Larmor precession frequency f = γB/(2π) in Hz, for γ in rad s⁻¹ T⁻¹ and
    B in tesla. Vectorized over the field."""
    return gamma * np.asarray(field) / (2 * np.pi)


# ============================================================================
#  Chapter 9 — Angular Momentum in Three Dimensions
# ============================================================================

# --- Chapter 9: angular momentum in three dimensions -------------------------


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
    on n uniform interior points of (0, r_max) with the three-point stencil of
    the core's fd_hamiltonian, in its tridiagonal form (_fd_lowest_levels,
    second order). `potential` is a callable V(r). Units of
    ħ and m (default ħ = m = 1). Returns (energies, eigenvectors, r, h)."""
    r, h = grid(n, r_max, centered=False)
    v = potential(r) + centrifugal_potential(l, r, mass, hbar)
    w, vec = _fd_lowest_levels(v, h, k, mass, hbar, vectors=True)
    return w, vec / np.sqrt(h), r, h


def vector_model_angle(l, m):
    """The 'cone' half-angle arccos(m/√(l(l+1))) between L and the z axis in
    the vector model, in radians. It is never zero for l > 0."""
    return np.arccos(m / np.sqrt(l * (l + 1)))


# ============================================================================
#  Chapter 10 — The Hydrogen Atom
# ============================================================================

# --- Chapter 10: the hydrogen atom -------------------------------------------

RYDBERG_EV = HARTREE_EV / 2    # R∞hc ≈ 13.6057 eV (infinite nuclear mass)


def reduced_mass_factor(nuclear_mass=None):
    """μ/m_e = 1/(1 + m_e/M) for a nucleus of mass M in kg; 1 if M is None
    (infinitely heavy nucleus). Dimensionless."""
    return 1.0 if nuclear_mass is None else 1.0 / (1.0 + M_E / nuclear_mass)


def hydrogen_energy_ev(n, z=1, nuclear_mass=None):
    """Bohr energy E_n = −(μ/m_e) Z² R∞hc / n² in eV for a one-electron atom
    of nuclear charge Z. nuclear_mass in kg (None: infinitely heavy, the
    hartree-based E_n = −Z²/(2n²) hartree). Vectorized over n."""
    n = np.asarray(n, dtype=float)
    return -reduced_mass_factor(nuclear_mass) * z**2 * RYDBERG_EV / n**2


def hydrogen_line_nm(n_lower, n_upper, z=1, nuclear_mass=M_P):
    """Vacuum wavelength in nm of the n_upper → n_lower line of a
    one-electron atom (Rydberg formula through the Bohr energies). The
    default nuclear mass is the proton's (hydrogen)."""
    de = (hydrogen_energy_ev(n_upper, z, nuclear_mass)
          - hydrogen_energy_ev(n_lower, z, nuclear_mass)) * EV
    return H_PLANCK * C_LIGHT / de * 1e9


def air_refractive_index(vacuum_nm):
    """Refractive index of standard dry air (15 °C, 101.325 kPa, 0.045 %
    CO₂) from the vacuum wavelength in nm: the Edlén formula as revised by
    Birch & Downs and adopted by the IAU (Morton 2000). Valid 200 nm–2 μm;
    raises ValueError below 200 nm (vacuum UV, where tables quote vacuum
    wavelengths and the formula does not apply)."""
    vacuum_nm = np.asarray(vacuum_nm, dtype=float)
    if np.any(vacuum_nm < 200):
        raise ValueError("air_refractive_index: valid from 200 nm; below that, use vacuum wavelengths")
    s2 = (1e3 / vacuum_nm) ** 2                                  # (1/μm)²
    return 1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2)


def hydrogen_radial_function(n, l, r, z=1):
    """Normalized radial function R_nl(r) of hydrogen-like atoms in atomic
    units (r in Bohr radii a₀, R in a₀^(−3/2)), ∫ R² r² dr = 1:
        R_nl = √((2Z/n)³ (n−l−1)!/(2n (n+l)!)) e^(−ρ/2) ρ^l L_(n−l−1)^(2l+1)(ρ),
    ρ = 2Zr/n. Vectorized over r."""
    from math import factorial
    rho = 2 * z * np.asarray(r, dtype=float) / n
    norm = np.sqrt((2 * z / n) ** 3 * factorial(n - l - 1) / (2 * n * factorial(n + l)))
    return norm * np.exp(-rho / 2) * rho**l * special.eval_genlaguerre(n - l - 1, 2 * l + 1, rho)


def hydrogen_mean_radius(n, l):
    """Closed form ⟨r⟩_nl = (3n² − l(l + 1))/2 in units of a₀/Z."""
    return (3 * n**2 - l * (l + 1)) / 2


def log_grid(n, r_min=1e-8, r_max=200.0):
    """Logarithmic radial grid r_i = r_min e^(x_i) with x uniform (the core's
    grid on [0, ln(r_max/r_min)]). Returns (r, dx); r in the caller's units."""
    x, dx = grid(n, np.log(r_max / r_min), centered=False)
    return r_min * np.exp(x), dx


def radial_levels_log(potential, l, k=5, n=4000, r_min=1e-8, r_max=200.0, shift=-1.0):
    """Lowest k levels of the radial equation (ħ = m = 1, atomic units for
    the Coulomb problem) on a logarithmic grid. With r = eˣ and
    u(r) = √r χ(x) the equation −½u″ + [V + l(l+1)/(2r²)]u = Eu becomes
        −½χ″ + [(l + ½)²/2 + r² V(r)] χ = E r² χ,
    a generalized eigenproblem A χ = E B χ, B = diag(r²), with a uniform
    second-order stencil in x (error ∝ dx²). It is solved in shift-invert
    form around `shift`, which must lie below the lowest level: the matrix
    A − shift·B is then positive definite and the small-r points, where A
    is huge, do not spoil the accuracy. `potential` is a callable V(r).
    Returns (energies, u, r, dx) with u[:, i] = u_i(r_i) normalized so that
    Σ u² r dx = 1 (the grid version of ∫ u² dr = 1)."""
    r, dx = log_grid(n, r_min, r_max)
    diag = 1 / dx**2 + (l + 0.5) ** 2 / 2 + r**2 * potential(r)
    off = np.full(n - 1, -0.5 / dx**2)
    a = sparse.diags([off, diag, off], [-1, 0, 1], format="csc")
    b = sparse.diags(r**2, format="csc")
    w, chi = eigsh(a, k, M=b, sigma=shift, which="LM", v0=np.ones(n))
    order = np.argsort(w)
    w, chi = w[order], chi[:, order]
    u = chi * np.sqrt(r)[:, None]
    u /= np.sqrt(np.sum(u**2 * r[:, None], axis=0) * dx)
    u *= np.sign(u[np.argmax(np.abs(u) > 1e-3 * np.abs(u).max(axis=0), axis=0), np.arange(k)])
    return w, u, r, dx


def count_radial_nodes(u, tol=1e-8):
    """Number of sign changes of a sampled radial function, ignoring the
    tails where |u| < tol·max|u|."""
    u = np.asarray(u)
    big = u[np.abs(u) > tol * np.abs(u).max()]
    return int(np.sum(np.sign(big[1:]) != np.sign(big[:-1])))


# ============================================================================
#  Chapter 11 — Approximation Methods: Perturbation Theory and the Variational Principle
# ============================================================================

# --- Chapter 11: perturbation theory and the variational principle -----------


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
    (default: Ω = 1, or Ω = 2λ^(1/3) when ω² = 0, the pure quartic). Matrix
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
    w, v = _fd_lowest_levels(omega2 * x**2 / 2 + lam * x**4, h, k=1, vectors=True)
    psi = v[:, 0] / np.sqrt(h)
    return x, h, psi * np.sign(psi[n // 2]), float(w[0])


# ============================================================================
#  Chapter 12 — Identical Particles, Entanglement and Bell's Theorem
# ============================================================================

# --- Chapter 12: identical particles, entanglement and Bell's theorem ---------


def box_orbital(n, x, length=1.0):
    """Infinite-well eigenfunction √(2/L) sin(nπx/L) on [0, L]; x and L in
    the same length unit, ψ in length^(−1/2). Vectorized over x."""
    return np.sqrt(2 / length) * np.sin(n * np.pi * np.asarray(x) / length)


def two_particle_box_state(n1, n2, x, kind, length=1.0):
    """Two-particle wave function ψ(x₁, x₂) on the grid x × x (rows x₁) for
    one particle in box state n1 and one in n2 (n1 ≠ n2):
    'distinguishable' ψ_a(x₁)ψ_b(x₂), 'boson' the symmetric and 'fermion'
    the antisymmetric combination, each /√2. Units length^(−1)."""
    a = box_orbital(n1, x, length)
    b = box_orbital(n2, x, length)
    direct, exchange = np.outer(a, b), np.outer(b, a)
    if kind == "distinguishable":
        return direct
    sign = {"boson": 1.0, "fermion": -1.0}[kind]
    return (direct + sign * exchange) / np.sqrt(2)


def mean_square_separation(psi2, x, h):
    """⟨(x₁ − x₂)²⟩ = ∫∫ |ψ(x₁, x₂)|² (x₁ − x₂)² dx₁ dx₂ on the grid x × x
    with spacing h (in units of length²)."""
    sep2 = (x[:, None] - x[None, :]) ** 2
    return float(np.sum(np.abs(psi2) ** 2 * sep2) * h * h)


def slater_determinant(orbitals, positions):
    """Value of the normalized Slater determinant det[φ_i(x_j)]/√N! for N
    orbitals (callables of one coordinate) at N particle positions. It
    changes sign when two positions are swapped and vanishes when two
    orbitals coincide (Pauli exclusion)."""
    from math import factorial
    mat = np.array([[phi(xj) for xj in positions] for phi in orbitals])
    return float(np.linalg.det(mat)) / np.sqrt(factorial(len(orbitals)))


def schmidt_decomposition(psi, dims):
    """Schmidt form |ψ⟩ = Σ_k s_k |a_k⟩|b_k⟩ of a bipartite pure state with
    subsystem dimensions dims = (d_A, d_B), by the SVD of the d_A × d_B
    coefficient matrix. Returns (s, A, B): coefficients s (descending,
    Σ s² = 1), and the vectors a_k = A[:, k], b_k = B[:, k]."""
    u, s, vh = np.linalg.svd(np.asarray(psi).reshape(dims))
    return s, u, vh.T


def entanglement_entropy(psi, dims):
    """Entanglement entropy S = −Σ s_k² log₂ s_k² of a bipartite pure state,
    in bits (0 for a product state, log₂ d for a maximally entangled one)."""
    p = schmidt_decomposition(psi, dims)[0] ** 2
    p = p[p > 1e-300]
    return float(max(0.0, -np.sum(p * np.log2(p))))


def singlet_state():
    """The two-spin singlet (|↑↓⟩ − |↓↑⟩)/√2 in the basis |↑↑⟩, |↑↓⟩, |↓↑⟩, |↓↓⟩."""
    return np.array([0, 1, -1, 0], dtype=complex) / np.sqrt(2)


def spin_observable(theta, phi=0.0):
    """n·σ for the unit vector n at polar angle θ and azimuth φ (radians):
    the ±1-valued spin measurement along n, as a 2 × 2 matrix."""
    return _n_sigma(_polar_unit(theta, phi))


def spin_correlation(state, theta_a, theta_b):
    """E(a, b) = ⟨(a·σ) ⊗ (b·σ)⟩ for two spins measured along directions in
    the x–z plane at angles θ_a, θ_b from z (radians). `state` is a 4-vector
    or a 4 × 4 density matrix. For the singlet E = −cos(θ_a − θ_b)."""
    op = kron(spin_observable(theta_a), spin_observable(theta_b))
    return expectation(op, state).real


def chsh_value(state, a, a2, b, b2):
    """CHSH combination S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′) for
    measurement angles in the x–z plane (radians). Local hidden variables
    give |S| ≤ 2; quantum mechanics reaches 2√2 (Tsirelson)."""
    e = lambda x, y: spin_correlation(state, x, y)
    return e(a, b) - e(a, b2) + e(a2, b) + e(a2, b2)


def chsh_local_strategies():
    """All 16 deterministic local strategies: outcomes (A(a), A(a′), B(b),
    B(b′)) ∈ {±1}⁴, and their CHSH values AB − AB′ + A′B + A′B′. Every local
    hidden-variable model is a mixture of these. Returns a list of
    ((A, A′, B, B′), S)."""
    from itertools import product
    return [((p, q, r, s), p * r - p * s + q * r + q * s)
            for p, q, r, s in product((1, -1), repeat=4)]


def bob_state_after_alice_measures(state, theta):
    """Bob's reduced density matrix after Alice measures her spin along the
    angle θ (x–z plane) and the result is not communicated: Σ_± Tr_A[(P_± ⊗ 1)
    ρ (P_± ⊗ 1)], P_± = (1 ± n·σ)/2. Also returns the two outcome
    probabilities and Bob's two conditional states, as (ρ_B, [p₊, p₋],
    [ρ_B|₊, ρ_B|₋]). An outcome of probability 0 (below 10⁻¹⁵) has no
    conditional state; it gets the zero matrix and contributes nothing."""
    state = np.asarray(state)
    rho = np.outer(state, state.conj()) if state.ndim == 1 else state
    probs, conds = [], []
    for sign in (1, -1):
        proj = kron((SIGMA_0 + sign * spin_observable(theta)) / 2, SIGMA_0)
        branch = partial_trace(proj @ rho @ proj, (2, 2), keep=[1])
        p = np.trace(branch).real
        probs.append(p)
        conds.append(branch / p if p > 1e-15 else np.zeros_like(branch))
    return sum(p * c for p, c in zip(probs, conds)), probs, conds
