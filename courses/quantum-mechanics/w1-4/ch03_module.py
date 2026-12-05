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
