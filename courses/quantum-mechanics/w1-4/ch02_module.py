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
