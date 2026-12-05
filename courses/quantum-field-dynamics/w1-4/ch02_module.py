# --- Chapter 2: Euclidean field theory and statistical mechanics -------------


def lattice_mass(mass, spacing):
    """Dimensionless lattice mass m̂ of the 1D (or zero-momentum) free lattice
    field: cosh m̂ = 1 + m²a²/2, i.e. m̂ = 2 arcsinh(ma/2). The correlator decays
    as e^{−m̂|n|} per site, so the measured (physical) mass is m̂/a ≠ m.
    Natural units: mass in inverse length, spacing in length. Vectorized."""
    return 2.0 * np.arcsinh(np.asarray(mass) * np.asarray(spacing) / 2.0)


def lattice_propagator_1d(n, mass, spacing, sites=None):
    """Closed-form two-point function ⟨φ_n φ_0⟩ of the 1D Euclidean free lattice
    field (physical units, the field of S = Σ a[½((φ_{n+1}−φ_n)/a)² + ½m²φ²]):
        infinite lattice:  G(n) = a e^{−m̂|n|} / (2 sinh m̂),
        periodic, N sites: G(n) = a cosh(m̂(N/2 − n)) / (2 sinh m̂ sinh(N m̂/2)),
    with 0 ≤ n < N in the periodic case. Vectorized in n."""
    mh = lattice_mass(mass, spacing)
    n = np.abs(np.asarray(n, dtype=float))
    if sites is None:
        return spacing * np.exp(-mh * n) / (2 * np.sinh(mh))
    return spacing * np.cosh(mh * (sites / 2 - n)) / (2 * np.sinh(mh) * np.sinh(sites * mh / 2))


def effective_mass(correlator, spacing=1.0):
    """m_eff(n) = ln(G(n)/G(n+1))/a: the mass read off a correlator, as lattice
    practitioners do. Returns an array one shorter than `correlator`."""
    g = np.asarray(correlator, dtype=float)
    return np.log(g[:-1] / g[1:]) / spacing


def gaussian_transfer_matrix(mass, spacing, phi_max=10.0, points=201):
    """Transfer matrix of the 1D free lattice field in lattice-field units
    (φ_lat = φ/√a, so S = Σ[½(φ_{n+1}−φ_n)² + ½M²φ_n²], M = ma), discretized on
    a uniform φ grid with the trapezoid weight h:
        T_ij = h exp(−¼M²φ_i² − ½(φ_i − φ_j)² − ¼M²φ_j²).
    Symmetric. Returns (T, phi). Its eigenvalues are λ_k = √(2π) e^{−m̂(k+½)},
    i.e. T/√(2π) = e^{−aH} with H the oscillator of frequency ω = m̂/a."""
    phi = np.linspace(-phi_max, phi_max, points)
    h = phi[1] - phi[0]
    msq = (mass * spacing) ** 2
    t = np.exp(-0.25 * msq * phi[:, None] ** 2 - 0.5 * (phi[:, None] - phi[None, :]) ** 2
               - 0.25 * msq * phi[None, :] ** 2)
    return h * t, phi


def lattice_log_partition_1d(sites, mass, spacing):
    """ln Z of the periodic 1D free lattice field in lattice-field units, with
    the measure Π_n dφ_n/√(2π): ln Z = −½ ln det(−Δ_lat + m²a²), by a
    determinant of the N×N kernel (core helper free_field_kernel, a = 1)."""
    kernel = free_field_kernel((sites,), mass * spacing, 1.0)
    sign, logdet = np.linalg.slogdet(kernel)
    return float(-0.5 * logdet)


def ising_chain_correlation_length(coupling):
    """Correlation length (in lattice sites) of the 1D Ising chain at reduced
    coupling K = J/(k_B T), from the eigenvalues of its 2×2 transfer matrix
    T = [[e^K, e^−K], [e^−K, e^K]]: ξ = 1/ln(λ₀/λ₁)."""
    k = float(coupling)
    t = np.array([[np.exp(k), np.exp(-k)], [np.exp(-k), np.exp(k)]])
    lam = np.sort(np.linalg.eigvalsh(t))[::-1]
    return float(1.0 / np.log(lam[0] / lam[1]))
