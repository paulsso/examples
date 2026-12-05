# --- Chapter 3: targets and radar cross section --------------------------------
from scipy import optimize as _optimize
from scipy import special as _special


def _sphere_mie_terms(ka):
    """Mie coefficients a_n = j_n/h_n and b_n = [x j_n]'/[x h_n]' (n = 1 … n_max,
    n_max = x + 4x^{1/3} + 2) of a perfectly conducting sphere, x = ka."""
    x = float(ka)
    n = np.arange(1, int(x + 4.0 * x ** (1.0 / 3.0) + 2.0) + 1)
    j, jp = _special.spherical_jn(n, x), _special.spherical_jn(n, x, derivative=True)
    y, yp = _special.spherical_yn(n, x), _special.spherical_yn(n, x, derivative=True)
    h, hp = j + 1j * y, jp + 1j * yp
    return n, j / h, (j + x * jp) / (h + x * hp)


def sphere_rcs_normalized(ka):
    """Monostatic RCS of a perfectly conducting sphere divided by its optical
    value πa², from the exact Mie series
        σ/πa² = (1/(ka)²) |Σ_{n≥1} (−1)ⁿ (2n+1)(a_n − b_n)|²,
    ka = 2πa/λ dimensionless. Rayleigh limit 9(ka)⁴, optical limit 1. Vectorized."""
    def one(x):
        n, a, b = _sphere_mie_terms(x)
        return abs(np.sum((-1.0) ** n * (2 * n + 1) * (a - b))) ** 2 / x**2
    return np.vectorize(one, otypes=[float])(ka)


def sphere_scattering_efficiency(ka):
    """Total scattering cross section of a perfectly conducting sphere over πa²,
    Q = (2/(ka)²) Σ (2n+1)(|a_n|² + |b_n|²) (Rayleigh (10/3)(ka)⁴, optical → 2). Vectorized."""
    def one(x):
        n, a, b = _sphere_mie_terms(x)
        return 2.0 / x**2 * np.sum((2 * n + 1) * (np.abs(a) ** 2 + np.abs(b) ** 2))
    return np.vectorize(one, otypes=[float])(ka)


def sphere_rcs(radius, frequency):
    """Monostatic RCS in m² of a perfectly conducting sphere of radius a (m) at a
    frequency in Hz (exact Mie series). Vectorized."""
    a = np.asarray(radius, dtype=float)
    return np.pi * a**2 * sphere_rcs_normalized(2.0 * np.pi * a / wavelength(frequency))


def flat_plate_rcs(area, frequency):
    """Normal-incidence RCS σ = 4πA²/λ² in m² of a flat conducting plate of area
    A (m²), large compared with λ, at a frequency in Hz. Vectorized."""
    return 4.0 * np.pi * np.asarray(area, dtype=float) ** 2 / wavelength(frequency) ** 2


def rect_plate_rcs(a, b, theta, frequency):
    """Physical-optics RCS in m² of an a × b rectangular plate (m) tilted by θ
    (rad) about its b side, the incidence plane containing the a side:
        σ = (4π a²b²/λ²) cos²θ [sin(ka sinθ)/(ka sinθ)]²,  k = 2π/λ.
    Vectorized in θ."""
    lam = wavelength(frequency)
    th = np.asarray(theta, dtype=float)
    return 4.0 * np.pi * (a * b) ** 2 / lam**2 * np.cos(th) ** 2 * np.sinc(2.0 * a * np.sin(th) / lam) ** 2


def trihedral_rcs(edge, frequency):
    """Peak RCS σ = 4πa⁴/(3λ²) in m² of a triangular trihedral corner reflector
    of edge (inner-edge) length a (m) at a frequency in Hz, on its symmetry
    axis. Vectorized."""
    return 4.0 * np.pi * np.asarray(edge, dtype=float) ** 4 / (3.0 * wavelength(frequency) ** 2)


def swerling_detection_probability(mean_snr, pfa, case=0):
    """Single-pulse probability of detection (square-law or envelope detector,
    threshold set for P_fa) of a target whose SNR fluctuates as Swerling
    `case`, mean SNR linear:
      0 (and 5): steady target, Marcum Q (detection_probability, Chapter 4);
      1, 2: exponential SNR (chi-square, 2 dof): P_d = P_fa^{1/(1 + S̄)};
      3, 4: chi-square with 4 dof: P_d = e^{−η/(1+S̄/2)} [1 + η (S̄/2)/(1 + S̄/2)²],
    with η = −ln P_fa. For one pulse cases 1/2 and 3/4 coincide. Vectorized."""
    s = np.asarray(mean_snr, dtype=float)
    eta = -np.log(pfa)
    if case in (0, 5):
        return detection_probability(s, pfa)
    if case in (1, 2):
        return np.asarray(pfa, dtype=float) ** (1.0 / (1.0 + s))
    if case in (3, 4):
        c = 1.0 + s / 2.0
        return np.exp(-eta / c) * (1.0 + eta * (s / 2.0) / c**2)
    raise ValueError("Swerling case must be 0-5")


def swerling_required_snr_db(pd, pfa, case=0):
    """Mean single-pulse SNR in dB needed for P_d at P_fa for Swerling `case`
    (root of swerling_detection_probability)."""
    return float(_optimize.brentq(
        lambda s_db: float(swerling_detection_probability(from_db10(s_db), pfa, case)) - pd, -20.0, 80.0,
        xtol=1e-12))
