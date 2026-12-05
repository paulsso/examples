# --- Chapter 2: antennas and propagation ---------------------------------------
from scipy import optimize as _optimize
from scipy import special as _special


def gain_from_aperture(effective_area, frequency):
    """Antenna gain G = 4π A_e/λ² (linear) for an effective area A_e in m² and a
    frequency in Hz. Vectorized."""
    return 4.0 * np.pi * np.asarray(effective_area, dtype=float) / wavelength(frequency) ** 2


def effective_aperture(gain_db, frequency):
    """Effective area A_e = G λ²/(4π) in m² for a gain in dBi and a frequency in Hz. Vectorized."""
    return from_db10(gain_db) * wavelength(frequency) ** 2 / (4.0 * np.pi)


def aperture_taper(name, x):
    """Aperture illumination w(x) at normalized positions x ∈ [−½, ½] (line
    aperture, x = position/D) or radii ρ = x ∈ [0, 1] for the circular
    'parabolic' taper. Names: 'uniform', 'cosine' (cos πx), 'hamming'
    (0.54 + 0.46 cos 2πx), 'parabolic' (1 − ρ², circular). Vectorized."""
    x = np.asarray(x, dtype=float)
    if name == "uniform":
        return np.ones_like(x)
    if name == "cosine":
        return np.cos(np.pi * x)
    if name == "hamming":
        return 0.54 + 0.46 * np.cos(2.0 * np.pi * x)
    if name == "parabolic":
        return 1.0 - x**2
    raise ValueError(f"unknown taper {name!r}")


def line_aperture_pattern(u, taper="uniform", n_points=2000):
    """Normalized far-field amplitude E(u)/E(0) of a line aperture of length D,
    computed as the Fourier integral E(u) = ∫ w(x) e^{i2πux} dx over
    x ∈ [−½, ½] (midpoint rule, n_points). u = (D/λ) sin θ is the angle
    variable in units of λ/D; taper is a name for aperture_taper or an
    array of n_points weights. Real for a symmetric taper. Vectorized in u."""
    x = (np.arange(n_points) + 0.5) / n_points - 0.5
    w = aperture_taper(taper, x) if isinstance(taper, str) else np.asarray(taper, dtype=float)
    u = np.asarray(u, dtype=float)
    e = np.cos(2.0 * np.pi * np.multiply.outer(u, x)) @ w   # symmetric taper: the sine part cancels
    return e / np.sum(w)


def circular_aperture_pattern(u, taper="uniform", n_points=200):
    """Normalized far-field amplitude of a circular aperture of diameter D with a
    radial illumination w(ρ), ρ = r/(D/2): the Hankel transform
    E(u) = ∫₀¹ w(ρ) J₀(πuρ) ρ dρ / ∫₀¹ w(ρ) ρ dρ (Gauss–Legendre, n_points),
    with u = (D/λ) sin θ. Uniform illumination gives the Airy pattern
    2J₁(πu)/(πu). Vectorized in u."""
    nodes, weights = np.polynomial.legendre.leggauss(n_points)
    rho = 0.5 * (nodes + 1.0)
    wq = 0.5 * weights * rho * aperture_taper(taper, rho)
    u = np.asarray(u, dtype=float)
    return _special.j0(np.pi * np.multiply.outer(u, rho)) @ wq / np.sum(wq)


def taper_efficiency(taper, n_points=2000):
    """Aperture (taper) efficiency of a line aperture, |∫w|²/∫w² (≤ 1): the gain
    relative to uniform illumination of the same length."""
    x = (np.arange(n_points) + 0.5) / n_points - 0.5
    w = aperture_taper(taper, x) if isinstance(taper, str) else np.asarray(taper, dtype=float)
    return float(np.sum(w) ** 2 / (n_points * np.sum(w**2)))


def beam_metrics(pattern, u_max=6.0, n_grid=6001):
    """Half-power beamwidth, first-null position and peak sidelobe of a symmetric
    amplitude pattern E(u) (a callable, E(0) = 1, u in units of λ/D).
    Returns (hpbw, first_null, peak_sidelobe_db): the beamwidth is 2u at
    |E|² = ½ (root-found), the null is the first minimum of |E|, and the
    sidelobe is 20 log₁₀ of the largest |E| beyond it (refined by a bounded
    maximization)."""
    u = np.linspace(0.0, u_max, n_grid)
    a = np.abs(pattern(u))
    i_half = int(np.argmax(a**2 < 0.5))
    hpbw = 2.0 * _optimize.brentq(lambda v: abs(float(pattern(v))) ** 2 - 0.5, u[i_half - 1], u[i_half])
    i_null = i_half + int(np.argmax(np.diff(a[i_half:]) > 0))
    null = _optimize.minimize_scalar(lambda v: abs(float(pattern(v))),
                                     bounds=(u[i_null - 1], u[i_null + 1]), method="bounded",
                                     options={"xatol": 1e-10}).x
    j = i_null + int(np.argmax(a[i_null:]))
    lo, hi = u[max(j - 1, i_null)], u[min(j + 1, n_grid - 1)]
    peak = -_optimize.minimize_scalar(lambda v: -abs(float(pattern(v))), bounds=(lo, hi),
                                      method="bounded", options={"xatol": 1e-10}).fun
    return float(hpbw), float(null), float(db20(peak))


def radar_horizon(height, k_factor=4.0 / 3.0):
    """Distance to the radar horizon d ≈ √(2 k R_e h) in metres for an antenna
    (or target) height h in m over a smooth Earth of effective radius
    k·R_e (k = 4/3 for the standard atmosphere). Vectorized."""
    return np.sqrt(2.0 * k_factor * R_EARTH * np.asarray(height, dtype=float))


def flat_earth_propagation_factor(target_range, radar_height, target_height, frequency):
    """One-way pattern-propagation factor F = 2|sin(2π h_r h_t/(λR))| (amplitude,
    relative to free space) of the two-ray flat-earth model with reflection
    coefficient −1; heights and range in m, frequency in Hz. The received
    power scales by F⁴. Vectorized."""
    lam = wavelength(frequency)
    return 2.0 * np.abs(np.sin(2.0 * np.pi * np.asarray(radar_height, dtype=float)
                               * np.asarray(target_height, dtype=float)
                               / (lam * np.asarray(target_range, dtype=float))))


def two_ray_propagation_factor(target_range, radar_height, target_height, frequency,
                               reflection=-1.0):
    """One-way pattern-propagation factor |1 + Γ e^{ikΔ}| of the direct ray and
    the ray reflected by a flat earth, from the exact path difference
    Δ = √(R² + (h_r + h_t)²) − √(R² + (h_t − h_r)²) (R ground range, m;
    heights in m; frequency in Hz; reflection coefficient Γ). Vectorized."""
    lam = wavelength(frequency)
    r = np.asarray(target_range, dtype=float)
    hr, ht = np.asarray(radar_height, dtype=float), np.asarray(target_height, dtype=float)
    delta = np.sqrt(r**2 + (ht + hr) ** 2) - np.sqrt(r**2 + (ht - hr) ** 2)
    return np.abs(1.0 + reflection * np.exp(2j * np.pi * delta / lam))


def two_way_atmospheric_loss_db(target_range, one_way_db_per_km):
    """Two-way atmospheric loss 2αR in dB for a range in m and a one-way
    specific attenuation α in dB/km. Vectorized."""
    return 2.0 * np.asarray(one_way_db_per_km, dtype=float) * np.asarray(target_range, dtype=float) / 1e3


def max_detection_range_attenuated(snr_required_db, one_way_db_per_km, peak_power, gain_db,
                                   frequency, rcs, bandwidth, noise_figure_db=0.0, losses_db=0.0,
                                   temperature=T0):
    """Maximum detection range in m with a two-way atmospheric loss 2αR added
    to the radar equation: the root of SNR(R) − 2αR = SNR_req (dB), which
    has no closed form. Units as radar_equation_snr; α in dB/km (scalar)."""
    r_free = float(max_detection_range(snr_required_db, peak_power, gain_db, frequency, rcs,
                                       bandwidth, noise_figure_db, losses_db, temperature))

    def excess(r):
        snr = radar_equation_snr(peak_power, gain_db, frequency, rcs, r, bandwidth,
                                 noise_figure_db, losses_db, temperature)
        return float(db10(snr)) - float(two_way_atmospheric_loss_db(r, one_way_db_per_km)) - snr_required_db

    return float(_optimize.brentq(excess, 1e-3 * r_free, r_free)) if one_way_db_per_km > 0 else r_free
