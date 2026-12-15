"""radar.py — the shared code of the Radar Engineering: From the Radar Equation to Synthetic Aperture Radar course.

The chapter notebooks (notebooks/chNN-*.ipynb) import this module, and
theory_examples.py checks every number THEORY.md quotes through it.
Units: SI and dB (10 log₁₀ for power, 20 log₁₀ for amplitude), as each
function's docstring says. Signals are complex baseband arrays.

Random functions take an `rng` argument (a np.random.Generator). With
rng=None each call makes a fresh generator seeded with 0, so two calls
give the same noise: pass one shared generator for independent draws.
"""

# ============================================================================
#  Shared core: constants, decibels, noise and complex-baseband helpers.
#  Chapter functions follow below, one block per chapter.
# ============================================================================

import math

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
from scipy import constants as sc
from scipy import linalg, optimize, special, stats
from scipy import signal as sps
from scipy.signal import windows

# --- Physical constants (CODATA 2022, via scipy.constants) ------------------
C_LIGHT = sc.c                 # m/s
K_B = sc.k                     # J/K
T0 = 290.0                     # K, the IEEE reference noise temperature
R_EARTH = 6371.0e3             # m, mean Earth radius


# --- Decibels -----------------------------------------------------------------
def db10(x):
    """Power ratio in dB: 10 log₁₀ x. Vectorized; 0 gives −inf (no warning)."""
    with np.errstate(divide="ignore"):
        return 10.0 * np.log10(np.asarray(x, dtype=float))


def db20(x):
    """Amplitude ratio in dB: 20 log₁₀ |x|. Vectorized; 0 gives −inf (no warning)."""
    with np.errstate(divide="ignore"):
        return 20.0 * np.log10(np.abs(np.asarray(x)))


def from_db10(db):
    """Power ratio from dB: 10^(dB/10). Vectorized."""
    return 10.0 ** (np.asarray(db, dtype=float) / 10.0)


def from_db20(db):
    """Amplitude ratio from dB: 10^(dB/20). Vectorized."""
    return 10.0 ** (np.asarray(db, dtype=float) / 20.0)


def wavelength(frequency):
    """λ = c/f in metres for a carrier frequency in Hz."""
    return C_LIGHT / np.asarray(frequency, dtype=float)


# --- Noise and complex baseband -----------------------------------------------
def thermal_noise_power(bandwidth, noise_figure_db=0.0, temperature=T0):
    """Receiver noise power k T B F in watts (bandwidth in Hz, F in dB)."""
    return K_B * temperature * bandwidth * from_db10(noise_figure_db)


def complex_noise(shape, power=1.0, rng=None):
    """Circular complex Gaussian noise with E|n|² = power. Pass a seeded
    np.random.Generator for reproducible results."""
    rng = np.random.default_rng(0) if rng is None else rng
    return np.sqrt(power / 2.0) * (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))


def energy(signal, dt=1.0):
    """Signal energy Σ|s|² dt."""
    return float(np.sum(np.abs(np.asarray(signal)) ** 2) * dt)


def fft_correlate(x, h):
    """Linear cross-correlation y[n] = Σ_k x[k + n] h*[k] (lags −(len h − 1) …
    len x − 1) by FFT, returned with the zero lag at index len(h) − 1.
    Equals np.correlate(x, h, "full"); this is the matched filter for h."""
    x, h = np.asarray(x, dtype=complex), np.asarray(h, dtype=complex)
    n = len(x) + len(h) - 1
    nfft = 1 << (n - 1).bit_length()
    y = np.fft.ifft(np.fft.fft(x, nfft) * np.conj(np.fft.fft(h, nfft)))
    return np.concatenate([y[nfft - (len(h) - 1):], y[:len(x)]]) if len(h) > 1 else y[:len(x)]

# ============================================================================
#  Chapter 1 — Radar Fundamentals: Echoes, Range and the Radar Equation
# ============================================================================

# --- Chapter 1: echoes, range and the radar equation -------------------------


def watts_to_dbm(power):
    """Power in dBm (10 log₁₀ of the power in milliwatts) from watts. Vectorized."""
    return db10(np.asarray(power, dtype=float) / 1e-3)


def dbm_to_watts(dbm):
    """Power in watts from dBm. Vectorized."""
    return 1e-3 * from_db10(dbm)


def range_from_delay(delay):
    """Target range R = cτ/2 in metres for a two-way delay τ in seconds. Vectorized."""
    return C_LIGHT * np.asarray(delay, dtype=float) / 2.0


def delay_from_range(target_range):
    """Two-way delay τ = 2R/c in seconds for a range R in metres. Vectorized."""
    return 2.0 * np.asarray(target_range, dtype=float) / C_LIGHT


def unambiguous_range(prf):
    """Maximum unambiguous range c/(2·PRF) in metres for a PRF in Hz. Vectorized."""
    return C_LIGHT / (2.0 * np.asarray(prf, dtype=float))


def apparent_range(target_range, prf):
    """Range in metres at which a target at true range R (m) appears with a
    pulse repetition frequency PRF (Hz): R mod c/(2·PRF). Vectorized."""
    return np.mod(np.asarray(target_range, dtype=float), unambiguous_range(prf))


def pulse_range_resolution(pulse_width):
    """Range resolution cτ/2 in metres of an uncoded pulse of width τ (s). Vectorized."""
    return C_LIGHT * np.asarray(pulse_width, dtype=float) / 2.0


def radar_equation_snr(peak_power, gain_db, frequency, rcs, target_range, bandwidth,
                       noise_figure_db=0.0, losses_db=0.0, temperature=T0):
    """Single-pulse SNR (linear power ratio) of the monostatic radar equation

        SNR = P_t G² λ² σ / ((4π)³ R⁴ k T B F L)

    with P_t in W, the antenna gain G in dBi (same antenna on transmit and
    receive), the carrier frequency in Hz, the RCS σ in m², the range R in m,
    the noise bandwidth B in Hz, the noise figure F and the system losses L
    in dB, and the noise temperature T in K. Vectorized over every argument."""
    lam = wavelength(frequency)
    g = from_db10(gain_db)
    signal = (np.asarray(peak_power, dtype=float) * g**2 * lam**2 * np.asarray(rcs, dtype=float)
              / ((4.0 * np.pi) ** 3 * np.asarray(target_range, dtype=float) ** 4))
    noise = thermal_noise_power(bandwidth, noise_figure_db, temperature) * from_db10(losses_db)
    return signal / noise


def radar_link_budget(peak_power, gain_db, frequency, rcs, target_range, bandwidth,
                      noise_figure_db=0.0, losses_db=0.0, temperature=T0):
    """The radar equation as a dB link budget: a list of (term, dB) rows whose
    sum is the single-pulse SNR in dB. Same arguments and units as
    radar_equation_snr (scalars). The terms are P_t (dBW), G² (dB), λ²
    (dB m²), σ (dBsm), −(4π)³, −R⁴ (dB m⁴), −kT (dBW/Hz), −B (dB Hz), −F, −L."""
    lam = float(wavelength(frequency))
    return [
        ("P_t   (dBW)", float(db10(peak_power))),
        ("G^2   (dB)", 2.0 * float(gain_db)),
        ("lam^2 (dB m^2)", float(db10(lam**2))),
        ("sigma (dBsm)", float(db10(rcs))),
        ("-(4 pi)^3", -float(db10((4.0 * np.pi) ** 3))),
        ("-R^4  (dB m^4)", -float(db10(float(target_range) ** 4))),
        ("-kT   (dBW/Hz)", -float(db10(K_B * temperature))),
        ("-B    (dB Hz)", -float(db10(bandwidth))),
        ("-F    (dB)", -float(noise_figure_db)),
        ("-L    (dB)", -float(losses_db)),
    ]


def max_detection_range(snr_required_db, peak_power, gain_db, frequency, rcs, bandwidth,
                        noise_figure_db=0.0, losses_db=0.0, temperature=T0):
    """Range in metres at which the radar equation's single-pulse SNR equals the
    required SNR (dB): R_max = [P_t G² λ² σ / ((4π)³ k T B F L SNR_min)]^(1/4).
    Same units as radar_equation_snr. Vectorized."""
    snr_at_1m = radar_equation_snr(peak_power, gain_db, frequency, rcs, 1.0, bandwidth,
                                   noise_figure_db, losses_db, temperature)
    return (snr_at_1m / from_db10(snr_required_db)) ** 0.25


def simulate_pulse_echoes(target_ranges, target_amplitudes, prf, pulse_width, sample_rate,
                          n_pulses, noise_power=0.0, rng=None):
    """Complex-baseband receive data of a pulsed radar as a (n_pulses, n_fast)
    array: row m is the m-th pulse repetition interval (PRI = 1/PRF, s),
    sampled at sample_rate (Hz) from the instant pulse m is transmitted.

    Pulse k is a rectangular pulse of width pulse_width (s), sent at t = k·PRI.
    A target at range R (m) with complex amplitude a returns a copy delayed
    by 2R/c, rounded to the nearest sample, so an echo with delay > PRI
    lands in a later row ("second-time-around"). Echoes of pulses sent
    before row 0 are absent. Optional circular Gaussian noise of power
    noise_power per sample (seed rng for reproducible runs)."""
    n_fast = int(round(sample_rate / prf))
    n_pulse = max(1, int(round(pulse_width * sample_rate)))
    total = n_pulses * n_fast
    rx = np.zeros(total, dtype=complex)
    for r, a in zip(np.atleast_1d(target_ranges), np.atleast_1d(target_amplitudes)):
        d = int(round(float(delay_from_range(r)) * sample_rate))
        for k in range(n_pulses):
            start = k * n_fast + d
            if start >= total:
                break
            rx[start:min(start + n_pulse, total)] += a
    if noise_power > 0.0:
        rx += complex_noise(total, noise_power, rng)
    return rx.reshape(n_pulses, n_fast)


# ============================================================================
#  Chapter 2 — Antennas and Propagation
# ============================================================================

# --- Chapter 2: antennas and propagation ---------------------------------------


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
    return special.j0(np.pi * np.multiply.outer(u, rho)) @ wq / np.sum(wq)


def taper_efficiency(taper, n_points=2000):
    """Aperture (taper) efficiency of a line aperture, |∫w|²/∫w² (≤ 1): the gain
    relative to uniform illumination of the same length. taper is a name for
    aperture_taper (sampled at n_points midpoints) or an array of weights, of
    any length; both go through array_taper_efficiency."""
    if isinstance(taper, str):
        taper = aperture_taper(taper, (np.arange(n_points) + 0.5) / n_points - 0.5)
    return array_taper_efficiency(np.asarray(taper, dtype=float))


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
    hpbw = 2.0 * optimize.brentq(lambda v: abs(float(pattern(v))) ** 2 - 0.5, u[i_half - 1], u[i_half])
    i_null = i_half + int(np.argmax(np.diff(a[i_half:]) > 0))
    null = optimize.minimize_scalar(lambda v: abs(float(pattern(v))),
                                     bounds=(u[i_null - 1], u[i_null + 1]), method="bounded",
                                     options={"xatol": 1e-10}).x
    j = i_null + int(np.argmax(a[i_null:]))
    lo, hi = u[max(j - 1, i_null)], u[min(j + 1, n_grid - 1)]
    peak = -optimize.minimize_scalar(lambda v: -abs(float(pattern(v))), bounds=(lo, hi),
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

    return float(optimize.brentq(excess, 1e-3 * r_free, r_free)) if one_way_db_per_km > 0 else r_free


# ============================================================================
#  Chapter 3 — Targets and Radar Cross Section
# ============================================================================

# --- Chapter 3: targets and radar cross section --------------------------------


def _sphere_mie_terms(ka):
    """Mie coefficients a_n = j_n/h_n and b_n = [x j_n]'/[x h_n]' (n = 1 … n_max,
    n_max = x + 4x^{1/3} + 2) of a perfectly conducting sphere, x = ka."""
    x = float(ka)
    n = np.arange(1, int(x + 4.0 * x ** (1.0 / 3.0) + 2.0) + 1)
    j, jp = special.spherical_jn(n, x), special.spherical_jn(n, x, derivative=True)
    y, yp = special.spherical_yn(n, x), special.spherical_yn(n, x, derivative=True)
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
    return float(optimize.brentq(
        lambda s_db: float(swerling_detection_probability(from_db10(s_db), pfa, case)) - pd, -20.0, 80.0,
        xtol=1e-12))


# ============================================================================
#  Chapter 4 — Noise and Detection
# ============================================================================

# --- Chapter 4: noise and detection --------------------------------------------


def noise_temperature(noise_figure_db):
    """Effective input noise temperature T_e = T₀(F − 1) in K for a noise figure in dB. Vectorized."""
    return T0 * (from_db10(noise_figure_db) - 1.0)


def friis_noise_figure(noise_figures_db, gains_db):
    """Noise figure in dB of a cascade of stages (Friis):
        F = F₁ + (F₂ − 1)/G₁ + (F₃ − 1)/(G₁G₂) + …,
    from per-stage noise figures and available gains in dB (lists, input first)."""
    f = from_db10(noise_figures_db)
    g = from_db10(gains_db)
    g_before = np.concatenate([[1.0], np.cumprod(g)[:-1]])
    return float(db10(f[0] + np.sum((f[1:] - 1.0) / g_before[1:])))


def simulate_receiver_cascade(noise_figures_db, gains_db, n_samples, rng=None):
    """Monte Carlo noise factor of a cascade: complex noise of power kT₀B (= 1)
    enters; each stage adds its own noise kT₀B(F_i − 1) referred to its input,
    then multiplies the power by G_i. Returns the measured output noise power
    over (G_total kT₀B), an estimate of F (linear) with relative standard
    error 1/√n_samples. Seed rng for reproducible runs."""
    rng = np.random.default_rng(0) if rng is None else rng
    x = complex_noise(n_samples, 1.0, rng)
    for nf, g in zip(np.atleast_1d(noise_figures_db), np.atleast_1d(gains_db)):
        x = (x + complex_noise(n_samples, float(from_db10(nf)) - 1.0, rng)) * np.sqrt(from_db10(g))
    return float(np.mean(np.abs(x) ** 2) / from_db10(np.sum(gains_db)))


def rician_pdf(r, amplitude, sigma=1.0):
    """Probability density of the envelope r = |A + n| of a constant phasor of
    amplitude A plus circular Gaussian noise with variance σ² per quadrature
    (Rice): p(r) = (r/σ²) exp(−(r² + A²)/(2σ²)) I₀(rA/σ²); A = 0 gives the
    Rayleigh density. r, A, σ in the same (volt-like) units. Vectorized."""
    r = np.asarray(r, dtype=float)
    z = r * amplitude / sigma**2
    return r / sigma**2 * np.exp(-((r - amplitude) ** 2) / (2.0 * sigma**2)) * special.i0e(z)


def envelope_threshold(pfa, sigma=1.0):
    """Envelope threshold T = σ √(−2 ln P_fa) that Rayleigh noise (σ² per
    quadrature) exceeds with probability P_fa. Vectorized."""
    return sigma * np.sqrt(-2.0 * np.log(np.asarray(pfa, dtype=float)))


def marcum_q(a, b):
    """Marcum Q function Q₁(a, b) = ∫_b^∞ x e^{−(x² + a²)/2} I₀(ax) dx, the
    probability that a Rician envelope with A/σ = a exceeds b·σ
    (noncentral chi-square, 2 dof). Vectorized."""
    a, b = np.broadcast_arrays(np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    return np.where(a == 0, np.exp(-b**2 / 2.0), stats.ncx2.sf(b**2, 2, np.where(a == 0, 1.0, a**2)))


def detection_probability(snr, pfa, n_pulses=1):
    """P_d of a steady (Swerling 0) target with n pulses noncoherently integrated
    by a square-law detector, threshold set for P_fa; snr is the linear
    per-pulse SNR A²/(2σ²). For n = 1 this is Q₁(√(2 SNR), √(−2 ln P_fa)).
    The threshold of the sum of n unit-mean exponentials is the inverse
    regularized gamma function; with signal, 2·sum is noncentral χ²(2n, 2n·SNR).
    Vectorized in snr."""
    eta = special.gammainccinv(n_pulses, pfa)
    s = np.asarray(snr, dtype=float)
    return stats.ncx2.sf(2.0 * eta, 2 * n_pulses, 2.0 * n_pulses * s)


def required_snr_db(pd, pfa, n_pulses=1):
    """Per-pulse SNR in dB for P_d at P_fa with n pulses noncoherently
    integrated (steady target, square law; root of detection_probability)."""
    return float(optimize.brentq(lambda s_db: float(detection_probability(from_db10(s_db), pfa, n_pulses)) - pd,
                                  -30.0, 40.0, xtol=1e-12))


def albersheim_snr_db(pd, pfa, n_pulses=1):
    """Albersheim's (1981) approximation to the per-pulse SNR in dB for P_d and
    P_fa with n pulses noncoherently integrated (steady target, linear
    detector):
        SNR = −5 log₁₀ n + (6.2 + 4.54/√(n + 0.44)) log₁₀(A + 0.12AB + 1.7B),
    A = ln(0.62/P_fa), B = ln(P_d/(1 − P_d)). Stated accuracy 0.2 dB for
    10⁻⁷ ≤ P_fa ≤ 10⁻³, 0.1 ≤ P_d ≤ 0.9, 1 ≤ n ≤ 8096. Vectorized."""
    a = np.log(0.62 / np.asarray(pfa, dtype=float))
    b = np.log(np.asarray(pd, dtype=float) / (1.0 - np.asarray(pd, dtype=float)))
    n = np.asarray(n_pulses, dtype=float)
    return -5.0 * np.log10(n) + (6.2 + 4.54 / np.sqrt(n + 0.44)) * np.log10(a + 0.12 * a * b + 1.7 * b)


def monte_carlo_detection_probability(snr, pfa, n_trials, n_pulses=1, swerling=0, rng=None):
    """Fraction of n_trials in which the square-law sum of n pulses of
    signal-plus-noise crosses the P_fa threshold (unit noise power per pulse,
    linear mean SNR per pulse). Swerling 0: steady amplitude; 1: one
    exponential power per trial; 2: an independent exponential power per
    pulse; 3, 4: the same with chi-square 4-dof power. snr = 0 measures P_fa.
    Seed rng for reproducible runs; the standard error is √(p(1 − p)/n_trials)."""
    rng = np.random.default_rng(0) if rng is None else rng
    eta = special.gammainccinv(n_pulses, pfa)
    shape = (n_trials, n_pulses)
    if swerling == 0:
        power = np.full(shape, float(snr))
    else:
        dof = 1 if swerling in (1, 2) else 2               # Gamma shape: exponential or chi-square 4 dof
        per = shape if swerling in (2, 4) else (n_trials, 1)
        power = np.broadcast_to(rng.gamma(dof, float(snr) / dof, size=per), shape)
    phase = np.exp(2j * np.pi * rng.random(shape))
    z = np.sum(np.abs(np.sqrt(power) * phase + complex_noise(shape, 1.0, rng)) ** 2, axis=1)
    return float(np.mean(z > eta))


# ============================================================================
#  Chapter 5 — The Matched Filter
# ============================================================================

# --- Chapter 5: the matched filter -------------------------------------------


def rect_pulse(duration, sample_rate, amplitude=1.0):
    """Rectangular pulse of `duration` seconds sampled at `sample_rate` Hz:
    round(duration·fs) complex samples of the given amplitude (√W at a 1 Ω
    reference, so |s|² is power in W)."""
    n = int(round(duration * sample_rate))
    return np.full(n, amplitude, dtype=complex)


def matched_filter_output_snr(waveform, noise_power=1.0, n_trials=4000, rng=None):
    """Monte Carlo output SNR (linear power ratio) of the filter matched to
    `waveform`, sampled at the signal peak (zero lag).

    The signal term is |Σ|s|²|² = E²; the noise term is the mean of |Σ n s*|²
    over `n_trials` draws of circular complex noise with power `noise_power`
    per sample. The closed form is E/σ² (E = Σ|s|², σ² = noise_power), the
    discrete version of 2E/N₀. Returns (snr, standard error of snr)."""
    rng = np.random.default_rng(0) if rng is None else rng
    s = np.asarray(waveform, dtype=complex)
    peak = abs(np.vdot(s, s)) ** 2
    noise = complex_noise((n_trials, len(s)), noise_power, rng)
    out = np.abs(noise @ np.conj(s)) ** 2
    mean_noise = out.mean()
    snr = peak / mean_noise
    return float(snr), float(snr * out.std(ddof=1) / mean_noise / np.sqrt(n_trials))


def filter_efficiency(pulse, impulse_response):
    """Cauchy–Schwarz efficiency η = max_t |(s ∗ h)(t)|² / (‖s‖² ‖h‖²) of a
    filter h applied to a pulse s (both sampled on the same grid).

    η ≤ 1 with equality only for the matched filter h ∝ s*(−t); the mismatch
    loss is −10 log₁₀ η dB. Dimensionless; the sample spacing cancels."""
    s = np.asarray(pulse, dtype=complex)
    h = np.asarray(impulse_response, dtype=complex)
    y = sps.fftconvolve(s, h)
    return float(np.max(np.abs(y)) ** 2 / (np.sum(np.abs(s) ** 2) * np.sum(np.abs(h) ** 2)))


def rect_mismatch_efficiency(bandwidth_time, kind="rc", samples_per_pulse=None, span=2000.0):
    """Efficiency η (linear) of a rectangular pulse of length τ through a
    non-matched filter whose 3-dB bandwidth B (two-sided, i.e. the bandpass
    width; the baseband cutoff is B/2) gives the product Bτ = `bandwidth_time`.

    kind = "rc": single-pole RC low-pass, h(t) = e^(−t/RC), RC = 1/(πB).
    kind = "ideal": brick-wall low-pass of cutoff B/2, h(t) = sinc(Bt),
    truncated to |t| ≤ span·τ. Both are computed by time-domain convolution
    on a grid of `samples_per_pulse` samples per τ (default 400 for "rc",
    with midpoint samples, and 100 for "ideal", whose band-limited sinc is
    sampled above its Nyquist rate)."""
    if samples_per_pulse is None:
        samples_per_pulse = 400 if kind == "rc" else 100
    dt = 1.0 / samples_per_pulse            # τ = 1
    pulse = np.ones(samples_per_pulse)
    b = float(bandwidth_time)
    if kind == "rc":
        rc = 1.0 / (np.pi * b)
        t = (np.arange(int(np.ceil(40 * rc / dt))) + 0.5) * dt
        h = np.exp(-t / rc)
    elif kind == "ideal":
        m = int(round(span / dt))
        t = np.arange(-m, m + 1) * dt
        h = np.sinc(b * t)
    else:
        raise ValueError("kind must be 'rc' or 'ideal'")
    return filter_efficiency(pulse, h)


def optimum_mismatch(kind="rc", bracket=(0.05, 3.0)):
    """Bτ that maximizes the efficiency of `rect_mismatch_efficiency` for the
    given filter kind, and the loss there in dB. Returns (Bτ, loss_dB)."""
    res = optimize.minimize_scalar(lambda x: -rect_mismatch_efficiency(x, kind),
                                   bounds=bracket, method="bounded",
                                   options={"xatol": 1e-5})
    return float(res.x), float(-db10(-res.fun))


def straddle_loss_db(mf_output, step):
    """Straddle (range-sampling) loss of a finely sampled matched-filter
    output when it is sampled only every `step` fine samples.

    Each of the `step` sampling phases keeps the largest sample it sees; its
    loss is 20 log₁₀(max over the kept samples / true peak), a negative
    number in dB. Returns (worst-case loss dB, mean loss dB over phases)."""
    y = np.abs(np.asarray(mf_output))
    peak = y.max()
    losses = np.array([db20(y[p::step].max() / peak) for p in range(step)])
    return float(losses.min()), float(losses.mean())


# ============================================================================
#  Chapter 6 — Pulse Compression with Linear FM
# ============================================================================

# --- Chapter 6: pulse compression with linear FM -----------------------------


def lfm_chirp(bandwidth, duration, sample_rate):
    """Unit-amplitude linear-FM pulse s(t) = exp(iπ k t²), k = B/T in Hz/s,
    sampled at `sample_rate` Hz on round(T·fs) instants centred on t = 0, so
    the instantaneous frequency k·t sweeps −B/2 … +B/2 (bandwidth B in Hz,
    duration T in s). Returns (t, s)."""
    n = int(round(duration * sample_rate))
    t = (np.arange(n) - (n - 1) / 2.0) / sample_rate
    k = bandwidth / duration
    return t, np.exp(1j * np.pi * k * t ** 2)


def instantaneous_frequency(signal, sample_rate):
    """Instantaneous frequency in Hz of a complex baseband signal, from the
    phase advance between neighbouring samples: f[n] = fs·arg(s[n+1] s*[n])/2π,
    valid at the midpoints between samples (|f| < fs/2)."""
    s = np.asarray(signal, dtype=complex)
    return sample_rate * np.angle(s[1:] * np.conj(s[:-1])) / (2.0 * np.pi)


def compression_taper(name, n):
    """Amplitude taper of length n: "rect", "hamming" (0.54 + 0.46 cos, the
    aperture_taper of Chapter 2) or "hann", in the symmetric form that is
    zero-phase about the pulse centre."""
    x = (np.arange(n) - (n - 1) / 2.0) / n
    if name in (None, "rect"):
        return np.ones(n)
    if name == "hann":
        return 0.5 + 0.5 * np.cos(2.0 * np.pi * x)
    return aperture_taper(name, x)


def pulse_compress(received, reference, window=None):
    """Pulse compression: the matched filter for `reference`, optionally
    weighted by an amplitude taper (a name for `compression_taper`, or an array) applied
    to the reference. For a linear-FM pulse, time maps onto frequency (f = kt),
    so a time taper on the reference is a spectral weighting. Output by
    `fft_correlate`, zero lag at index len(reference) − 1."""
    ref = np.asarray(reference, dtype=complex)
    if window is not None:
        ref = ref * (compression_taper(window, len(ref)) if isinstance(window, str) else np.asarray(window))
    return fft_correlate(received, ref)


def window_snr_loss_db(window):
    """SNR loss in dB (positive) of an amplitude taper w on a matched filter:
    10 log₁₀(N Σw² / (Σw)²), the taper's equivalent noise bandwidth in bins
    (−10 log₁₀ of array_taper_efficiency)."""
    return float(db10(1.0 / array_taper_efficiency(np.asarray(window, dtype=float))))


def compressed_pulse_metrics(output, sample_rate, upsample=16):
    """Peak position, 3-dB width and peak sidelobe of a compressed pulse.

    The output is first interpolated `upsample` times by FFT zero padding
    (exact for a band-limited output sampled above its Nyquist rate, as a
    compressed pulse is when fs > B). The mainlobe runs from the peak to the
    first local minimum of |y| on each side. Returns (peak_time, width_3db,
    peak_sidelobe_db): the peak time (s, from index 0 of `output`, refined
    by a parabola through the three largest samples), the 3-dB width (s,
    linear interpolation) and the highest sidelobe in dB (20 log₁₀, re the
    peak)."""
    y0 = np.asarray(output, dtype=complex)
    n = len(y0)
    spec = np.fft.fft(y0)
    m = n * upsample
    padded = np.zeros(m, dtype=complex)
    h = (n + 1) // 2
    padded[:h] = spec[:h]
    padded[m - (n - h):] = spec[h:]
    y = np.abs(np.fft.ifft(padded) * upsample)
    fs = sample_rate * upsample
    i = int(np.argmax(y))
    a, b, c = y[i - 1], y[i], y[i + 1]
    peak = b - 0.125 * (a - c) ** 2 / (a - 2 * b + c)
    peak_time = (i + 0.5 * (a - c) / (a - 2 * b + c)) / fs
    lo = i
    while lo > 0 and y[lo - 1] < y[lo]:
        lo -= 1
    hi = i
    while hi < len(y) - 1 and y[hi + 1] < y[hi]:
        hi += 1
    side = np.concatenate([y[:lo + 1], y[hi:]])
    half = peak / np.sqrt(2.0)
    j = i
    while y[j] >= half:
        j -= 1
    left = j + (half - y[j]) / (y[j + 1] - y[j])
    j = i
    while y[j] >= half:
        j += 1
    right = j - (half - y[j]) / (y[j - 1] - y[j])
    return float(peak_time), float((right - left) / fs), float(db20(side.max() / peak))


def stretch_beat_signal(delays, amplitudes, bandwidth, duration, sample_rate):
    """Stretch (dechirp-on-receive) processing: the mixer output of echoes of
    an LFM pulse (B Hz, T s) at the given delays (s) and complex amplitudes,
    multiplied by the conjugate of the reference chirp and sampled at the
    low ADC rate `sample_rate`. Each echo becomes a tone at −k·delay
    (k = B/T). The mixing is done on the analogue signals, so the ADC needs
    only the beat bandwidth, not B. Returns (t, beat)."""
    n = int(round(duration * sample_rate))
    t = (np.arange(n) - (n - 1) / 2.0) / sample_rate
    k = bandwidth / duration
    beat = np.zeros(n, dtype=complex)
    for tau, amp in zip(np.atleast_1d(delays), np.atleast_1d(amplitudes)):
        inside = np.abs(t - tau) <= duration / 2.0
        beat += inside * amp * np.exp(1j * np.pi * k * ((t - tau) ** 2 - t ** 2))
    return t, beat


def stretch_range_profile(beat, sample_rate, chirp_rate, n_fft=None):
    """Range profile from a dechirped signal: FFT, then beat frequency f ↦
    range R = −c f/(2k) (k = chirp rate in Hz/s). Returns (ranges in m,
    |FFT|), ranges ascending."""
    n_fft = len(beat) if n_fft is None else n_fft
    spec = np.fft.fftshift(np.fft.fft(beat, n_fft))
    f = np.fft.fftshift(np.fft.fftfreq(n_fft, 1.0 / sample_rate))
    ranges = -C_LIGHT * f / (2.0 * chirp_rate)
    order = np.argsort(ranges)
    return ranges[order], np.abs(spec[order])


# ============================================================================
#  Chapter 7 — The Ambiguity Function
# ============================================================================

# --- Chapter 7: the ambiguity function ---------------------------------------

BARKER_CODES = {
    2: (1, -1),
    3: (1, 1, -1),
    4: (1, 1, -1, 1),
    5: (1, 1, 1, -1, 1),
    7: (1, 1, 1, -1, -1, 1, -1),
    11: (1, 1, 1, -1, -1, -1, 1, -1, -1, 1, -1),
    13: (1, 1, 1, 1, 1, -1, -1, 1, 1, -1, 1, -1, 1),
}


def barker_code(length):
    """The binary Barker code of the given length (2, 3, 4, 5, 7, 11 or 13) as
    an array of ±1. Its aperiodic autocorrelation sidelobes are at most 1 in
    magnitude against a peak equal to the length."""
    return np.array(BARKER_CODES[length], dtype=float)


def phase_coded_pulse(code, samples_per_chip):
    """Complex baseband pulse of rectangular chips: each element of `code`
    (±1, or a complex unit phasor) held for `samples_per_chip` samples."""
    return np.repeat(np.asarray(code, dtype=complex), samples_per_chip)


def pulse_train(pulse, n_pulses, pri_samples):
    """`n_pulses` copies of `pulse` at a pulse repetition interval of
    `pri_samples` samples (PRI = pri_samples/fs s), zeros in between."""
    pulse = np.asarray(pulse, dtype=complex)
    out = np.zeros(n_pulses * pri_samples, dtype=complex)
    for m in range(n_pulses):
        out[m * pri_samples:m * pri_samples + len(pulse)] = pulse
    return out


def ambiguity_function(signal, sample_rate, n_doppler=None):
    """Ambiguity function χ(τ, f) = ∫ s(t) s*(t − τ) e^{i2πft} dt of a sampled
    signal, on the grid of every lag τ = m/fs (|m| < N) and n_doppler Doppler
    frequencies f = k·fs/n_doppler (fftshifted, −fs/2 ≤ f < fs/2).

    For each lag the product s[n] s*[n − m] is Fourier transformed over n; the
    sum is scaled by dt = 1/fs, so |χ(0, 0)| = E = Σ|s|² dt (J at 1 Ω).
    n_doppler must be ≥ N (default: the next power of two ≥ 2N), so that the
    Doppler FFT keeps every sample of each lag product; a smaller n_doppler
    raises ValueError. The default grid spacing fs/n_doppler need not divide a pulse
    train's PRF, so to sample the Doppler cuts at multiples of the PRF choose
    n_doppler with fs/n_doppler a divisor of the PRF. Returns (delays in s,
    dopplers in Hz, χ[delay, doppler])."""
    s = np.asarray(signal, dtype=complex)
    n = len(s)
    n_doppler = 1 << (2 * n - 1).bit_length() if n_doppler is None else n_doppler
    if n_doppler < n:
        raise ValueError(f"n_doppler = {n_doppler} is shorter than the signal ({n} samples): the Doppler "
                         f"FFT would truncate each lag product; use n_doppler >= {n}")
    lags = np.arange(-(n - 1), n)
    prod = np.zeros((len(lags), n), dtype=complex)
    for row, m in enumerate(lags):
        if m >= 0:
            prod[row, m:] = s[m:] * np.conj(s[:n - m])
        else:
            prod[row, :n + m] = s[:n + m] * np.conj(s[-m:])
    # e^{+i2πft}: an inverse DFT times its length
    chi = np.fft.fftshift(np.fft.ifft(prod, n_doppler, axis=1) * n_doppler, axes=1) / sample_rate
    dopplers = np.fft.fftshift(np.fft.fftfreq(n_doppler, 1.0 / sample_rate))
    return lags / sample_rate, dopplers, chi


def ambiguity_volume(delays, dopplers, chi):
    """Volume ∫∫ |χ(τ, f)|² dτ df of a gridded ambiguity function (from
    `ambiguity_function`) by the rectangle rule; equals E² when the grid
    covers every lag and a full Doppler period. Units J²."""
    return float(np.sum(np.abs(chi) ** 2) * (delays[1] - delays[0]) * (dopplers[1] - dopplers[0]))


def ambiguity_delay_cut(signal, sample_rate, doppler):
    """The delay cut χ(τ, f_d) at one Doppler frequency (Hz), by correlating
    the Doppler-shifted signal s(t) e^{i2πf_d t} with s (a matched filter
    mismatched in Doppler). Returns (delays in s, χ), scaled by dt like
    `ambiguity_function`."""
    s = np.asarray(signal, dtype=complex)
    t = np.arange(len(s)) / sample_rate
    y = fft_correlate(s * np.exp(2j * np.pi * doppler * t), s) / sample_rate
    return np.arange(-(len(s) - 1), len(s)) / sample_rate, y


# ============================================================================
#  Chapter 8 — Doppler Processing
# ============================================================================

# --- Chapter 8: Doppler processing --------------------------------------------


def doppler_shift(radial_velocity, frequency):
    """Two-way Doppler shift f_d = 2v/λ in Hz for a radial velocity in m/s
    (positive = closing) and a carrier frequency in Hz. Vectorized."""
    return 2.0 * np.asarray(radial_velocity, dtype=float) / wavelength(frequency)


def blind_speed(frequency, prf, n=1):
    """n-th blind speed v_b = n λ·PRF/2 in m/s (carrier and PRF in Hz): the
    radial velocities whose Doppler shift is a multiple of the PRF."""
    return n * wavelength(frequency) * prf / 2.0


def fold_doppler(doppler, prf):
    """Apparent Doppler frequency (Hz) after slow-time sampling at `prf` Hz:
    f_d folded into [−PRF/2, PRF/2). Vectorized."""
    f = np.asarray(doppler, dtype=float)
    return (f + prf / 2.0) % prf - prf / 2.0


def slow_time_samples(range_m, radial_velocity, frequency, prf, n_pulses, amplitude=1.0):
    """Echo phasors of one range gate over `n_pulses` pulses: the two-way
    phase a·exp(−i4πR_m/λ) at the ranges R_m = R₀ − v·m/PRF (v > 0 closing).
    The Doppler shift is not put in by hand; it appears as the pulse-to-pulse
    phase advance."""
    m = np.arange(n_pulses)
    r = range_m - radial_velocity * m / prf
    return amplitude * np.exp(-4j * np.pi * r / wavelength(frequency))


def mti_weights(n_pulses):
    """Binomial MTI canceller weights with alternating signs: [1, −1] for the
    two-pulse canceller, [1, −2, 1] for the three-pulse, … (n_pulses − 1
    cascaded single delay-line cancellers)."""
    k = np.arange(n_pulses)
    return np.array([(-1) ** j * math.comb(n_pulses - 1, j) for j in k], dtype=float)


def mti_response(doppler, prf, n_pulses=2):
    """Amplitude response |H(f)| of the binomial `n_pulses` canceller at
    Doppler frequency f (Hz), computed from the weights as
    |Σ w_j e^{−i2πf j/PRF}|. Equals (2|sin(πf/PRF)|)^(n_pulses − 1)."""
    w = mti_weights(n_pulses)
    f = np.asarray(doppler, dtype=float)[..., None]
    return np.abs(np.sum(w * np.exp(-2j * np.pi * f * np.arange(n_pulses) / prf), axis=-1))


def gaussian_clutter_correlation(lag_time, sigma_f):
    """Correlation coefficient ρ(τ) = exp(−2π²σ_f²τ²) of clutter with a
    Gaussian Doppler spectrum of standard deviation σ_f Hz (lag in s)."""
    return np.exp(-2.0 * np.pi ** 2 * sigma_f ** 2 * np.asarray(lag_time, dtype=float) ** 2)


def mti_improvement_factor(n_pulses, sigma_f, prf):
    """MTI improvement factor (linear) of the binomial canceller against
    Gaussian-spectrum clutter: I = (Σw²)/(wᵀ R w), the signal gain averaged
    over all target Dopplers divided by the clutter power gain, with
    R_jl = ρ((j − l)/PRF).

    With d = n_pulses − 1 and a = 2π²σ_f²/PRF², wᵀRw = Σ_m c_m e^{−a m²},
    c_m = Σ_j w_j w_{j+m}. For narrow clutter (a d² ≤ 4) the direct sum
    cancels catastrophically (for 3 pulses at σ_f = 0.01 Hz and 1 kHz it is
    below the rounding error of its terms), so it is summed instead as the
    series Σ_{k≥d} (−a)^k/k! Σ_m c_m m^{2k}, whose integer moments vanish
    for k < d: 12a² − 20a³ + … for 3 pulses (I = 171.08 dB in that case)."""
    w = mti_weights(n_pulses)
    d = n_pulses - 1
    a = 2.0 * math.pi ** 2 * sigma_f ** 2 / prf ** 2
    if d >= 1 and a * d * d <= 4.0:
        c = {m: (-1) ** m * math.comb(2 * d, d + m) for m in range(-d, d + 1)}
        quad, k = 0.0, d
        while k < d + 200:
            term = (-1) ** k * (sum(cm * m ** (2 * k) for m, cm in c.items()) / math.factorial(k)) * a ** k
            quad += term
            if abs(term) <= 1e-17 * abs(quad):
                break
            k += 1
    else:
        lag = (np.arange(n_pulses)[:, None] - np.arange(n_pulses)[None, :]) / prf
        quad = w @ gaussian_clutter_correlation(lag, sigma_f) @ w
    return float(np.sum(w ** 2) / quad)


def gaussian_clutter(n_pulses, n_realizations, sigma_f, prf, power=1.0, rng=None):
    """Seeded realizations of zero-Doppler clutter with a Gaussian spectrum
    (σ_f Hz) over `n_pulses` pulses: rows of circular complex Gaussian
    vectors with covariance power·ρ((j − l)/PRF), drawn through the
    eigen-decomposition of that covariance. Shape (n_realizations, n_pulses)."""
    rng = np.random.default_rng(0) if rng is None else rng
    lag = (np.arange(n_pulses)[:, None] - np.arange(n_pulses)[None, :]) / prf
    cov = power * gaussian_clutter_correlation(lag, sigma_f)
    vals, vecs = linalg.eigh(cov)
    root = vecs * np.sqrt(np.clip(vals, 0.0, None))
    return complex_noise((n_realizations, n_pulses), 1.0, rng) @ root.T


def range_doppler_map(data, prf, window="hann"):
    """Pulse-Doppler processing: an FFT over slow time of a (n_pulses,
    n_range) data cube, with a periodic Hann taper 0.5 − 0.5 cos(2πm/N)
    ("hann", the default) or none (None or "rect"); other names raise.
    Returns (Doppler frequencies in Hz, fftshifted to −PRF/2 … PRF/2, and the
    complex map of shape (n_pulses, n_range)). Doppler bin width = PRF/N."""
    data = np.asarray(data, dtype=complex)
    n = data.shape[0]
    if window in (None, "rect"):
        w = np.ones(n)
    elif window == "hann":
        w = 0.5 - 0.5 * np.cos(2.0 * np.pi * np.arange(n) / n)
    else:
        raise ValueError(f"unknown window {window!r}")
    rd = np.fft.fftshift(np.fft.fft(data * w[:, None], axis=0), axes=0)
    return np.fft.fftshift(np.fft.fftfreq(n, 1.0 / prf)), rd


def chinese_remainder(residues, moduli):
    """The unique x in [0, Π moduli) with x ≡ r_i (mod m_i), for pairwise
    coprime integer moduli (the Chinese remainder theorem)."""
    x, m = 0, 1
    for r, mi in zip(residues, moduli):
        # solve x + m·t ≡ r (mod mi)
        t = ((r - x) * pow(m, -1, mi)) % mi
        x, m = x + m * t, m * mi
    return x % m


def resolve_doppler_ambiguity(apparent, prfs, max_doppler):
    """Unfold Doppler measured at several PRFs: the f in [0, max_doppler)
    whose folds f mod PRF_i best match the apparent frequencies (each given
    in [0, PRF_i)), by searching the unfoldings of the first PRF and
    minimizing the summed squared circular mismatch at the others (Hz)."""
    best, best_cost = None, np.inf
    for n in range(int(np.ceil(max_doppler / prfs[0]))):
        f = apparent[0] + n * prfs[0]
        cost = 0.0
        for a, p in zip(apparent[1:], prfs[1:]):
            d = (f - a) % p
            cost += min(d, p - d) ** 2
        if cost < best_cost:
            best, best_cost = f, cost
    return float(best)


# ============================================================================
#  Chapter 9 — CFAR Detection and Clutter
# ============================================================================

def ca_cfar_alpha(n_ref, pfa):
    """Cell-averaging CFAR threshold multiplier α (dimensionless, linear power
    ratio) for square-law detection in exponential noise: the test is
    x > α·(mean of the n_ref reference cells), and
    P_fa = (1 + α/N)^(−N), so α = N(P_fa^(−1/N) − 1). Vectorized."""
    n = np.asarray(n_ref, dtype=float)
    return n * (np.asarray(pfa, dtype=float) ** (-1.0 / n) - 1.0)


def ca_cfar_pfa(alpha, n_ref):
    """False-alarm probability (1 + α/N)^(−N) of a CA-CFAR with multiplier α
    (linear) and n_ref reference cells, square-law detector, exponential noise."""
    n = np.asarray(n_ref, dtype=float)
    return (1.0 + np.asarray(alpha, dtype=float) / n) ** (-n)


def ca_cfar_pd_swerling1(snr, alpha, n_ref, interferer_snr=None):
    """P_d of a CA-CFAR (multiplier α, n_ref cells) for a Swerling 1 target of
    mean SNR snr (linear power ratio). If interferer_snr (linear) is given, one
    reference cell holds a second Swerling 1 target of that mean SNR:
    P_d = (1 + α/(N(1+S)))^(−(N−1)) · (1 + α(1+I)/(N(1+S)))^(−1)."""
    n, a = float(n_ref), np.asarray(alpha, dtype=float)
    s1 = 1.0 + np.asarray(snr, dtype=float)
    if interferer_snr is None:
        return (1.0 + a / (n * s1)) ** (-n)
    i1 = 1.0 + np.asarray(interferer_snr, dtype=float)
    return (1.0 + a / (n * s1)) ** (-(n - 1.0)) / (1.0 + a * i1 / (n * s1))


def cfar_swerling1_required_snr(pfa, pd, n_ref=None):
    """Mean SNR (linear) a Swerling 1 target needs for (pd, pfa) with one
    square-law sample: 1 + S = ln P_fa/ln P_d with the noise power known
    (n_ref=None), or 1 + S = (P_fa^(−1/N) − 1)/(P_d^(−1/N) − 1) behind a
    CA-CFAR with N = n_ref reference cells. Vectorized in n_ref."""
    if n_ref is None:
        return np.log(pfa) / np.log(pd) - 1.0
    n = np.asarray(n_ref, dtype=float)
    return (pfa ** (-1.0 / n) - 1.0) / (pd ** (-1.0 / n) - 1.0) - 1.0


def ca_cfar_loss_db(n_ref, pfa, pd):
    """CFAR loss in dB (10 log₁₀): the extra mean SNR a Swerling 1 target needs
    behind an n_ref-cell CA-CFAR compared with a known noise level."""
    return db10(cfar_swerling1_required_snr(pfa, pd, n_ref) / cfar_swerling1_required_snr(pfa, pd))


def os_cfar_pfa(alpha, n_ref, k):
    """False-alarm probability of an order-statistic CFAR that sets the
    threshold α·x_(k), x_(k) the k-th smallest of n_ref exponential reference
    cells (Rohling 1983): P_fa = Π_{i=0}^{k−1} (N − i)/(N − i + α)."""
    i = np.arange(k, dtype=float)
    a = np.asarray(alpha, dtype=float)[..., None]
    return np.prod((n_ref - i) / (n_ref - i + a), axis=-1)


def os_cfar_alpha(n_ref, k, pfa):
    """OS-CFAR multiplier α (linear) for false-alarm probability pfa, by
    root-finding on os_cfar_pfa."""
    return optimize.brentq(lambda a: np.log(os_cfar_pfa(a, n_ref, k)) - np.log(pfa), 1e-9, 1e9)


def os_cfar_pd_swerling1(snr, alpha, n_ref, k):
    """P_d of an OS-CFAR for a Swerling 1 target of mean SNR snr (linear):
    the target cell is exponential with mean 1 + S, so P_d = os_cfar_pfa(α/(1 + S))."""
    return os_cfar_pfa(np.asarray(alpha, dtype=float) / (1.0 + np.asarray(snr, dtype=float)), n_ref, k)


def cfar_threshold(power, n_ref, n_guard, alpha, k=None):
    """Sliding-window CFAR threshold for a line of square-law samples `power`
    (any power unit; the threshold has the same unit). Each cell under test has
    n_guard guard cells and n_ref/2 reference cells on each side. k=None gives
    CA-CFAR (α × mean of the reference cells, by convolution); an integer k
    gives OS-CFAR (α × k-th smallest reference cell, memory ∝ len × n_ref).
    Cells without a full window get NaN."""
    p = np.asarray(power, dtype=float)
    half = n_ref // 2
    edge = half + n_guard
    if k is None:
        kernel = np.r_[np.ones(half), np.zeros(2 * n_guard + 1), np.ones(half)] / (2 * half)
        est = np.convolve(p, kernel, mode="valid")
    else:
        win = sliding_window_view(p, 2 * edge + 1)
        ref = np.concatenate([win[:, :half], win[:, -half:]], axis=1)
        est = np.partition(ref, k - 1, axis=1)[:, k - 1]
    out = np.full(p.shape, np.nan)
    out[edge: len(p) - edge] = alpha * est
    return out


def area_clutter_rcs(sigma0, range_m, az_beamwidth, pulse_width, grazing=0.0):
    """Clutter RCS (m²) of one resolution cell of surface clutter at low
    grazing angle: σ_c = σ⁰ · R θ_az (cτ/2) sec ψ, with σ⁰ linear (m²/m²),
    range in m, beamwidth and grazing angle in rad, pulse width in s."""
    return sigma0 * range_m * az_beamwidth * (C_LIGHT * pulse_width / 2.0) / np.cos(grazing)


def weibull_clutter(shape, size, rng=None, mean_power=1.0):
    """Complex clutter samples whose amplitude is Weibull with shape c
    (c = 2 is Rayleigh) and uniform phase, scaled to E|x|² = mean_power."""
    rng = np.random.default_rng(0) if rng is None else rng
    amp = rng.weibull(shape, size) * np.sqrt(mean_power / special.gamma(1.0 + 2.0 / shape))
    return amp * np.exp(2j * np.pi * rng.random(size))


def k_clutter(nu, size, rng=None, mean_power=1.0):
    """Complex K-distributed clutter of shape ν: Gaussian speckle whose local
    power (the texture) is gamma distributed with shape ν and mean mean_power."""
    rng = np.random.default_rng(0) if rng is None else rng
    texture = rng.gamma(nu, mean_power / nu, size)
    return np.sqrt(texture) * complex_noise(size, 1.0, rng)


def weibull_threshold_ratio(pfa, shape):
    """Threshold / mean power (linear) giving false-alarm probability pfa on
    the square-law output for Weibull amplitude of shape c:
    (ln 1/P_fa)^(2/c) / Γ(1 + 2/c)."""
    return np.log(1.0 / pfa) ** (2.0 / shape) / special.gamma(1.0 + 2.0 / shape)


def weibull_exceedance(t_over_mean, shape):
    """P(|x|² > t) for Weibull clutter of amplitude shape c, t in units of the
    mean power: exp(−(t Γ(1 + 2/c))^(c/2)), the inverse of
    weibull_threshold_ratio (c = 2: the Rayleigh e^(−t)). Vectorized."""
    t = np.asarray(t_over_mean, dtype=float)
    return np.exp(-(t * special.gamma(1.0 + 2.0 / shape)) ** (shape / 2.0))


def k_clutter_exceedance(t_over_mean, nu):
    """P(|x|² > t) for K-distributed clutter of shape ν, t in units of the mean
    power: (2/Γ(ν)) (ν t)^(ν/2) K_ν(2√(ν t)). Vectorized."""
    z = nu * np.asarray(t_over_mean, dtype=float)
    return 2.0 / special.gamma(nu) * z ** (nu / 2.0) * special.kv(nu, 2.0 * np.sqrt(z))


def k_clutter_threshold_ratio(pfa, nu):
    """Threshold / mean power (linear) giving false-alarm probability pfa in
    K-distributed clutter of shape ν (root of k_clutter_exceedance, in logs)."""
    def log_exceed(t):
        z = 2.0 * np.sqrt(nu * t)
        return (np.log(2.0) - special.gammaln(nu) + 0.5 * nu * np.log(nu * t)
                + np.log(special.kve(nu, z)) - z)
    return optimize.brentq(lambda t: log_exceed(t) - np.log(pfa), 1e-6, 1e6)


# ============================================================================
#  Chapter 10 — Phased Arrays and Beamforming
# ============================================================================

def ula_steering_vector(n, d_over_lambda, theta):
    """Steering vector(s) a(θ) of an n-element uniform linear array with
    spacing d (in wavelengths), phase-centred on the array middle:
    a_m = exp(i 2π (d/λ) (m − (n−1)/2) sin θ), θ in rad from broadside.
    Shape θ.shape + (n,)."""
    m = np.arange(n) - (n - 1) / 2.0
    return np.exp(2j * np.pi * d_over_lambda * m * np.sin(np.asarray(theta, dtype=float))[..., None])


def uniform_array_factor(psi, n):
    """Closed-form array factor sin(Nψ/2)/(N sin(ψ/2)) of n uniform elements
    (ψ = kd(sin θ − sin θ₀) in rad; 1 at ψ = 0). Vectorized."""
    psi = np.asarray(psi, dtype=float)
    num, den = np.sin(n * psi / 2.0), n * np.sin(psi / 2.0)
    small = np.abs(den) < 1e-12
    return np.where(small, np.cos(n * psi / 2.0) / np.cos(psi / 2.0), num / np.where(small, 1.0, den))


def array_factor(theta, weights, d_over_lambda, theta0=0.0):
    """Complex array factor Σ w_m a_m(θ₀)* a_m(θ) / Σ w_m of a linear array
    with real amplitude weights, steered to θ₀ (rad) by phase shifts; 1 at θ₀.
    θ in rad, spacing in wavelengths. Vectorized over θ."""
    w = np.asarray(weights, dtype=float)
    n = len(w)
    steer = w * np.conj(ula_steering_vector(n, d_over_lambda, theta0))
    return ula_steering_vector(n, d_over_lambda, theta) @ steer / w.sum()


def array_beamwidth(weights, d_over_lambda, theta0=0.0):
    """Exact half-power (−3 dB) beamwidth in rad of a steered linear array,
    from the roots of |AF|² = 1/2 on each side of θ₀ (no element pattern).
    Each side steps outward from θ₀ in sin θ, in steps of 0.05λ/(Nd) (a
    twentieth of the uniform array's null-to-peak width), to the first point
    below half power, then root-finds in that step; so any taper works.
    Raises ValueError if the beam does not fall to half power before endfire."""
    w = np.asarray(weights, dtype=float)
    n = len(w)
    f = lambda t: abs(array_factor(t, w, d_over_lambda, theta0)) ** 2 - 0.5
    step = 0.05 / (n * d_over_lambda)

    def edge(sign):
        a = np.sin(theta0)
        while True:
            b = float(np.clip(a + sign * step, -1.0, 1.0))
            if f(np.arcsin(b)) < 0.0:
                lo, hi = sorted((np.arcsin(a), np.arcsin(b)))
                return optimize.brentq(f, lo, hi)
            if abs(b) >= 1.0:
                raise ValueError("the beam does not fall to half power before endfire")
            a = b

    return edge(+1) - edge(-1)


def array_peak_sidelobe_db(weights, oversample=64):
    """Peak sidelobe level in dB (20 log₁₀ amplitude) of a linear array's
    pattern relative to its main beam, over all ψ, from an oversampled FFT."""
    w = np.asarray(weights, dtype=float)
    nfft = oversample * len(w)
    pat = np.abs(np.fft.fft(w, nfft))
    pat /= pat[0]
    half = pat[: nfft // 2]
    first_null = np.argmax(np.diff(half) > 0)          # the pattern starts rising again
    return float(db20(half[first_null:].max()))


def taylor_weights(n, sll_db=30.0, nbar=5):
    """Taylor amplitude taper for n elements with design sidelobe level
    −sll_db dB and nbar nearly equal sidelobes (SciPy's taylor window with
    norm=False: unit mean, peak ≈ 1.55 for 16 elements at −30 dB)."""
    return windows.taylor(n, nbar=nbar, sll=sll_db, norm=False)


def array_taper_efficiency(weights):
    """SNR efficiency of an amplitude taper (linear, ≤ 1):
    |Σ w|² / (N Σ |w|²), the taper loss in dB being −10 log₁₀ of it."""
    w = np.asarray(weights)
    return float(np.abs(w.sum()) ** 2 / (len(w) * np.sum(np.abs(w) ** 2)))


def grating_lobe_directions(d_over_lambda, theta0):
    """Directions (rad) of the grating lobes of a linear array with spacing d
    (wavelengths) steered to θ₀: sin θ = sin θ₀ + m λ/d, m ≠ 0, |sin θ| ≤ 1
    (every such m has |m| ≤ 2d/λ)."""
    m_max = int(np.ceil(2.0 * d_over_lambda)) + 1
    m = np.arange(-m_max, m_max + 1)
    s = np.sin(theta0) + m / d_over_lambda
    return np.arcsin(s[(np.abs(s) <= 1.0) & (m != 0)])


def max_scan_without_grating_lobes(d_over_lambda):
    """Largest scan angle θ₀ (rad) with no grating lobe in visible space,
    from d ≤ λ/(1 + |sin θ₀|): θ₀ = arcsin(λ/d − 1) (π/2 if d ≤ λ/2; 0 at
    d = λ, where the grating lobes sit at ±90°; NaN for d > λ, where even
    broadside has grating lobes)."""
    if d_over_lambda > 1.0:
        return float("nan")
    return float(np.arcsin(min(1.0 / d_over_lambda - 1.0, 1.0)))


def scan_loss_db(theta0, exponent=1.0):
    """One-way gain change in dB (10 log₁₀) of an array scanned to θ₀ (rad) when
    the element power pattern is cos^exponent θ (1 = projected aperture)."""
    return exponent * db10(np.cos(theta0))


def monopulse_ratio(theta, n, d_over_lambda, theta0=0.0):
    """Monopulse ratio Δ/Σ of a uniform n-element array (n even) split into two
    halves: Σ = right + left, Δ = right − left, both steered to θ₀ (rad).
    Equals i tan(Nψ/4) with ψ = 2π(d/λ)(sin θ − sin θ₀)."""
    v = ula_steering_vector(n, d_over_lambda, theta) * np.conj(ula_steering_vector(n, d_over_lambda, theta0))
    left, right = v[..., : n // 2].sum(axis=-1), v[..., n // 2:].sum(axis=-1)
    return (right - left) / (right + left)


def monopulse_angle(ratio, n, d_over_lambda, theta0=0.0):
    """Invert a monopulse ratio (from monopulse_ratio, or measured) to the
    target angle in rad: ψ = (4/N) arctan(Im Δ/Σ), sin θ = sin θ₀ + ψ/(2π d/λ)."""
    psi = 4.0 / n * np.arctan(np.imag(ratio))
    return np.arcsin(np.sin(theta0) + psi / (2 * np.pi * d_over_lambda))


def interference_covariance(n, d_over_lambda, jammer_angles, jnr_db, noise_power=1.0):
    """Covariance R = σ² I + Σ_j J_j a(θ_j) a(θ_j)ᴴ (W) of n elements receiving
    white noise of power σ² and point jammers at θ_j (rad) with per-element
    jammer-to-noise ratios jnr_db (dB, 10 log₁₀)."""
    r = noise_power * np.eye(n, dtype=complex)
    for th, jnr in zip(np.atleast_1d(jammer_angles), np.atleast_1d(jnr_db)):
        a = ula_steering_vector(n, d_over_lambda, th)
        r += noise_power * from_db10(jnr) * np.outer(a, a.conj())
    return r


def mvdr_weights(cov, steering):
    """MVDR (Capon) weights w = R⁻¹a / (aᴴR⁻¹a): unit gain toward a, minimum
    output power. Works for an estimated covariance too (SMI)."""
    ra = linalg.solve(cov, steering, assume_a="pos")
    return ra / np.vdot(steering, ra)


def output_sinr(weights, steering, cov, signal_power=1.0):
    """Output SINR (linear) |wᴴa|² P_s / (wᴴ R w) of a beamformer."""
    w = np.asarray(weights)
    return float(signal_power * abs(np.vdot(w, steering)) ** 2 / np.real(np.vdot(w, cov @ w)))


def smi_mean_sinr_loss(n, k):
    """Mean of the SINR ratio ρ (linear) of sample-matrix-inversion MVDR with
    k signal-free snapshots and n elements (Reed, Mallett and Brennan 1974):
    ρ ~ Beta(k + 2 − n, n − 1), E ρ = (k + 2 − n)/(k + 1)."""
    return (k + 2.0 - n) / (k + 1.0)


# ============================================================================
#  Chapter 11 — Tracking
# ============================================================================

def cv_model(period, accel_std, meas_std):
    """Constant-velocity model of one coordinate with discrete white noise
    acceleration (piecewise-constant acceleration of std accel_std, m/s², over
    each period, s) and position measurements of std meas_std (m).
    Returns (F, H, Q, R) for the state [position (m), velocity (m/s)]."""
    t = float(period)
    f = np.array([[1.0, t], [0.0, 1.0]])
    g = np.array([[t * t / 2.0], [t]])
    return f, np.array([[1.0, 0.0]]), accel_std ** 2 * (g @ g.T), np.array([[meas_std ** 2]])


def kalman_predict(x, p, f, q):
    """Kalman prediction: x ← F x, P ← F P Fᵀ + Q. x may hold many runs as
    rows (shape (..., n)); P is shared."""
    return np.asarray(x) @ f.T, f @ p @ f.T + q


def kalman_update(x, p, z, h, r):
    """Kalman update with measurement z (shape (..., m)). Returns
    (x, P, innovation ν = z − Hx, innovation covariance S = HPHᵀ + R, gain K)."""
    nu = np.asarray(z) - np.asarray(x) @ h.T
    s = h @ p @ h.T + r
    k = linalg.solve(s, h @ p, assume_a="pos").T
    return x + nu @ k.T, (np.eye(len(p)) - k @ h) @ p, nu, s, k


def steady_state_kalman(f, h, q, r):
    """Steady-state Kalman filter from the discrete algebraic Riccati equation.
    Returns (K, P_pred, P_upd): gain and predicted / updated covariances."""
    p_pred = linalg.solve_discrete_are(f.T, h.T, q, r)
    s = h @ p_pred @ h.T + r
    k = linalg.solve(s, h @ p_pred, assume_a="pos").T
    return k, p_pred, (np.eye(len(f)) - k @ h) @ p_pred


def tracking_index(period, accel_std, meas_std):
    """Kalata's tracking index Λ = σ_w T²/σ_v (dimensionless)."""
    return accel_std * period ** 2 / meas_std


def kalata_gains(lam):
    """Steady-state α–β gains of the Kalman filter for the discrete white noise
    acceleration model, as a function of the tracking index Λ (Kalata 1984):
    α = (−Λ² − 8Λ + (Λ + 4)√(Λ² + 8Λ))/8, β = (Λ² + 4Λ − Λ√(Λ² + 8Λ))/4.
    They satisfy β = 2(2 − α) − 4√(1 − α) and Λ² = β²/(1 − α). Vectorized."""
    lam = np.asarray(lam, dtype=float)
    root = np.sqrt(lam ** 2 + 8 * lam)
    return (-lam ** 2 - 8 * lam + (lam + 4) * root) / 8, (lam ** 2 + 4 * lam - lam * root) / 4


def benedict_bordner_beta(alpha):
    """Benedict–Bordner (1962) choice β = α²/(2 − α) for an α–β filter."""
    alpha = np.asarray(alpha, dtype=float)
    return alpha ** 2 / (2.0 - alpha)


def alpha_beta_filter(z, period, alpha, beta, x0=0.0, v0=0.0):
    """Run an α–β filter over measurements z (m) taken every period (s).
    z has shape (steps,) or (steps, runs). Returns the filtered positions and
    velocities (same shape as z): predict x + Tv, then correct by α r and
    (β/T) r with the residual r = z − x_pred."""
    z = np.asarray(z, dtype=float)
    x = np.full(z.shape[1:], x0, dtype=float)
    v = np.full(z.shape[1:], v0, dtype=float)
    xs, vs = np.empty_like(z), np.empty_like(z)
    for i, zi in enumerate(z):
        xp = x + period * v
        res = zi - xp
        x, v = xp + alpha * res, v + beta / period * res
        xs[i], vs[i] = x, v
    return xs, vs


def alpha_beta_lag(accel, period, alpha, beta):
    """Steady-state lag (m) of an α–β filter's filtered position behind a
    target of constant acceleration accel (m/s²): a T² (1 − α)/β."""
    return accel * period ** 2 * (1.0 - alpha) / beta


def chi2_gate(prob, dof):
    """Gate threshold on the squared Mahalanobis distance νᵀS⁻¹ν that a true
    measurement passes with probability prob (dof = measurement dimension)."""
    return float(stats.chi2.ppf(prob, dof))


def mahalanobis2(nu, s):
    """Squared Mahalanobis distance νᵀ S⁻¹ ν of innovations ν (shape (..., m))."""
    nu = np.asarray(nu, dtype=float)
    return np.einsum("...i,...i->...", nu, linalg.solve(s, nu.T, assume_a="pos").T)


def nearest_neighbour(z_pred, s, measurements, gate):
    """Index of the measurement (rows of `measurements`) with the smallest
    squared Mahalanobis distance to the predicted measurement z_pred, or −1 if
    none falls inside the gate."""
    d2 = mahalanobis2(np.asarray(measurements, dtype=float) - z_pred, s)
    i = int(np.argmin(d2))
    return i if d2[i] <= gate else -1


def m_of_n_probability(p, m, n):
    """Probability that at least m of n independent scans give a detection of
    probability p each: the M-of-N track-confirmation probability."""
    return float(stats.binom.sf(m - 1, n, p))


# ============================================================================
#  Chapter 12 — FMCW Radar and Synthetic Aperture Radar
# ============================================================================

def fmcw_beat_frequency(range_m, bandwidth, chirp_time):
    """Beat frequency (Hz) of a stationary target at range_m (m) for an FMCW
    chirp sweeping bandwidth (Hz) in chirp_time (s): f_b = 2RB/(cT)."""
    return 2.0 * np.asarray(range_m, dtype=float) * bandwidth / (C_LIGHT * chirp_time)


def fmcw_range_resolution(bandwidth):
    """Range resolution (m) c/(2B) of a radar of swept bandwidth B (Hz): the
    pulse_range_resolution of a compressed pulse of width 1/B."""
    return pulse_range_resolution(1.0 / np.asarray(bandwidth, dtype=float))


def fmcw_max_velocity(carrier, bandwidth, chirp_period):
    """Maximum unambiguous range rate (m/s), ±λ_c/(4 T_r), of a chirp sequence
    sweeping bandwidth (Hz) up from carrier (Hz), one chirp every T_r (s).
    λ_c = c/(f_c + B/2) is the sweep-centre wavelength: after the range FFT
    the chirp-to-chirp phase of a target follows the centre of the sweep, not
    its start (±15.812 m/s for 77–81 GHz and T_r = 60 μs)."""
    return wavelength(carrier + bandwidth / 2.0) / (4.0 * chirp_period)


def fmcw_velocity_resolution(carrier, bandwidth, chirp_period, n_chirps):
    """Range-rate resolution (m/s) λ_c/(2 N T_r) of N chirps every T_r (s),
    with the sweep-centre wavelength λ_c = c/(f_c + B/2) of a chirp sweeping
    bandwidth (Hz) up from carrier (Hz); the spacing of the rows of
    fmcw_range_doppler_map."""
    return wavelength(carrier + bandwidth / 2.0) / (2.0 * n_chirps * chirp_period)


def fmcw_chirp_sequence(ranges, rates, carrier, bandwidth, chirp_time, n_samples, n_chirps,
                        chirp_period, amplitudes=None):
    """Complex dechirped (beat) signal of an FMCW chirp sequence, shape
    (n_chirps, n_samples): n_samples complex samples over each chirp of
    chirp_time (s) sweeping bandwidth (Hz) above carrier (Hz), one chirp every
    chirp_period (s). Point targets at ranges (m) with range rates (m/s,
    positive receding); the exact delay τ = 2(R + v t)/c is used, so range
    migration and range–Doppler coupling are included. Phase of tx·rx*:
    2π(f_c τ + k τ t − k τ²/2), k = B/T."""
    slope = bandwidth / chirp_time
    t_fast = np.arange(n_samples) * chirp_time / n_samples
    t_abs = np.arange(n_chirps)[:, None] * chirp_period + t_fast[None, :]
    amps = np.ones(len(ranges)) if amplitudes is None else amplitudes
    out = np.zeros((n_chirps, n_samples), dtype=complex)
    for r0, v, a in zip(ranges, rates, amps):
        tau = 2.0 * (r0 + v * t_abs) / C_LIGHT
        out += a * np.exp(2j * np.pi * (carrier * tau + slope * tau * t_fast - 0.5 * slope * tau ** 2))
    return out


def fmcw_range_doppler_map(beat):
    """Range–Doppler map of a chirp sequence (rows = chirps, columns = fast-time
    samples): FFT over fast time (range bins), then over slow time with the
    zero range rate moved to the centre row. Returns the complex map; row i
    is the range rate (i − N/2)·Δv, with Δv from fmcw_velocity_resolution
    (sweep-centre wavelength) and N the number of chirps."""
    return np.fft.fftshift(np.fft.fft(np.fft.fft(beat, axis=1), axis=0), axes=0)


def sar_aperture_length(wavelength_m, range_m, antenna_length):
    """Synthetic aperture length (m) λR/D: the along-track distance over which a
    point at range R stays in a real beam of width λ/D (small angle; the flat
    beam of sar_raw_data, |sin φ| ≤ λ/(2D), illuminates exactly 2R tan φ)."""
    return wavelength_m * range_m / antenna_length


def sar_doppler_bandwidth(speed, antenna_length):
    """Doppler bandwidth (Hz) 2v/D of a point target crossing the beam of an
    antenna of along-track length D (m) at platform speed v (m/s)."""
    return 2.0 * speed / antenna_length


def sar_azimuth_resolution(antenna_length):
    """Azimuth resolution (m) of strip-map SAR, v/B_d = D/2, independent of
    range and wavelength (the −3 dB width is 0.886 of it)."""
    return antenna_length / 2.0


def sar_range_migration(wavelength_m, range_m, antenna_length):
    """Range migration (m) across the synthetic aperture:
    √(R² + (L/2)²) − R ≈ L²/(8R), with the small-angle L = λR/D of
    sar_aperture_length."""
    half = sar_aperture_length(wavelength_m, range_m, antenna_length) / 2.0
    return np.sqrt(range_m ** 2 + half ** 2) - range_m


def sar_lfm_replica(pulse_bw, pulse_width, fs):
    """Baseband LFM pulse (replica) sweeping −B/2 … +B/2 Hz over pulse_width (s),
    sampled at fs (Hz): exp(iπ(B/τ)t²) at t = n/fs − τ/2. This is lfm_chirp on
    a grid shifted by half a sample, the one sar_raw_data samples its echoes on."""
    t = np.arange(int(round(pulse_width * fs))) / fs - pulse_width / 2.0
    return np.exp(1j * np.pi * pulse_bw / pulse_width * t ** 2)


def sar_range_compress(raw, pulse_bw, pulse_width, fs):
    """Range compression of SAR raw data (rows = pulses, or one line): the
    matched filter for sar_lfm_replica along the last axis, by FFT circular
    correlation over the line length, so column n is the echo that started
    at fast-time sample n (equal to fft_correlate away from the wrap-around)."""
    raw = np.asarray(raw, dtype=complex)
    rep = sar_lfm_replica(pulse_bw, pulse_width, fs)
    n_r = raw.shape[-1]
    return np.fft.ifft(np.fft.fft(raw, axis=-1) * np.conj(np.fft.fft(rep, n_r)), axis=-1)


def sar_raw_data(targets, carrier, speed, prf, n_pulses, antenna_length, pulse_bw, pulse_width,
                 fs, r_near, n_range):
    """Simulated strip-map SAR echoes, complex baseband, shape (n_pulses, n_range).
    targets: rows (x along track (m), closest-approach slant range R₀ (m),
    amplitude). Pulse m is at slow time η = (m − n_pulses/2)/prf, platform at
    x = vη; fast-time sample n is at delay 2 r_near/c + n/fs. Each echo is the
    LFM pulse delayed by 2R(η)/c with phase −4πR(η)/λ, R(η) = √(R₀² + (vη − x)²),
    and is received while |sin(squint)| ≤ λ/(2D) (a beam of width λ/D with flat
    gain, so the Doppler bandwidth is exactly 2v/D)."""
    lam = float(wavelength(carrier))
    eta = (np.arange(n_pulses) - n_pulses / 2) / prf
    t = 2.0 * r_near / C_LIGHT + np.arange(n_range) / fs
    k = pulse_bw / pulse_width
    raw = np.zeros((n_pulses, n_range), dtype=complex)
    for x, r0, amp in np.atleast_2d(targets):
        rr = np.sqrt(r0 ** 2 + (speed * eta - x) ** 2)
        lit = np.abs((x - speed * eta) / rr) <= lam / (2.0 * antenna_length)
        dt = t[None, :] - 2.0 * rr[:, None] / C_LIGHT - pulse_width / 2.0
        inside = (np.abs(dt) <= pulse_width / 2.0) & lit[:, None]
        raw += np.where(inside, amp * np.exp(1j * np.pi * k * dt ** 2
                                             - 4j * np.pi * rr[:, None] / lam), 0.0)
    return raw


def sar_range_doppler_image(raw, carrier, speed, prf, pulse_bw, pulse_width, fs, r_near, rcmc=True,
                            r_ref=None):
    """Range–Doppler algorithm: range compression (sar_range_compress),
    azimuth FFT, range-cell-migration correction
    by a range-frequency phase ramp (bulk: the shift r_ref(1/D − 1) of the
    reference range r_ref, default the swath centre), azimuth matched filter
    exp(+i4πR₀(D(f_η) − 1)/λ) with R₀ the range of each bin and
    D = √(1 − (λ f_η/(2v))²) (the constant phase −4πR₀/λ of each target is
    kept), inverse azimuth FFT. Returns the complex image, rows = azimuth
    (same η grid as the raw data), columns = slant range r_near + n c/(2 fs)."""
    lam = float(wavelength(carrier))
    n_az, n_r = raw.shape
    rd = np.fft.fft(sar_range_compress(raw, pulse_bw, pulse_width, fs), axis=0)
    f_eta = np.fft.fftfreq(n_az, 1.0 / prf)
    dfac = np.sqrt(1.0 - (lam * f_eta / (2.0 * speed)) ** 2)
    r_bins = r_near + np.arange(n_r) * C_LIGHT / (2.0 * fs)
    if rcmc:
        r_ref = r_bins[n_r // 2] if r_ref is None else r_ref
        shift = r_ref * (1.0 / dfac - 1.0)                  # extra range at each Doppler
        f_r = np.fft.fftfreq(n_r, 1.0 / fs)
        rd = np.fft.ifft(np.fft.fft(rd, axis=1)
                         * np.exp(4j * np.pi * f_r[None, :] * shift[:, None] / C_LIGHT), axis=1)
    rd *= np.exp(4j * np.pi * r_bins[None, :] * (dfac[:, None] - 1.0) / lam)
    return np.fft.ifft(rd, axis=0)


def impulse_response_width(cut, upsample=16):
    """−3 dB width, in samples of the input, of the main lobe of a band-limited
    1-D response (complex or real), measured after FFT interpolation by the
    factor upsample."""
    cut = np.asarray(cut, dtype=complex)
    n = len(cut)
    spec = np.fft.fft(cut)
    pad = np.zeros(n * upsample, dtype=complex)
    pad[: n // 2] = spec[: n // 2]
    pad[-(n - n // 2):] = spec[n // 2:]
    p = np.abs(np.fft.ifft(pad)) ** 2
    i = int(np.argmax(p))
    half = p[i] / 2.0
    lo = i
    while p[lo - 1] > half:
        lo -= 1
    hi = i
    while p[(hi + 1) % len(p)] > half:
        hi += 1
    left = lo - (p[lo] - half) / (p[lo] - p[lo - 1])
    right = hi + (p[hi] - half) / (p[hi] - p[(hi + 1) % len(p)])
    return (right - left) / upsample
