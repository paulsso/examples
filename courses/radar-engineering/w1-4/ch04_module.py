# --- Chapter 4: noise and detection --------------------------------------------
from scipy import optimize as _optimize
from scipy import special as _special
from scipy import stats as _stats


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
    return r / sigma**2 * np.exp(-((r - amplitude) ** 2) / (2.0 * sigma**2)) * _special.i0e(z)


def envelope_threshold(pfa, sigma=1.0):
    """Envelope threshold T = σ √(−2 ln P_fa) that Rayleigh noise (σ² per
    quadrature) exceeds with probability P_fa. Vectorized."""
    return sigma * np.sqrt(-2.0 * np.log(np.asarray(pfa, dtype=float)))


def marcum_q(a, b):
    """Marcum Q function Q₁(a, b) = ∫_b^∞ x e^{−(x² + a²)/2} I₀(ax) dx, the
    probability that a Rician envelope with A/σ = a exceeds b·σ
    (noncentral chi-square, 2 dof). Vectorized."""
    a, b = np.broadcast_arrays(np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    return np.where(a == 0, np.exp(-b**2 / 2.0), _stats.ncx2.sf(b**2, 2, np.where(a == 0, 1.0, a**2)))


def detection_probability(snr, pfa, n_pulses=1):
    """P_d of a steady (Swerling 0) target with n pulses noncoherently integrated
    by a square-law detector, threshold set for P_fa; snr is the linear
    per-pulse SNR A²/(2σ²). For n = 1 this is Q₁(√(2 SNR), √(−2 ln P_fa)).
    The threshold of the sum of n unit-mean exponentials is the inverse
    regularized gamma function; with signal, 2·sum is noncentral χ²(2n, 2n·SNR).
    Vectorized in snr."""
    eta = _special.gammainccinv(n_pulses, pfa)
    s = np.asarray(snr, dtype=float)
    return _stats.ncx2.sf(2.0 * eta, 2 * n_pulses, 2.0 * n_pulses * s)


def required_snr_db(pd, pfa, n_pulses=1):
    """Per-pulse SNR in dB for P_d at P_fa with n pulses noncoherently
    integrated (steady target, square law; root of detection_probability)."""
    return float(_optimize.brentq(lambda s_db: float(detection_probability(from_db10(s_db), pfa, n_pulses)) - pd,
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
    eta = _special.gammainccinv(n_pulses, pfa)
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
