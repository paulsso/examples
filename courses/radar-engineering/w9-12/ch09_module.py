from scipy import optimize, special
from numpy.lib.stride_tricks import sliding_window_view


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
    """False-alarm probability of an ordered-statistic CFAR that sets the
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
