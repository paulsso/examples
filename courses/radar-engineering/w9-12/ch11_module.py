from scipy import stats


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
