# --- Chapter 6: the renormalization group -------------------------------------
# Natural units ħ = c = 1. RG "time" t = ln(μ/μ₀) is dimensionless; couplings
# are dimensionless (λ of λφ⁴/4!, or dimensionless r = m²/μ², u = λμ^{-ε} in
# d = 4 − ε dimensions).

from scipy import integrate as _ch06_integrate


def phi4_beta_two_loop(lam):
    """Two-loop β function of the single-component λφ⁴/4! coupling (MS-bar):
    μ dλ/dμ = 3λ²/(16π²) − (17/3) λ³/(16π²)². Dimensionless."""
    lam = np.asarray(lam, dtype=float)
    g = lam / (16 * np.pi**2)
    return 16 * np.pi**2 * (3 * g**2 - 17.0 / 3.0 * g**3)


def phi4_running_coupling(t, lam0):
    """Closed-form one-loop running λ(t) = λ₀/(1 − 3λ₀t/(16π²)), t = ln(μ/μ₀).
    Dimensionless; diverges at the Landau pole. Vectorized over t."""
    t = np.asarray(t, dtype=float)
    return lam0 / (1 - 3 * lam0 * t / (16 * np.pi**2))


def phi4_landau_pole(lam0):
    """RG time of the one-loop Landau pole, ln(μ_L/μ₀) = 16π²/(3λ₀). Dimensionless."""
    return 16 * np.pi**2 / (3 * lam0)


def phi4_flow_numeric(t_values, lam0, beta=None, rtol=1e-11, atol=1e-13):
    """Integrate dλ/dt = β(λ) from λ(0) = λ₀ to the RG times t_values (increasing,
    t = ln(μ/μ₀)) with an adaptive Runge–Kutta method (DOP853). `beta` defaults to
    the one-loop phi4_beta_one_loop. Returns λ at t_values (dimensionless)."""
    beta = phi4_beta_one_loop if beta is None else beta
    t_values = np.atleast_1d(np.asarray(t_values, dtype=float))
    sol = _ch06_integrate.solve_ivp(lambda t, y: [float(beta(y[0]))], (0.0, float(t_values[-1])), [lam0],
                                    method="DOP853", t_eval=t_values, rtol=rtol, atol=atol)
    return sol.y[0]


def phi4_fixed_order_vertex(q_over_mu, lam_mu):
    """Massless one-loop four-point vertex at the symmetric point, in terms of
    the coupling at scale μ: Γ⁽⁴⁾(q) = λ(μ) + (3λ(μ)²/16π²) ln(q/μ). Dimensionless."""
    return lam_mu + 3 * lam_mu**2 / (16 * np.pi**2) * np.log(q_over_mu)


def phi4_beta_epsilon(couplings, eps):
    """One-loop flow of the dimensionless couplings (r, u) = (m²/μ², λμ^{-ε}) of
    λφ⁴/4! in d = 4 − ε (MS-bar): μ dr/dμ = (−2 + u/16π²) r,
    μ du/dμ = −εu + 3u²/(16π²). Returns the array (β_r, β_u), dimensionless."""
    r, u = couplings
    return np.array([(-2 + u / (16 * np.pi**2)) * r, -eps * u + 3 * u**2 / (16 * np.pi**2)])


def phi4_wilson_fisher_point(eps):
    """Nontrivial one-loop fixed point (r*, u*) = (0, 16π²ε/3) of phi4_beta_epsilon."""
    return np.array([0.0, 16 * np.pi**2 * eps / 3])


def rg_stability_matrix(beta, point, step=1e-6):
    """Linearize a flow μ dg/dμ = β(g) at a fixed point: the matrix
    M_ij = ∂β_i/∂g_j by central differences (relative step), and its eigenvalues
    sorted ascending. A negative eigenvalue −y is a relevant direction with RG
    eigenvalue y (it grows toward the infrared); positive ones are irrelevant.
    Units: those of β/g (dimensionless for dimensionless couplings)."""
    point = np.asarray(point, dtype=float)
    n = point.size
    m = np.empty((n, n))
    for j in range(n):
        h = step * max(1.0, abs(point[j]))
        dp = np.zeros(n)
        dp[j] = h
        m[:, j] = (np.asarray(beta(point + dp)) - np.asarray(beta(point - dp))) / (2 * h)
    return m, np.sort(linalg.eigvals(m).real)


def operator_coupling_dimension(n_fields, n_derivatives=0, d=4):
    """Mass dimension of the coupling g of a scalar operator ∂^k φ^n in d
    dimensions: [g] = d − n(d − 2)/2 − k. Positive: relevant; zero: marginal;
    negative: irrelevant. Vectorized."""
    return d - np.asarray(n_fields) * (d - 2) / 2 - np.asarray(n_derivatives)


def operator_relevance(n_fields, n_derivatives=0, d=4):
    """'relevant', 'marginal' or 'irrelevant' by the sign of operator_coupling_dimension."""
    g = operator_coupling_dimension(n_fields, n_derivatives, d)
    return "relevant" if g > 1e-12 else ("irrelevant" if g < -1e-12 else "marginal")
