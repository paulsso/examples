# --- Chapter 12: Spontaneous symmetry breaking and the Higgs mechanism --------
#  Natural units ħ = c = 1, masses in GeV (or in units of μ for the toy
#  potentials). Uses the core's Pauli matrices for the SU(2) generators and
#  M_Z_GEV from Chapter 11.
from scipy import optimize

G_FERMI = sc.physical_constants["Fermi coupling constant"][0]   # GeV⁻² (G_F/(ħc)³)


def mexican_hat_potential(phi, mu=1.0, lam=1.0):
    """O(N) potential V(φ) = −½μ²|φ|² + ¼λ|φ|⁴ for a real N-vector φ (the
    last axis of `phi`). Units: μ in mass units, λ dimensionless, V in mass⁴."""
    r2 = np.sum(np.asarray(phi, dtype=float) ** 2, axis=-1)
    return -0.5 * mu**2 * r2 + 0.25 * lam * r2**2


def mexican_hat_minimum(n, mu=1.0, lam=1.0, seed=0):
    """Numerically minimize the O(n) potential from a seeded random start.
    Returns the minimizing n-vector (mass units). Its length is the vev
    v = μ/√λ; its direction is an accident of the start."""
    rng = np.random.default_rng(seed)
    x0 = rng.normal(size=n)
    res = optimize.minimize(lambda p: mexican_hat_potential(p, mu, lam), x0,
                            jac=lambda p: (-mu**2 + lam * p @ p) * p,
                            method="BFGS", options={"gtol": 1e-12})
    return res.x


def hessian_fd(func, x0, h=1e-4):
    """Central-difference Hessian ∂²f/∂x_i∂x_j of a scalar function at x0.
    Returns an (n, n) symmetric array in the units of f/x²."""
    x0 = np.asarray(x0, dtype=float)
    n = x0.size
    e = np.eye(n) * h
    hess = np.empty((n, n))
    for i in range(n):
        for j in range(i, n):
            hess[i, j] = hess[j, i] = (func(x0 + e[i] + e[j]) - func(x0 + e[i] - e[j])
                                       - func(x0 - e[i] + e[j]) + func(x0 - e[i] - e[j])) / (4 * h * h)
    return hess


def mexican_hat_spectrum(n, mu=1.0, lam=1.0, seed=0):
    """Squared masses (ascending) of the n fluctuation modes about the
    numerical minimum of the O(n) potential: eigenvalues of the
    finite-difference Hessian. Expect n − 1 zeros (Goldstones) and 2μ²."""
    vmin = mexican_hat_minimum(n, mu, lam, seed)
    return linalg.eigvalsh(hessian_fd(lambda p: mexican_hat_potential(p, mu, lam), vmin))


def gauge_boson_mass_matrix(generators, vacuum):
    """Gauge-boson mass² matrix M²_ab = Φ₀†{X_a, X_b}Φ₀ from |D_μΦ|² with
    D_μ = ∂_μ − i Σ_a A^a_μ X_a, for Hermitian generators X_a that include
    their couplings (e.g. g σ_a/2, g′Y) and the complex vacuum vector Φ₀
    (GeV). Returns a real symmetric matrix in GeV²; its eigenvalues are m²."""
    phi = np.asarray(vacuum, dtype=complex)
    k = len(generators)
    m2 = np.empty((k, k))
    for a in range(k):
        for b in range(k):
            m2[a, b] = np.real(phi.conj() @ anticommutator(generators[a], generators[b]) @ phi)
    return m2


def electroweak_vev(g_fermi=G_FERMI):
    """Higgs vacuum expectation value v = (√2 G_F)^(−1/2) in GeV."""
    return (np.sqrt(2) * g_fermi) ** -0.5


def electroweak_tree_level(alpha_mz, m_z=None, g_fermi=G_FERMI):
    """Tree-level electroweak parameters from the inputs (α(M_Z), G_F, M_Z):
    sin²2θ_W = 4πα/(√2 G_F M_Z²). Returns a dict with v, sin2_theta_w, g, g_prime,
    m_w (GeV) and the SU(2)×U(1) generators acting on the Higgs doublet."""
    m_z = M_Z_GEV if m_z is None else m_z
    v = electroweak_vev(g_fermi)
    s2 = 4 * np.pi * alpha_mz / (np.sqrt(2) * g_fermi * m_z**2)
    sw2 = (1 - np.sqrt(1 - s2)) / 2
    e = np.sqrt(4 * np.pi * alpha_mz)
    g, gp = e / np.sqrt(sw2), e / np.sqrt(1 - sw2)
    gens = [g * s / 2 for s in PAULI] + [gp * 0.5 * SIGMA_0]          # hypercharge Y = ½
    return {"v": v, "sin2_theta_w": sw2, "g": g, "g_prime": gp,
            "m_w": g * v / 2, "generators": gens}


def higgs_doublet_vacuum(v):
    """Higgs doublet vacuum Φ₀ = (0, v/√2) (GeV), complex 2-vector."""
    return np.array([0.0, v / np.sqrt(2)], dtype=complex)
