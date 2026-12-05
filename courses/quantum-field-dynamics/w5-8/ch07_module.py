# --- Chapter 7: critical phenomena and universality ---------------------------
# Ising units: coupling J = 1 and k_B = 1, so temperatures T are in units of
# J/k_B and K = J/(k_B T) is dimensionless. Spins s = ±1.

import itertools

from scipy import optimize as _ch07_optimize


def curie_weiss_magnetization(T, h=0.0, z=4, J=1.0):
    """Mean-field (Curie–Weiss) magnetization per spin, the largest root of
    m = tanh((zJm + h)/T); z is the coordination number (4: square lattice),
    so T_c^MF = zJ. T and h in units of J (k_B = 1). Vectorized over T."""
    def one(tt):
        f = lambda m: m - np.tanh((z * J * m + h) / tt)
        if h == 0.0 and tt >= z * J:
            return 0.0
        lo = 1e-300 if h == 0.0 else -1.0
        return _ch07_optimize.brentq(f, lo, 1.0, xtol=1e-15, rtol=2e-15, maxiter=500)
    out = np.vectorize(one)(np.asarray(T, dtype=float))
    return float(out) if out.ndim == 0 else out


def onsager_tc(J=1.0):
    """Exact critical temperature of the square-lattice Ising model,
    T_c = 2J/ln(1 + √2) ≈ 2.269 J/k_B (Onsager 1944)."""
    return 2 * J / np.log(1 + np.sqrt(2))


def onsager_magnetization(T, J=1.0):
    """Spontaneous magnetization of the square-lattice Ising model (Yang 1952),
    M = (1 − sinh⁻⁴(2J/T))^{1/8} below T_c, 0 above. T in units of J/k_B."""
    T = np.asarray(T, dtype=float)
    x = 1 - np.sinh(2 * J / T) ** -4.0
    return np.where(x > 0, np.abs(x) ** 0.125, 0.0)


def ising_ring_partition(n_sites, K):
    """Partition function of a periodic Ising chain of n_sites spins with
    nearest-neighbour coupling K (dimensionless), from the 2×2 transfer matrix:
    Z = (2 cosh K)^N + (2 sinh K)^N."""
    return (2 * np.cosh(K)) ** n_sites + (2 * np.sinh(K)) ** n_sites


def ising_ring_partition_brute(n_sites, K):
    """The same Z (dimensionless) by summing e^{K Σ s_i s_{i+1}} over all 2^N
    configurations; a brute-force check for small N."""
    total = 0.0
    for s in itertools.product((1, -1), repeat=n_sites):
        s = np.array(s)
        total += np.exp(K * np.sum(s * np.roll(s, -1)))
    return float(total)


def decimate_chain(K):
    """Exact b = 2 decimation of the 1D Ising chain: tanh K' = tanh² K,
    i.e. K' = ½ ln cosh 2K. Returns (K', A) with the spin-independent factor
    A = 2√(cosh 2K) per removed spin. Dimensionless, vectorized."""
    K = np.asarray(K, dtype=float)
    return 0.5 * np.log(np.cosh(2 * K)), 2 * np.sqrt(np.cosh(2 * K))


def ising_chain_xi_closed_form(K):
    """Correlation length of the 1D Ising chain in lattice spacings,
    ξ = −1/ln tanh K (from ⟨s₀s_r⟩ = tanh^r K)."""
    return -1.0 / np.log(np.tanh(np.asarray(K, dtype=float)))


def migdal_kadanoff_2d(K, bond_moving_first=True):
    """One b = 2 Migdal–Kadanoff step on the square lattice. Moving bonds first
    (double them, then decimate): K' = ½ ln cosh 4K. Decimating first (then
    double): K' = ln cosh 2K. Dimensionless, vectorized."""
    K = np.asarray(K, dtype=float)
    return 0.5 * np.log(np.cosh(4 * K)) if bond_moving_first else np.log(np.cosh(2 * K))


def rg_fixed_point_1d(recursion, bracket):
    """Nontrivial fixed point K* = R(K*) of a one-coupling recursion inside
    `bracket`, and the thermal exponent ν = ln b / ln R'(K*) for b = 2.
    Both dimensionless."""
    k_star = _ch07_optimize.brentq(lambda k: recursion(k) - k, *bracket, xtol=1e-15, rtol=2e-15)
    h = 1e-6
    slope = (recursion(k_star + h) - recursion(k_star - h)) / (2 * h)
    return float(k_star), float(np.log(2.0) / np.log(slope))


def epsilon_expansion_exponents(eps, n_components=1, order=2):
    """ε-expansion of the O(N) Wilson–Fisher exponents in d = 4 − ε:
        ν = ½ + (N+2)ε/(4(N+8)) + (N+2)(N²+23N+60)ε²/(8(N+8)³),
        η = (N+2)ε²/(2(N+8)²).
    order = 1 keeps ν to O(ε) (and η = 0). Returns (ν, η)."""
    n = n_components
    nu = 0.5 + (n + 2) * eps / (4 * (n + 8))
    eta = 0.0
    if order >= 2:
        nu += (n + 2) * (n**2 + 23 * n + 60) * eps**2 / (8 * (n + 8) ** 3)
        eta = (n + 2) * eps**2 / (2 * (n + 8) ** 2)
    return nu, eta


def phi4_anomalous_dimension(lam):
    """Two-loop field anomalous dimension of single-component λφ⁴/4!:
    γ_φ = λ²/(12(16π²)²). Dimensionless; η = 2γ_φ at a fixed point."""
    return np.asarray(lam, dtype=float) ** 2 / (12 * (16 * np.pi**2) ** 2)


def log_log_slope(x, y):
    """Least-squares slope of ln y against ln x: a critical exponent from data
    y ∝ x^slope (both positive arrays)."""
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])
