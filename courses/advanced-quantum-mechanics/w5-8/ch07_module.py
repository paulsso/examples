# --- Chapter 7: the WKB approximation and semiclassical physics ----------------
# Units: ħ = m = 1 model units unless stated; the alpha-decay functions use
# MeV, fm and seconds (with ħc = HBARC_MEV_FM and e² = αħc).
from scipy import optimize, special
from functools import lru_cache
from scipy.linalg import eigh_tridiagonal


@lru_cache(maxsize=None)
def _gauss_legendre_rule(n_nodes):
    """Cached Gauss–Legendre nodes and weights on [−1, 1]."""
    return special.roots_legendre(n_nodes)


def wkb_action(potential, energy, a, b, mass=1.0, hbar=1.0, n_nodes=96, forbidden=False):
    """(1/ħ)∫_a^b |p| dx with |p| = √(2m|E − V|), between two turning points
    a < b, by Gauss–Legendre after x = (a+b)/2 + (b−a)/2·sin φ, which removes
    the square-root endpoint behaviour. forbidden=True integrates
    √(2m(V − E)) (a barrier). Dimensionless (radians)."""
    phi, w = _gauss_legendre_rule(n_nodes)
    phi = phi * np.pi / 2
    x = 0.5 * (a + b) + 0.5 * (b - a) * np.sin(phi)
    diff = np.asarray(potential(x)) - energy
    p = np.sqrt(2 * mass * np.clip(diff if forbidden else -diff, 0.0, None))
    return float(np.sum(w * p * np.cos(phi)) * (np.pi / 2) * 0.5 * (b - a) / hbar)


def turning_points(potential, energy, x_min, x_lo, x_hi):
    """Classical turning points (a, b) of a single well: the roots of
    V(x) = E on either side of the minimum x_min, inside [x_lo, x_hi]."""
    f = lambda x: float(potential(x)) - energy
    return (optimize.brentq(f, x_lo, x_min, xtol=1e-15, rtol=1e-15),
            optimize.brentq(f, x_min, x_hi, xtol=1e-15, rtol=1e-15))


def bohr_sommerfeld_energies(potential, n_levels, x_min, x_lo, x_hi, maslov=0.5,
                             mass=1.0, hbar=1.0, e_max=None):
    """Energies E_n, n = 0 … n_levels−1, of a single well from the
    Bohr–Sommerfeld rule ∮p dx = 2πħ(n + μ), μ = maslov (½ for two smooth
    turning points). x_min is the bottom of the well and [x_lo, x_hi] must
    contain both turning points of every level. Energy units of V."""
    v0 = float(potential(x_min))

    def loop_action(e):
        a, b = turning_points(potential, e, x_min, x_lo, x_hi)
        return 2 * wkb_action(potential, e, a, b, mass, hbar)

    top = e_max if e_max is not None else min(float(potential(x_lo)), float(potential(x_hi)))
    levels = []
    for n in range(n_levels):
        target = 2 * np.pi * (n + maslov)
        levels.append(optimize.brentq(lambda e: loop_action(e) - target,
                                      v0 + 1e-12 * max(1.0, abs(v0)), top - 1e-12 * max(abs(top), 1e-300),
                                      xtol=1e-14, rtol=1e-15))
    return np.array(levels)


def grid_energies(potential, length, n_points, k, mass=1.0, hbar=1.0):
    """Lowest k eigenvalues of −ħ²/(2m) d²/dx² + V on the core's centered
    `grid`, with Dirichlet walls at ±length/2: the second-order
    finite-difference Hamiltonian (as fd_hamiltonian builds it), solved as a
    tridiagonal matrix, then Richardson-extrapolated from n and 2n+1 points
    (the spacing halves), which cancels the O(h²) error. Energy units of V."""
    def lowest(n):
        x, h = grid(n, length)
        t = hbar**2 / (2 * mass * h**2)
        return eigh_tridiagonal(np.asarray(potential(x)) + 2 * t, -t * np.ones(n - 1),
                                select="i", select_range=(0, k - 1))[0]
    return (4 * lowest(2 * n_points + 1) - lowest(n_points)) / 3


def double_well_potential(x, a):
    """V = (x² − a²)²/(8a²): minima at ±a with curvature 1 (ω = 1 for
    m = 1), barrier height a²/8. ħ = m = 1 units."""
    x = np.asarray(x, dtype=float)
    return (x * x - a * a) ** 2 / (8 * a * a)


def double_well_splitting_wkb(a, energy=0.5):
    """The textbook WKB splitting of the double well above,
    ΔE = (ħω/π) exp(−∫|p|dx/ħ) between the inner turning points at
    E = ħω/2. ħ = m = ω = 1."""
    x0 = np.sqrt(a * a - np.sqrt(8 * a * a * energy))
    return float(np.exp(-wkb_action(lambda x: double_well_potential(x, a), energy, -x0, x0,
                                    forbidden=True)) / np.pi)


def double_well_splitting_instanton(a):
    """Instanton (dilute-gas) splitting of the same double well:
    ΔE = 2ħω √(mωd²/(πħ)) e^{−S₀/ħ} with d = 2a the distance between the
    minima and S₀ = ∫√(2mV)dx = 2a²/3, i.e. ΔE = (4a/√π) e^{−2a²/3}."""
    return float(4 * a / np.sqrt(np.pi) * np.exp(-2 * a * a / 3))


def gamow_exponent(z1, z2, q_mev, radius_fm, mass_mev):
    """2G = (2/ħ)∫_R^b √(2μ(V − Q)) dr for the Coulomb barrier
    V = Z₁Z₂e²/r between the nuclear radius R and the outer turning point
    b = Z₁Z₂e²/Q: 2G = (2√(2μQ)/ħ) b [arccos√x − √(x(1 − x))], x = R/b.
    Q in MeV, R in fm, the reduced mass μc² in MeV. Dimensionless."""
    e2 = ALPHA * HBARC_MEV_FM
    b = z1 * z2 * e2 / q_mev
    x = radius_fm / b
    return 2 * np.sqrt(2 * mass_mev * q_mev) / HBARC_MEV_FM * b * (np.arccos(np.sqrt(x))
                                                                    - np.sqrt(x * (1 - x)))


def alpha_decay_log10_half_life(z_daughter, a_daughter, q_mev, r0_fm=1.2):
    """Gamow-model log₁₀(t½ / s) of an alpha emitter: an alpha particle hitting
    the barrier at the rate v/(2R), each time tunneling with probability
    e^{−2G}. R = r0 (A_d^{1/3} + 4^{1/3}) fm (touching spheres); masses
    A × 931.494 MeV; nonrelativistic v. A one-parameter model, good to an
    order of magnitude or two."""
    m_u = 931.494
    mu = 4 * a_daughter * m_u / (4 + a_daughter)
    radius = r0_fm * (a_daughter ** (1 / 3) + 4 ** (1 / 3))
    v = C_LIGHT * np.sqrt(2 * q_mev / mu) * 1e15                  # fm/s
    two_g = gamow_exponent(2, z_daughter, q_mev, radius, mu)
    return (np.log(2) - np.log(v / (2 * radius)) + two_g) / np.log(10)
