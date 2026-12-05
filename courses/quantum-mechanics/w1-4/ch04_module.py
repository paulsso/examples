# --- Chapter 4: square wells and bound states ---------------------------------
# Model units ħ = m = 1 by default (pass mass, hbar for SI). The finite well is
# V(x) = −V₀ for |x| < a, 0 outside (half-width a); bound energies are negative.
from scipy import optimize


def infinite_well_energy(n, length, mass=1.0, hbar=1.0):
    """E_n = n²π²ħ²/(2mL²) for a box of width L (energy units of ħ²/(mL²)).
    Vectorized over n = 1, 2, …"""
    n = np.asarray(n, dtype=float)
    return n**2 * np.pi**2 * hbar**2 / (2 * mass * length**2)


def finite_well_z0(a, v0, mass=1.0, hbar=1.0):
    """Dimensionless well strength z₀ = a√(2mV₀)/ħ."""
    return a * np.sqrt(2 * mass * v0) / hbar


def finite_well_bound_count(z0):
    """Number of bound states ⌈2z₀/π⌉ of a finite well (at least 1 for z₀ > 0)."""
    return int(np.ceil(2 * z0 / np.pi))


def finite_well_energies(a, v0, mass=1.0, hbar=1.0):
    """Bound-state energies of the finite square well, by root finding (brentq)
    on z = a√(2m(E + V₀))/ħ: even states z tan z = √(z₀² − z²), odd states
    −z cot z = √(z₀² − z²), the k-th root lying in [kπ/2, min((k+1)π/2, z₀)].
    Returns the energies E = ħ²z²/(2ma²) − V₀ (ascending, all < 0)."""
    z0 = finite_well_z0(a, v0, mass, hbar)
    zs = []
    for k in range(finite_well_bound_count(z0)):
        lo = k * np.pi / 2
        hi = min((k + 1) * np.pi / 2, z0)
        if k % 2 == 0:
            f = lambda z: z * np.sin(z) - np.sqrt(z0**2 - z**2) * np.cos(z)
        else:
            f = lambda z: -z * np.cos(z) - np.sqrt(z0**2 - z**2) * np.sin(z)
        if f(lo) * f(hi) > 0:          # root at the threshold z = z₀ exactly
            continue
        zs.append(optimize.brentq(f, lo, hi, xtol=1e-15))
    z = np.array(zs)
    return hbar**2 * z**2 / (2 * mass * a**2) - v0


def finite_well_potential(x, a, v0, edge_average=True):
    """Sampled well −V₀ for |x| < a, 0 outside. With edge_average=True a grid
    point lying exactly on an edge |x| = a gets the mean −V₀/2, which restores
    second-order convergence of fd_hamiltonian; False samples the step naively."""
    x = np.asarray(x, dtype=float)
    v = np.where(np.abs(x) < a, -v0, 0.0)
    if edge_average:
        on_edge = np.isclose(np.abs(x), a, rtol=0, atol=1e-9 * max(a, 1.0))
        v[on_edge] = -v0 / 2
    return v


def finite_well_fd_energies(a, v0, box_length, n, k=None, edge_average=True, mass=1.0, hbar=1.0):
    """Lowest k eigenvalues (all if k is None) of fd_hamiltonian for the finite
    well centred in a Dirichlet box of the given length, on n interior points
    (spacing box_length/(n+1)). The matrix is tridiagonal, so its eigenvalues
    come from linalg.eigh_tridiagonal in O(n·k). Returns (energies, h)."""
    x, h = grid(n, box_length)
    ham = fd_hamiltonian(finite_well_potential(x, a, v0, edge_average), h, mass, hbar)
    select, rng = ("a", None) if k is None else ("i", (0, k - 1))
    w = linalg.eigh_tridiagonal(np.diag(ham).copy(), np.diag(ham, 1).copy(),
                                eigvals_only=True, select=select, select_range=rng)
    return w, h


def delta_well_energy(alpha, mass=1.0, hbar=1.0):
    """The single bound state of V = −α δ(x): E = −mα²/(2ħ²)."""
    return -mass * alpha**2 / (2 * hbar**2)
