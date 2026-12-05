# --- Chapter 10: the hydrogen atom -------------------------------------------
from scipy import sparse
from scipy.sparse.linalg import eigsh

RYDBERG_EV = HARTREE_EV / 2    # R∞hc ≈ 13.6057 eV (infinite nuclear mass)


def reduced_mass_factor(nuclear_mass=None):
    """μ/m_e = 1/(1 + m_e/M) for a nucleus of mass M in kg; 1 if M is None
    (infinitely heavy nucleus). Dimensionless."""
    return 1.0 if nuclear_mass is None else 1.0 / (1.0 + M_E / nuclear_mass)


def hydrogen_energy_ev(n, z=1, nuclear_mass=None):
    """Bohr energy E_n = −(μ/m_e) Z² R∞hc / n² in eV for a one-electron atom
    of nuclear charge Z. nuclear_mass in kg (None: infinitely heavy, the
    hartree-based E_n = −Z²/(2n²) hartree). Vectorized over n."""
    n = np.asarray(n, dtype=float)
    return -reduced_mass_factor(nuclear_mass) * z**2 * RYDBERG_EV / n**2


def hydrogen_line_nm(n_lower, n_upper, z=1, nuclear_mass=M_P):
    """Vacuum wavelength in nm of the n_upper → n_lower line of a
    one-electron atom (Rydberg formula through the Bohr energies). The
    default nuclear mass is the proton's (hydrogen)."""
    de = (hydrogen_energy_ev(n_upper, z, nuclear_mass)
          - hydrogen_energy_ev(n_lower, z, nuclear_mass)) * EV
    return H_PLANCK * C_LIGHT / de * 1e9


def air_refractive_index(vacuum_nm):
    """Refractive index of standard dry air (15 °C, 101.325 kPa, 0.045 %
    CO₂) from the vacuum wavelength in nm: the Edlén formula as revised by
    Birch & Downs and adopted by the IAU (Morton 2000). Valid 200 nm–2 μm."""
    s2 = (1e3 / np.asarray(vacuum_nm, dtype=float)) ** 2          # (1/μm)²
    return 1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2)


def hydrogen_radial_function(n, l, r, z=1):
    """Normalized radial function R_nl(r) of hydrogen-like atoms in atomic
    units (r in Bohr radii a₀, R in a₀^(−3/2)), ∫ R² r² dr = 1:
        R_nl = √((2Z/n)³ (n−l−1)!/(2n (n+l)!)) e^(−ρ/2) ρ^l L_(n−l−1)^(2l+1)(ρ),
    ρ = 2Zr/n. Vectorized over r."""
    from math import factorial
    from scipy import special
    rho = 2 * z * np.asarray(r, dtype=float) / n
    norm = np.sqrt((2 * z / n) ** 3 * factorial(n - l - 1) / (2 * n * factorial(n + l)))
    return norm * np.exp(-rho / 2) * rho**l * special.eval_genlaguerre(n - l - 1, 2 * l + 1, rho)


def hydrogen_mean_radius(n, l):
    """Closed form ⟨r⟩_nl = (3n² − l(l + 1))/2 in units of a₀/Z."""
    return (3 * n**2 - l * (l + 1)) / 2


def log_grid(n, r_min=1e-8, r_max=200.0):
    """Logarithmic radial grid r_i = r_min e^(x_i) with x uniform (the core's
    grid on [0, ln(r_max/r_min)]). Returns (r, dx); r in the caller's units."""
    x, dx = grid(n, np.log(r_max / r_min), centered=False)
    return r_min * np.exp(x), dx


def radial_levels_log(potential, l, k=5, n=4000, r_min=1e-8, r_max=200.0, shift=-1.0):
    """Lowest k levels of the radial equation (ħ = m = 1, atomic units for
    the Coulomb problem) on a logarithmic grid. With r = eˣ and
    u(r) = √r χ(x) the equation −½u″ + [V + l(l+1)/(2r²)]u = Eu becomes
        −½χ″ + [(l + ½)²/2 + r² V(r)] χ = E r² χ,
    a generalized eigenproblem A χ = E B χ, B = diag(r²), with a uniform
    second-order stencil in x (error ∝ dx²). It is solved in shift-invert
    form around `shift`, which must lie below the lowest level: the matrix
    A − shift·B is then positive definite and the small-r points, where A
    is huge, do not spoil the accuracy. `potential` is a callable V(r).
    Returns (energies, u, r, dx) with u[:, i] = u_i(r_i) normalized so that
    Σ u² r dx = 1 (the grid version of ∫ u² dr = 1)."""
    r, dx = log_grid(n, r_min, r_max)
    diag = 1 / dx**2 + (l + 0.5) ** 2 / 2 + r**2 * potential(r)
    off = np.full(n - 1, -0.5 / dx**2)
    a = sparse.diags([off, diag, off], [-1, 0, 1], format="csc")
    b = sparse.diags(r**2, format="csc")
    w, chi = eigsh(a, k, M=b, sigma=shift, which="LM", v0=np.ones(n))
    order = np.argsort(w)
    w, chi = w[order], chi[:, order]
    u = chi * np.sqrt(r)[:, None]
    u /= np.sqrt(np.sum(u**2 * r[:, None], axis=0) * dx)
    u *= np.sign(u[np.argmax(np.abs(u) > 1e-3 * np.abs(u).max(axis=0), axis=0), np.arange(k)])
    return w, u, r, dx


def count_radial_nodes(u, tol=1e-8):
    """Number of sign changes of a sampled radial function, ignoring the
    tails where |u| < tol·max|u|."""
    u = np.asarray(u)
    big = u[np.abs(u) > tol * np.abs(u).max()]
    return int(np.sum(np.sign(big[1:]) != np.sign(big[:-1])))
