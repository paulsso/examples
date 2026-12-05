# --- Chapter 6: scattering theory in three dimensions --------------------------
# Units: ħ = m = 1 model units unless stated (lengths in any unit a, wave
# numbers in 1/a, energies in ħ²/(m a²)); rutherford_cross_section takes
# any consistent units (e.g. MeV and fm with e² = αħc = 1.44 MeV fm).
from scipy import special


def radial_phase_shifts(potential, k, l_max, r_max=30.0, n_points=10000, mass=1.0, hbar=1.0):
    """Phase shifts δ_0 … δ_lmax (radians) of a central potential V(r) at wave
    number k, from Numerov integration of u'' = [l(l+1)/r² + 2mV/ħ² − k²]u on
    (0, r_max], all l at once, matched to Riccati–Bessel functions at two
    radii near r_max (where V must be negligible). `potential` is a
    vectorized function of r. Returns δ_l reduced to (−π/2, π/2]."""
    r, h = np.linspace(0.0, r_max, n_points + 1, retstep=True)
    ls = np.arange(l_max + 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = (ls[None, :] * (ls[None, :] + 1) / r[:, None] ** 2
             + 2 * mass / hbar**2 * np.asarray(potential(r))[:, None] - k**2)   # u'' = w u
    # start from the regular solution u ≈ r^{l+1}(1 + a1 r), a1 = m r V(r)/(ħ²(l+1)) as r → 0
    a1 = mass * r[1] * float(potential(r[1])) / (hbar**2 * (ls + 1))
    u_prev = r[1] ** (ls + 1) * (1 + a1 * r[1])
    u_curr = r[2] ** (ls + 1) * (1 + a1 * r[2])
    c = h * h / 12
    up = 2 * (1 + 5 * c * w)                          # Numerov coefficients, all steps at once
    down = 1 - c * w
    inv = 1 / down
    i1 = n_points - 40
    u_match = None
    for i in range(2, n_points):
        u_prev, u_curr = u_curr, (up[i] * u_curr - down[i - 1] * u_prev) * inv[i + 1]
        if i + 1 == i1:
            u_match = u_curr.copy()
        if i % 64 == 0:                               # rescale large l to avoid overflow
            scale = np.maximum(np.abs(u_curr), 1.0)
            u_prev, u_curr = u_prev / scale, u_curr / scale
            if u_match is not None:
                u_match = u_match / scale
    r1, r2 = r[i1], r[n_points]
    rho = u_curr / u_match
    j1, j2 = special.spherical_jn(ls, k * r1), special.spherical_jn(ls, k * r2)
    y1, y2 = special.spherical_yn(ls, k * r1), special.spherical_yn(ls, k * r2)
    tan_delta = (r2 * j2 - rho * r1 * j1) / (r2 * y2 - rho * r1 * y1)
    return np.arctan(tan_delta)


def hard_sphere_phase_shifts(ka, l_max):
    """Phase shifts of a hard sphere of radius a: tan δ_l = j_l(ka)/y_l(ka).
    Dimensionless ka; returns radians for l = 0 … l_max."""
    ls = np.arange(l_max + 1)
    with np.errstate(over="ignore", invalid="ignore"):
        return np.arctan(special.spherical_jn(ls, ka) / special.spherical_yn(ls, ka))


def partial_wave_amplitude(deltas, k, theta):
    """f(θ) = (1/k) Σ (2l+1) e^{iδ_l} sin δ_l P_l(cos θ), in units of length
    (1/k); vectorized over theta (radians)."""
    deltas = np.asarray(deltas)
    ls = np.arange(deltas.size)
    x = np.cos(np.asarray(theta, dtype=float))
    legendre = special.eval_legendre(ls[:, None], np.atleast_1d(x)[None, :])
    f = ((2 * ls + 1) * np.exp(1j * deltas) * np.sin(deltas)) @ legendre / k
    return f.reshape(np.shape(x))


def partial_wave_cross_section(deltas, k):
    """σ = (4π/k²) Σ (2l+1) sin²δ_l, in units of length²."""
    deltas = np.asarray(deltas)
    ls = np.arange(deltas.size)
    return float(4 * np.pi / k**2 * np.sum((2 * ls + 1) * np.sin(deltas) ** 2))


def integrated_cross_section(amplitude, n_nodes=200):
    """σ = ∫|f|² dΩ for an azimuthally symmetric amplitude f(θ) (a function of
    θ in radians), by Gauss–Legendre quadrature in cos θ. Units of |f|²."""
    x, wts = special.roots_legendre(n_nodes)
    return float(2 * np.pi * np.sum(wts * np.abs(amplitude(np.arccos(x))) ** 2))


def born_amplitude(potential, q, r_max=40.0, n_points=40000, mass=1.0, hbar=1.0):
    """First Born amplitude of a central potential,
    f_B(q) = −(2m/ħ²) ∫₀^∞ r V(r) sin(qr)/q dr, q = 2k sin(θ/2) the momentum
    transfer (1/length). Simpson's rule on (0, r_max]; vectorized over q."""
    from scipy.integrate import simpson
    r = np.linspace(0.0, r_max, n_points + 1)
    q = np.atleast_1d(np.asarray(q, dtype=float))
    with np.errstate(divide="ignore", invalid="ignore"):
        rv = np.nan_to_num(r * np.asarray(potential(r)), nan=0.0, posinf=0.0, neginf=0.0)
    rv[0] = 0.0                                   # r V(r) r sin(qr)/(qr) → 0 at r = 0
    integrand = rv * r * np.sinc(np.outer(q, r) / np.pi)
    return -2 * mass / hbar**2 * simpson(integrand, x=r, axis=-1)


def yukawa_born_amplitude(q, strength, mu, mass=1.0, hbar=1.0):
    """Closed-form Born amplitude of V(r) = g e^{−μr}/r:
    f_B = −2mg/(ħ²(μ² + q²)). Units of length."""
    return -2 * mass * strength / (hbar**2 * (mu**2 + np.asarray(q, dtype=float) ** 2))


def rutherford_cross_section(theta, coupling, energy):
    """Rutherford dσ/dΩ = (Z₁Z₂e²/(4E))² / sin⁴(θ/2); coupling = Z₁Z₂e² and
    energy E in consistent units (MeV fm and MeV give fm² per steradian)."""
    return (coupling / (4 * energy)) ** 2 / np.sin(np.asarray(theta) / 2) ** 4


def square_well_phase_shift(k, depth_k0, radius=1.0):
    """Exact s-wave phase shift (radians, in (−π/2, π/2]) of the attractive well
    V = −ħ²K₀²/(2m) for r < R: tan(kR + δ₀) = (k/k′) tan(k′R), k′² = k² + K₀²."""
    kp = np.sqrt(k**2 + depth_k0**2)
    d = np.arctan(k / kp * np.tan(kp * radius)) - k * radius
    return np.arctan(np.tan(d))


def square_well_scattering_length(depth_k0, radius=1.0):
    """Scattering length of the attractive square well,
    a = R[1 − tan(K₀R)/(K₀R)], in the units of R. Diverges at K₀R = π/2."""
    x = depth_k0 * radius
    return radius * (1 - np.tan(x) / x)
