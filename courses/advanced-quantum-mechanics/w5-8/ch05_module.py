# --- Chapter 5: adiabatic evolution and geometric phases ----------------------
# Units: ħ = 1 model units (energies and rates in the same arbitrary unit,
# times in its inverse), except aharonov_bohm_phase, which is SI.


def _ordered_product(steps):
    """U[n-1] ... U[1] U[0] for a stack of matrices of shape (n, d, d), by
    pairwise (tree) multiplication: log2(n) batched matmuls."""
    u = np.asarray(steps)
    while u.shape[0] > 1:
        if u.shape[0] % 2:
            u = np.concatenate([u, np.eye(u.shape[1], dtype=u.dtype)[None]], axis=0)
        u = u[1::2] @ u[0::2]
    return u[0]


def two_level_step_propagators(field, dt):
    """Exact propagators exp(-i dt b·σ) of H = b·σ (ħ = 1), vectorized.
    `field` has shape (n, 3): the vector b at the midpoint of each step, in
    energy units. Returns an array of shape (n, 2, 2)."""
    b = np.atleast_2d(np.asarray(field, dtype=float))
    mag = np.linalg.norm(b, axis=1)
    safe = np.where(mag > 0, mag, 1.0)
    c = np.cos(mag * dt)[:, None, None]
    s = (np.sin(mag * dt) / safe)[:, None, None]
    bs = np.einsum("ni,ijk->njk", b, np.array(PAULI))
    return c * SIGMA_0[None] - 1j * s * bs


def landau_zener_probability(coupling, sweep_rate, hbar=1.0):
    """Landau–Zener probability of staying in the diabatic state (of jumping
    the gap) for H = (αt/2)σ_z + Vσ_x: P = exp(−2πV²/(ħ|α|)).
    V (coupling) is in energy units, α (sweep_rate) in energy per time."""
    return np.exp(-2 * np.pi * np.asarray(coupling) ** 2 / (hbar * np.abs(sweep_rate)))


def landau_zener_numerical(coupling, sweep_rate, t_max=40.0, n_steps=80000):
    """Diabatic-transition probability from integrating the time-dependent
    Schrödinger equation for H(t) = (αt/2)σ_z + Vσ_x (ħ = 1), t ∈ [−T, T].
    Exponential-midpoint (second-order Magnus) steps. Starts in the lower
    adiabatic state at −T and returns the population of the upper adiabatic
    state at +T, the state that continues the initial diabatic one."""
    dt = 2 * t_max / n_steps
    tm = -t_max + dt * (np.arange(n_steps) + 0.5)
    field = np.column_stack([np.full(n_steps, coupling), np.zeros(n_steps),
                             0.5 * sweep_rate * tm])
    u = _ordered_product(two_level_step_propagators(field, dt))

    def adiabatic(t):
        _, v = linalg.eigh(0.5 * sweep_rate * t * SIGMA_Z + coupling * SIGMA_X)
        return v[:, 0], v[:, 1]

    lower_start, _ = adiabatic(-t_max)
    _, upper_end = adiabatic(t_max)
    return float(abs(np.vdot(upper_end, u @ lower_start)) ** 2)


def spin_half_along(theta, phi):
    """Spin-½ state |+n̂⟩ along n̂ = (sinθ cosφ, sinθ sinφ, cosθ) in the gauge
    (cos θ/2, e^{iφ} sin θ/2). Angles in radians; vectorized over phi
    (returns shape (..., 2))."""
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    return np.stack([np.cos(theta / 2) + 0j, np.exp(1j * phi) * np.sin(theta / 2)], axis=-1)


def spin_coherent_state(j, theta, phi):
    """Spin-j state |j, m = j⟩ rotated to point along (θ, φ),
    exp(−iφJ_z) exp(−iθJ_y)|j, j⟩, in the basis m = j … −j: components
    √C(2j, j+m) cos^{j+m}(θ/2) sin^{j−m}(θ/2) e^{−imφ}. Angles in radians;
    vectorized over phi (returns shape (..., 2j+1))."""
    from scipy.special import comb
    dim = int(round(2 * j)) + 1
    m = j - np.arange(dim)
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    amp = (np.sqrt(comb(2 * j, j + m)) * np.cos(theta[..., None] / 2) ** (j + m)
           * np.sin(theta[..., None] / 2) ** (j - m))
    return amp * np.exp(-1j * m * phi[..., None])


def berry_phase_bargmann(states):
    """Discrete Berry phase of a closed loop of states (rows of `states`; the
    loop closes back to states[0]): γ = −arg ∏_k ⟨ψ_k|ψ_{k+1}⟩, in radians,
    in (−π, π]. Gauge invariant: each state appears once as bra and as ket."""
    s = np.asarray(states)
    overlaps = np.einsum("ki,ki->k", s.conj(), np.roll(s, -1, axis=0))
    return float(-np.angle(np.prod(overlaps / np.abs(overlaps))))


def berry_phase_cone(theta, n_points, j=0.5):
    """Discrete Berry phase (radians) of the spin-j coherent state |j, m = j⟩
    carried once around the cone of half-angle θ (n_points equally spaced
    azimuths). The adiabatic limit is −jΩ, Ω = 2π(1 − cos θ)."""
    phis = 2 * np.pi * np.arange(n_points) / n_points
    return berry_phase_bargmann(spin_coherent_state(j, theta, phis))


def rotating_field_phases(omega0, omega, theta, n_steps=20000):
    """Spin ½ in H(t) = (ω₀/2) n̂(t)·σ (ħ = 1), with n̂ on the cone of
    half-angle θ rotating about z at angular frequency ω (rad per time unit).
    Starts in the exactly cyclic state: the eigenvector of the rotating-frame
    Hamiltonian (ω₀n̂(0) − ωẑ)·σ/2 that continues |+n̂(0)⟩. Integrates one
    period T = 2π/ω with exact midpoint steps and returns (total,
    dynamical, geometric, cos θ'): the phases in radians, where the total
    is arg⟨ψ(0)|ψ(T)⟩, the dynamical −∫⟨ψ|H|ψ⟩dt (trapezoid on the step
    grid), the geometric their difference wrapped to (−π, π], and θ' is the
    polar angle of the state's Bloch vector."""
    period = 2 * np.pi / omega
    dt = period / n_steps
    tm = dt * (np.arange(n_steps) + 0.5)
    field = 0.5 * omega0 * np.column_stack([np.sin(theta) * np.cos(omega * tm),
                                            np.sin(theta) * np.sin(omega * tm),
                                            np.full(n_steps, np.cos(theta))])
    steps = two_level_step_propagators(field, dt)
    b_rot = 0.5 * np.array([omega0 * np.sin(theta), 0.0, omega0 * np.cos(theta) - omega])
    _, vecs = linalg.eigh(sum(c * s for c, s in zip(b_rot, PAULI)))
    psi = np.empty((n_steps + 1, 2), complex)
    psi[0] = vecs[:, 1]                            # the upper state, like |+n̂⟩
    for k in range(n_steps):                       # all states are needed for ⟨H⟩
        psi[k + 1] = steps[k] @ psi[k]
    t = dt * np.arange(n_steps + 1)
    sx = 2 * np.real(psi[:, 0].conj() * psi[:, 1])
    sy = 2 * np.imag(psi[:, 0].conj() * psi[:, 1])
    sz = np.abs(psi[:, 0]) ** 2 - np.abs(psi[:, 1]) ** 2
    energy = 0.5 * omega0 * (np.sin(theta) * (np.cos(omega * t) * sx + np.sin(omega * t) * sy)
                             + np.cos(theta) * sz)
    dynamical = -float(np.sum(0.5 * (energy[1:] + energy[:-1])) * dt)
    total = float(np.angle(np.vdot(psi[0], psi[-1])))
    geometric = float(np.angle(np.exp(1j * (total - dynamical))))
    return total, dynamical, geometric, float(sz[0])


def aharonov_bohm_phase(flux, charge=E_CHARGE):
    """Aharonov–Bohm phase qΦ/ħ (radians) for a charge q (C) encircling a
    magnetic flux Φ (Wb). SI units."""
    return charge * np.asarray(flux) / HBAR


def chern_number_lattice(d_vector, n_k=60, band=0):
    """Chern number of one band of a two-band Bloch Hamiltonian H(k) = d(k)·σ
    on the Brillouin zone [−π, π)², by the gauge-invariant plaquette method
    (products of overlaps around each small square, Fukui–Hatsugai–Suzuki).
    `d_vector(kx, ky)` returns the three components (vectorized arrays);
    band 0 is the lower band. Returns a float (an integer up to round-off)."""
    k = -np.pi + 2 * np.pi * np.arange(n_k) / n_k
    kx, ky = np.meshgrid(k, k, indexing="ij")
    dx, dy, dz = d_vector(kx, ky)
    h = (dx[..., None, None] * SIGMA_X + dy[..., None, None] * SIGMA_Y
         + dz[..., None, None] * SIGMA_Z)
    _, vecs = np.linalg.eigh(h)
    u = vecs[..., band]                                  # shape (n_k, n_k, 2)

    def link(a, b):
        z = np.sum(a.conj() * b, axis=-1)
        return z / np.abs(z)

    u_x = np.roll(u, -1, axis=0)
    u_y = np.roll(u, -1, axis=1)
    u_xy = np.roll(u_x, -1, axis=1)
    flux = np.angle(link(u, u_x) * link(u_x, u_xy) * link(u_xy, u_y) * link(u_y, u))
    return float(flux.sum() / (2 * np.pi))
