# --- Chapter 12: Lattice field theory ------------------------------------------
#  Lattice units (a = 1) throughout: couplings β, temperatures T in units of
#  J/k_B, energies per site in units of J. Every Monte Carlo routine takes a
#  seed for np.random.default_rng.
from scipy import special as _ch12_special


# --- compact U(1) gauge theory in two dimensions -------------------------------
def u1_wilson_action(theta, beta):
    """Wilson action S = β Σ_p (1 − cos θ_p) of a 2D periodic U(1) lattice
    gauge field θ of shape (2, L, L) (link angles, radians). Dimensionless."""
    return float(beta * np.sum(1 - np.cos(u1_plaquette_angles(theta))))


def u1_plaquette_exact(beta, volume=None):
    """⟨cos θ_p⟩ of 2D compact U(1) with the Wilson action. Infinite volume:
    I₁(β)/I₀(β) (the plaquettes are independent in axial gauge). On a periodic
    lattice of `volume` plaquettes, from the character expansion
    Z = Σ_n I_n(β)^V: ⟨cos θ_p⟩ = Σ_n I_n^{V−1} I_n' / Σ_n I_n^V. Vectorized in β."""
    beta = np.asarray(beta, dtype=float)
    if volume is None:
        return _ch12_special.ive(1, beta) / _ch12_special.ive(0, beta)
    b = beta.reshape(1, -1)
    n = np.arange(-40, 41)[:, None]
    i_n = _ch12_special.ive(n, b)                         # e^{−β} I_n(β)
    di_n = 0.5 * (_ch12_special.ive(n - 1, b) + _ch12_special.ive(n + 1, b))
    w = (i_n / i_n[40]) ** (volume - 1)                  # scaled by I_0^{V−1}
    return (np.sum(w * di_n, axis=0) / np.sum(w * i_n, axis=0)).reshape(beta.shape)


def u1_string_tension(beta):
    """Exact string tension of 2D compact U(1) in lattice units:
    ⟨W(R×T)⟩ = (I₁/I₀)^{RT} ⇒ σa² = −ln(I₁(β)/I₀(β)). Vectorized."""
    return -np.log(u1_plaquette_exact(beta))


def u1_metropolis(L, betas, sweeps, seed, step=1.5, therm=200):
    """Metropolis simulation of 2D compact U(1) (Wilson action) on an L×L torus
    (L even), one independent chain per coupling in `betas`, run side by side.
    Each sweep updates all links in four non-interacting sublattices (x-links
    on even/odd y, y-links on even/odd x); a proposal adds a uniform angle in
    [−step, step]. Returns (plaquette series ⟨cos θ_p⟩, shape (B, sweeps);
    topological-charge series, (B, sweeps) ints; acceptance rate per chain),
    measured after `therm` thermalization sweeps from the cold start θ = 0."""
    rng = np.random.default_rng(seed)
    beta = np.atleast_1d(np.asarray(betas, dtype=float))[:, None, None]
    nb = beta.shape[0]
    theta = np.zeros((nb, 2, L, L))
    plaq = np.empty((nb, sweeps))
    charge = np.empty((nb, sweeps))
    acc = np.zeros(nb)
    rows = np.arange(L) % 2
    for sweep in range(therm + sweeps):
        for mu in (0, 1):
            # θ_mu(x) enters p(x) with sign s and p(x − ν̂) with sign −s (ν ≠ mu)
            sign, back_axis = (1.0, -1) if mu == 0 else (-1.0, -2)
            for parity in (0, 1):
                sel = (rows == parity)[None, :] if mu == 0 else (rows == parity)[:, None]
                p = u1_plaquette_angles(theta)
                p_back = np.roll(p, 1, axis=back_axis)
                d = rng.uniform(-step, step, (nb, L, L))
                ds = -beta * (np.cos(p + sign * d) - np.cos(p)
                              + np.cos(p_back - sign * d) - np.cos(p_back))
                accept = sel & (rng.random((nb, L, L)) < np.exp(-np.maximum(ds, 0)))
                theta[:, mu] += np.where(accept, d, 0.0)
                acc += accept.sum(axis=(1, 2))
        if sweep >= therm:
            plaq[:, sweep - therm] = np.mean(np.cos(u1_plaquette_angles(theta)), axis=(1, 2))
            charge[:, sweep - therm] = u1_topological_charge(theta)
    return plaq, np.rint(charge).astype(int), acc / ((therm + sweeps) * 2 * L * L)


# --- 2D Ising model ---------------------------------------------------------------
def ising_exact_enumeration(L, T):
    """Exact ⟨E⟩/N, ⟨|M|⟩/N and C/N (k_B = J = 1) of the L×L periodic Ising
    model by summing all 2^(L²) states (L ≤ 5). T scalar."""
    n = L * L
    states = np.arange(2**n, dtype=np.int64)
    spins = 1 - 2 * ((states[:, None] >> np.arange(n)) & 1).astype(np.int8)
    s = spins.reshape(-1, L, L).astype(np.int32)
    e = -np.sum(s * np.roll(s, 1, 1) + s * np.roll(s, 1, 2), axis=(1, 2)).astype(float)
    m = np.abs(s.sum(axis=(1, 2))).astype(float)
    w = np.exp(-(e - e.min()) / T)
    z = w.sum()
    e_mean = (w @ e) / z
    return e_mean / n, (w @ m) / z / n, ((w @ e**2) / z - e_mean**2) / (T**2 * n)


def ising_metropolis(L, T, sweeps, seed, chains=16, therm=200):
    """Checkerboard Metropolis for the L×L periodic Ising model (L even,
    k_B = J = 1), `chains` independent Markov chains run side by side from
    a random start. Returns the energy per site after each sweep, shape
    (chains, sweeps), after `therm` thermalization sweeps."""
    rng = np.random.default_rng(seed)
    s = rng.choice(np.array([-1, 1]), size=(chains, L, L))
    checker = (np.add.outer(np.arange(L), np.arange(L)) % 2).astype(bool)
    out = np.empty((chains, sweeps))
    for sweep in range(therm + sweeps):
        for colour in (checker, ~checker):
            nb = (np.roll(s, 1, 1) + np.roll(s, -1, 1) + np.roll(s, 1, 2) + np.roll(s, -1, 2))
            de = 2 * s * nb
            flip = colour & (rng.random(s.shape) < np.exp(-np.maximum(de, 0) / T))
            s = np.where(flip, -s, s)
        if sweep >= therm:
            out[:, sweep - therm] = -np.sum(s * np.roll(s, 1, 1) + s * np.roll(s, 1, 2),
                                            axis=(1, 2)) / (L * L)
    return out


# --- error analysis -----------------------------------------------------------------
def integrated_autocorrelation_time(series, window=6.0):
    """τ_int = ½ + Σ_{t≥1} ρ(t), summed up to the first t ≥ window·τ_int
    (automatic windowing, as in Wolff 2004). `series` is one chain, or (chains, n): the
    autocorrelation function is then averaged over chains. Units: Monte
    Carlo sweeps (steps of the series)."""
    x = np.atleast_2d(np.asarray(series, dtype=float))
    x = x - x.mean(axis=1, keepdims=True)
    n = x.shape[1]
    f = np.fft.rfft(x, 2 * n, axis=1)
    acf = np.mean(np.fft.irfft(f * np.conj(f), axis=1)[:, :n], axis=0) / (n - np.arange(n))
    rho = acf / acf[0]
    tau = 0.5
    for t in range(1, n):
        tau += rho[t]
        if t >= window * tau:
            break
    return float(tau)


def binning_errors(series, levels=None):
    """Standard error of the mean from blocks of 2^k consecutive samples,
    k = 0 … levels−1 (k = 0 is the naive error, which assumes independent
    samples). `series` is one chain or (chains, n); blocks never straddle
    chains, and blocks from all chains are pooled. The error rises with k and
    plateaus at the true error ≈ σ√(2τ_int/N) once blocks outlast τ_int."""
    x = np.atleast_2d(np.asarray(series, dtype=float))
    if levels is None:
        levels = int(np.log2(x.shape[1])) - 5
    errs = []
    for _ in range(levels):
        errs.append(np.std(x, ddof=1) / np.sqrt(x.size))
        m = x.shape[1] // 2 * 2
        x = 0.5 * (x[:, :m:2] + x[:, 1:m:2])
    return np.array(errs)


# --- scalar φ⁴ and fermions on the lattice ---------------------------------------------
def phi4_lattice_action(phi, m2, lam):
    """Euclidean lattice action of a real scalar with λφ⁴/4! (a = 1, periodic):
    S = Σ_x [ ½ Σ_μ (φ(x+μ̂) − φ(x))² + ½ m² φ² + (λ/24) φ⁴ ], any dimension
    (the number of axes of phi). Dimensionless."""
    phi = np.asarray(phi, dtype=float)
    kin = sum(np.sum((np.roll(phi, -1, axis=ax) - phi) ** 2) for ax in range(phi.ndim))
    return float(0.5 * kin + np.sum(0.5 * m2 * phi**2 + lam / 24 * phi**4))


def naive_fermion_zero_modes(d, n=8):
    """Number of momenta in the Brillouin zone (n points per axis, n even) where
    the naive lattice Dirac operator γ_μ sin(p_μ)/a has zero 'momentum'
    Σ_μ sin² p_μ = 0: the 2^d fermion doublers."""
    p = 2 * np.pi * np.arange(n) / n
    grids = np.meshgrid(*([p] * d), indexing="ij")
    s2 = sum(np.sin(g) ** 2 for g in grids)
    return int(np.sum(s2 < 1e-20))


def wilson_doubler_masses(d, r=1.0, m=0.0):
    """Masses (lattice units) of the 2^d species of Wilson fermions at the
    corners of the Brillouin zone: m + 2r·n_π, n_π = number of momentum
    components equal to π. Returns {mass: multiplicity}, from enumerating the
    corners with the Wilson term (r/2) Σ_μ p̂_μ² = r Σ_μ (1 − cos p_μ)."""
    out = {}
    for corner in np.ndindex(*([2] * d)):
        p = np.pi * np.array(corner)
        mass = round(float(m + r * np.sum(1 - np.cos(p))), 12)
        out[mass] = out.get(mass, 0) + 1
    return dict(sorted(out.items()))
