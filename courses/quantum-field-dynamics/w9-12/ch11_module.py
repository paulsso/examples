# --- Chapter 11: Anomalies, instantons and topology --------------------------
#  π⁰ → γγ in natural units (masses in MeV, widths in eV); Standard-Model
#  anomaly sums in exact rational arithmetic; the double-well instanton in
#  model units ħ = m = 1; winding numbers of lattice U(1) fields (radians).
from fractions import Fraction

M_PI0_MEV = 134.9768              # neutral pion mass (PDG), MeV
F_PI_MEV = 92.1                   # pion decay constant, f_π = f_π⁺/√2 (PDG ≈ 130.2/√2), MeV
PI0_WIDTH_MEASURED_EV = 7.80      # Γ(π⁰ → γγ), PrimEx-II (2020): 7.80 ± 0.12 eV


def pi0_two_photon_width(n_c=3, f_pi=F_PI_MEV, m_pi=M_PI0_MEV, alpha=ALPHA):
    """Γ(π⁰ → γγ) in eV from the chiral anomaly:
    Γ = (α² m_π³ / 64π³ f_π²) · [n_c (Q_u² − Q_d²)]², and n_c(Q_u² − Q_d²) = n_c/3.
    f_π and m_π in MeV (f_π ≈ 92 MeV convention). Vectorized in n_c."""
    anomaly = np.asarray(n_c, dtype=float) * (Fraction(4, 9) - Fraction(1, 9)).__float__()
    width_mev = alpha**2 * m_pi**3 / (64 * np.pi**3 * f_pi**2) * anomaly**2
    return width_mev * 1e6


# One Standard-Model generation as left-handed Weyl fields:
# (name, SU(3) dimension, SU(2) dimension, hypercharge Y with Q = T₃ + Y).
SM_GENERATION = (
    ("Q", 3, 2, Fraction(1, 6)),
    ("u^c", 3, 1, Fraction(-2, 3)),
    ("d^c", 3, 1, Fraction(1, 3)),
    ("L", 1, 2, Fraction(-1, 2)),
    ("e^c", 1, 1, Fraction(1)),
)


def sm_anomaly_sums(fields=SM_GENERATION, n_c=3):
    """Gauge-anomaly coefficients of a set of left-handed Weyl fields, exact
    Fractions. Fields are (name, colour dim, SU(2) dim, Y); colour dim 3 is
    replaced by n_c. Returns a dict:
      'U1^3'      Σ Y³ (multiplicity-weighted)    'grav^2 U1'  Σ Y
      'SU3^2 U1'  Σ_coloured (SU(2) dim) Y         'SU2^2 U1'   Σ_doublets (colour dim) Y
      'SU3^3'     #triplets − #antitriplets (here: Q counts +, u^c, d^c count −)
      'SU2 Witten' number of SU(2) doublets (must be even)."""
    out = {k: Fraction(0) for k in ("U1^3", "grav^2 U1", "SU3^2 U1", "SU2^2 U1", "SU3^3")}
    doublets = 0
    for name, c, w, y in fields:
        c = n_c if c == 3 else c
        mult = c * w
        out["U1^3"] += mult * y**3
        out["grav^2 U1"] += mult * y
        if c > 1:
            out["SU3^2 U1"] += w * y
            out["SU3^3"] += w * (-1 if name.endswith("^c") else 1)
        if w == 2:
            out["SU2^2 U1"] += c * y
            doublets += c
    out["SU2 Witten"] = doublets
    return out


def double_well_parameters(action):
    """V(x) = λ(x² − a²)² with a = 1 (ħ = m = 1) chosen to have instanton
    action S₀: S₀ = (4√2/3)√λ a³ ⇒ λ = (3S₀/4√2)². Returns (λ, ω) with the
    well frequency ω = √(V''(a)) = √(8λ) a."""
    lam = (3 * action / (4 * np.sqrt(2))) ** 2
    return lam, np.sqrt(8 * lam)


def double_well_instanton(tau, lam, a=1.0):
    """The Euclidean instanton x(τ) = a tanh(ωτ/2), ω = √(8λ) a: the solution of
    ẍ = V'(x) running from −a at τ = −∞ to +a at τ = +∞ (ħ = m = 1)."""
    omega = np.sqrt(8 * lam) * a
    return a * np.tanh(omega * np.asarray(tau) / 2)


def double_well_instanton_action(lam, a=1.0):
    """S₀ = ∫ dτ ẋ² = ∫_{−a}^{a} √(2V) dx = (4√2/3)√λ a³ (ħ = m = 1)."""
    return 4 * np.sqrt(2) / 3 * np.sqrt(lam) * a**3


def double_well_splitting_instanton(lam, a=1.0, correction=False):
    """Dilute-instanton-gas tunnelling splitting E₁ − E₀ = 2ω √(6S₀/π) e^{−S₀}
    for V = λ(x² − a²)² (ħ = m = 1). With correction=True, multiplied by the
    two-loop factor (1 − 71/(72 S₀))."""
    omega = np.sqrt(8 * lam) * a
    s0 = double_well_instanton_action(lam, a)
    out = 2 * omega * np.sqrt(6 * s0 / np.pi) * np.exp(-s0)
    return out * (1 - 71 / (72 * s0)) if correction else out


def double_well_splitting_exact(lam, a=1.0, n=1600, half_width=3.0):
    """E₁ − E₀ of V = λ(x² − a²)² by diagonalizing the finite-difference
    Hamiltonian (core fd_hamiltonian, tridiagonal eigensolver, n points on [−w, w]·a, ħ = m = 1),
    with one Richardson step (h → h/2) to cancel the O(h²) error."""
    def gap(npts):
        x, h = grid(npts, 2 * half_width * a)
        ham = fd_hamiltonian(lam * (x**2 - a**2) ** 2, h)
        e = linalg.eigh_tridiagonal(np.diag(ham), np.diag(ham, 1), eigvals_only=True,
                                    select="i", select_range=(0, 1))
        return e[1] - e[0]
    coarse, fine = gap(n // 2), gap(n)
    return fine + (fine - coarse) / 3


def winding_number(phases):
    """Winding number (1/2π) Σ arg(e^{i(φ_{k+1} − φ_k)}) of a closed loop of U(1)
    phases φ_k (radians, the loop closing from the last to the first point).
    An integer for any input; equal to the continuum winding when the
    steps are smaller than π."""
    phi = np.asarray(phases, dtype=float)
    steps = np.angle(np.exp(1j * (np.roll(phi, -1) - phi)))
    return int(np.rint(np.sum(steps) / (2 * np.pi)))


def u1_plaquette_angles(theta):
    """Plaquette angles θ_p(x, y) = θ₁(x, y) + θ₂(x+1, y) − θ₁(x, y+1) − θ₂(x, y)
    of a 2D periodic U(1) lattice gauge field (link angles, radians) of shape
    (..., 2, L, L): θ[..., 0] along x (axis −2), θ[..., 1] along y (axis −1).
    Leading axes are a batch."""
    t1, t2 = theta[..., 0, :, :], theta[..., 1, :, :]
    return t1 + np.roll(t2, -1, axis=-2) - np.roll(t1, -1, axis=-1) - t2


def u1_topological_charge(theta):
    """Geometric topological charge Q = (1/2π) Σ_p arg(e^{iθ_p}) of a 2D periodic
    U(1) lattice gauge field (shape (..., 2, L, L)). On a torus the unwrapped
    θ_p sum to zero, so Q is an integer up to rounding; returned as float(s)."""
    q = np.sum(np.angle(np.exp(1j * u1_plaquette_angles(theta))), axis=(-2, -1)) / (2 * np.pi)
    return float(q) if np.ndim(q) == 0 else q


def u1_charge_q_field(L, q):
    """A smooth 2D U(1) lattice field on an L×L torus with topological charge q:
    uniform flux 2πq/L² per plaquette (a lattice 'instanton' in 2D),
    θ₂(x, y) = 2πq x/L² and θ₁(L−1, y) = −2πq y/L, other links zero."""
    theta = np.zeros((2, L, L))
    xs = np.arange(L)
    theta[1] = 2 * np.pi * q * xs[:, None] / L**2
    theta[0, L - 1, :] = -2 * np.pi * q * xs / L
    return theta
