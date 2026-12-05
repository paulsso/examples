# --- Chapter 12: relativistic quantum mechanics (Klein–Gordon and Dirac) ---
# Natural units ħ = c = 1 inside the Dirac matrices (energies and momenta in
# units of the mass when m = 1); hydrogen energies as fractions of mc².

MINKOWSKI_METRIC = np.diag([1.0, -1.0, -1.0, -1.0])


def dirac_gammas(representation="dirac"):
    """The four gamma matrices γ^0…γ^3 as an array of shape (4, 4, 4), in the
    Dirac (standard) representation, γ⁰ = diag(I, −I), γ^i = [[0, σ_i], [−σ_i, 0]],
    or the Weyl (chiral) representation, γ⁰ = [[0, I], [I, 0]], same γ^i."""
    z2 = np.zeros((2, 2), dtype=complex)
    gi = [np.block([[z2, s], [-s, z2]]) for s in PAULI]
    if representation == "dirac":
        g0 = np.block([[SIGMA_0, z2], [z2, -SIGMA_0]])
    elif representation == "weyl":
        g0 = np.block([[z2, SIGMA_0], [SIGMA_0, z2]])
    else:
        raise ValueError(representation)
    return np.array([g0] + gi)


def dirac_gamma5(gammas):
    """γ⁵ = i γ⁰γ¹γ²γ³."""
    return 1j * gammas[0] @ gammas[1] @ gammas[2] @ gammas[3]


def dirac_hamiltonian(p, m, potential=0.0):
    """4×4 Dirac Hamiltonian H = α·p + βm + V (ħ = c = 1, Dirac representation),
    α_i = γ⁰γ^i, β = γ⁰; p is a 3-vector."""
    g = dirac_gammas()
    return sum(p[i] * (g[0] @ g[i + 1]) for i in range(3)) + m * g[0] + potential * np.eye(4)


def dirac_hydrogen_energy(n, j, Z=1, binding=False):
    """Exact Dirac–Coulomb energy (including rest energy) as a fraction of mc²:
    E/mc² = [1 + (Zα/(n − δ))²]^{−1/2}, δ = j + ½ − √((j + ½)² − (Zα)²).
    With binding=True returns 1 − E/mc², computed without cancellation
    (log1p/expm1), for differences at the 10⁻¹⁵ level. nan once Zα > j + ½."""
    n, j = np.asarray(n, dtype=float), np.asarray(j, dtype=float)
    za = Z * ALPHA
    with np.errstate(invalid="ignore"):
        delta = za**2 / (j + 0.5 + np.sqrt((j + 0.5) ** 2 - za**2))
    b = -np.expm1(-0.5 * np.log1p((za / (n - delta)) ** 2))
    return b if binding else 1 - b


def klein_gordon_hydrogen_energy(n, l, Z=1, binding=False):
    """Exact Klein–Gordon (spin-0) Coulomb energy as a fraction of mc²:
    E/mc² = [1 + (Zα)²/(n − l − ½ + √((l + ½)² − (Zα)²))²]^{−1/2};
    binding=True returns 1 − E/mc² without cancellation."""
    n, l = np.asarray(n, dtype=float), np.asarray(l, dtype=float)
    za = Z * ALPHA
    with np.errstate(invalid="ignore"):
        nu = n - l - 0.5 + np.sqrt((l + 0.5) ** 2 - za**2)
    b = -np.expm1(-0.5 * np.log1p(za**2 / nu**2))
    return b if binding else 1 - b


def dirac_step_coefficients(energy, v0, m=1.0, branch="group"):
    """Reflection and transmission (R, T) of a spin-up Dirac plane wave of
    energy E (ħ = c = 1) incident along z on the step V = V₀ θ(z), by
    matching four-spinors at z = 0. The spinors are eigenvectors of the 4×4
    Dirac Hamiltonian (spin-up sector, components 0 and 2); the currents
    are ψ†α_zψ. In the Klein zone V₀ > E + m the transmitted momentum q is
    ambiguous: branch='group' picks the sign that makes the transmitted
    current positive, 'phase' takes q > 0. Returns R, T with R + T = 1."""
    az = dirac_gammas()[0] @ dirac_gammas()[3]
    sec = [0, 2]

    def spinor(pz, v):
        w, vec = linalg.eigh(dirac_hamiltonian([0, 0, pz], m, v)[np.ix_(sec, sec)])
        u = np.zeros(4, dtype=complex)
        u[sec] = vec[:, int(np.argmin(abs(w - energy)))]
        return u / u[0]

    def current(u):
        return float(np.real(np.vdot(u, az @ u)))

    k = np.sqrt(energy**2 - m**2)
    q2 = (energy - v0) ** 2 - m**2
    if q2 < 0:                                       # evanescent: total reflection
        return 1.0, 0.0
    q = np.sqrt(q2)
    u_in, u_ref = spinor(k, 0.0), spinor(-k, 0.0)
    u_tr = spinor(q, v0)
    if branch == "group" and current(u_tr) < 0:
        u_tr = spinor(-q, v0)
    a = np.array([[u_ref[0], -u_tr[0]], [u_ref[2], -u_tr[2]]])
    b, c = linalg.solve(a, -u_in[sec])
    j_in = current(u_in)
    return abs(b) ** 2 * abs(current(u_ref)) / j_in, abs(c) ** 2 * current(u_tr) / j_in


def dirac_landau_levels(m, qb, n_fock=80):
    """Positive eigenvalues (sorted, ħ = c = 1) of the Dirac Hamiltonian
    α_x π_x + α_y π_y + βm in a uniform field along z, with
    π_x = √(qB/2)(a + a†), π_y = i√(qB/2)(a† − a), [π_x, π_y] = i qB,
    on a Fock space truncated to n_fock levels. Each eigenvector lives on two
    adjacent Fock states; those that touch the top level are truncation
    artifacts and are dropped. Exact: √(m² + 2n qB), n = 0 once, n ≥ 1 twice."""
    a = np.diag(np.sqrt(np.arange(1, n_fock)), k=1).astype(complex)
    px = np.sqrt(qb / 2) * (a + dagger(a))
    py = 1j * np.sqrt(qb / 2) * (dagger(a) - a)
    g = dirac_gammas()
    h = np.kron(px, g[0] @ g[1]) + np.kron(py, g[0] @ g[2]) + m * np.kron(np.eye(n_fock), g[0])
    w, v = linalg.eigh(h)
    top = np.sum(np.abs(v[-4:, :]) ** 2, axis=0)          # weight on Fock level n_fock − 1
    keep = (w > 0) & (top < 0.5)
    return w[keep]


def zitterbewegung_velocity(p, m, times):
    """⟨α_z⟩(t) (velocity in units of c) for the spinor ψ(0) = (1, 0, 0, 0)
    with momentum p along z (ħ = c = 1), evolved with the 4×4 Dirac
    Hamiltonian through the core's evolve(). Vectorized over times."""
    h = dirac_hamiltonian([0, 0, p], m)
    az = dirac_gammas()[0] @ dirac_gammas()[3]
    psi0 = np.array([1, 0, 0, 0], dtype=complex)
    return np.array([np.real(expectation(az, evolve(h, psi0, t))) for t in np.atleast_1d(times)])
