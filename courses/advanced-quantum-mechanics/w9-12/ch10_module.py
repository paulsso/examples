# --- Chapter 10: open quantum systems (Kraus maps, Lindblad, decoherence) ---
# Qubit convention here: |0⟩ = ground, |1⟩ = excited, σ₋ = |0⟩⟨1|. Units ħ = 1;
# rates and times in any consistent unit (e.g. Γ = 1).

SIGMA_MINUS = np.array([[0, 1], [0, 0]], dtype=complex)   # |0⟩⟨1|, lowers |1⟩ → |0⟩


def apply_kraus(rho, kraus_ops):
    """Φ(ρ) = Σ_k K_k ρ K_k†."""
    return sum(k @ rho @ dagger(k) for k in kraus_ops)


def kraus_amplitude_damping(p):
    """Kraus operators of amplitude damping with decay probability p:
    K₀ = |0⟩⟨0| + √(1−p)|1⟩⟨1|, K₁ = √p |0⟩⟨1|."""
    return [np.array([[1, 0], [0, np.sqrt(1 - p)]], dtype=complex),
            np.sqrt(p) * SIGMA_MINUS]


def kraus_from_unitary(u, env_state, d_sys, d_env):
    """Kraus operators K_k = ⟨k|_E U |e⟩_E of the channel ρ ↦ Tr_E[U(ρ⊗|e⟩⟨e|)U†],
    for U on system ⊗ environment (system first). Returns a list of d_env
    matrices of size d_sys × d_sys."""
    u4 = np.asarray(u).reshape(d_sys, d_env, d_sys, d_env)
    e = np.asarray(env_state)
    return [np.tensordot(u4[:, k, :, :], e, axes=([2], [0])) for k in range(d_env)]


def choi_matrix(channel, d):
    """Choi matrix J = Σ_ij |i⟩⟨j| ⊗ Φ(|i⟩⟨j|) of a linear map Φ on d×d
    matrices (a callable). Φ is completely positive iff J ≥ 0."""
    j = np.zeros((d * d, d * d), dtype=complex)
    for a in range(d):
        for b in range(d):
            e = np.zeros((d, d), dtype=complex)
            e[a, b] = 1
            j += np.kron(e, channel(e))
    return j


def lindblad_superoperator(hamiltonian, jump_ops, rates=None):
    """Matrix 𝓛 with vec(dρ/dt) = 𝓛 vec(ρ) for
    dρ/dt = −i[H, ρ] + Σ_k γ_k (L_k ρ L_k† − ½{L_k†L_k, ρ}),  ħ = 1,
    using row-major vec (ρ.reshape(-1)), so vec(AρB) = (A ⊗ Bᵀ) vec(ρ).
    rates default to 1; a negative rate gives a non-Lindblad generator."""
    h = np.asarray(hamiltonian, dtype=complex)
    d = h.shape[0]
    eye = np.eye(d)
    sup = -1j * (np.kron(h, eye) - np.kron(eye, h.T))
    rates = np.ones(len(jump_ops)) if rates is None else rates
    for g, l in zip(rates, jump_ops):
        l = np.asarray(l, dtype=complex)
        ll = dagger(l) @ l
        sup += g * (np.kron(l, l.conj()) - 0.5 * np.kron(ll, eye) - 0.5 * np.kron(eye, ll.T))
    return sup


def lindblad_rhs(rho, hamiltonian, jump_ops, rates=None):
    """dρ/dt of the master equation (ħ = 1), evaluated directly on matrices."""
    rates = np.ones(len(jump_ops)) if rates is None else rates
    out = -1j * commutator(hamiltonian, rho)
    for g, l in zip(rates, jump_ops):
        out = out + g * (l @ rho @ dagger(l) - 0.5 * anticommutator(dagger(l) @ l, rho))
    return out


def lindblad_propagator(hamiltonian, jump_ops, t, rates=None):
    """The superoperator exp(𝓛t) (row-major vec): ρ(t) = (P @ ρ(0).reshape(-1)).reshape(d, d).
    One matrix exponential serves every initial state."""
    return linalg.expm(lindblad_superoperator(hamiltonian, jump_ops, rates) * t)


def lindblad_evolve(rho0, hamiltonian, jump_ops, times, rates=None):
    """ρ(t) at each of the given increasing times (from t = 0), through the
    exact propagator exp(𝓛 Δt) of the superoperator. Returns (len(times), d, d)."""
    sup = lindblad_superoperator(hamiltonian, jump_ops, rates)
    d = np.asarray(rho0).shape[0]
    v = np.asarray(rho0, dtype=complex).reshape(-1)
    out, t_prev, dt_prev, prop = [], 0.0, None, None
    for t in times:
        dt = t - t_prev
        if dt_prev is None or not np.isclose(dt, dt_prev, rtol=1e-12, atol=1e-15):
            prop, dt_prev = linalg.expm(sup * dt), dt
        v = prop @ v
        out.append(v.reshape(d, d))
        t_prev = t
    return np.array(out)


def lindblad_steady_state(hamiltonian, jump_ops, rates=None):
    """The stationary ρ with 𝓛 vec(ρ) = 0 and Tr ρ = 1 (least squares)."""
    sup = lindblad_superoperator(hamiltonian, jump_ops, rates)
    d = np.asarray(hamiltonian).shape[0]
    a = np.vstack([sup, np.eye(d).reshape(1, -1)])
    b = np.zeros(d * d + 1, dtype=complex)
    b[-1] = 1
    v = linalg.lstsq(a, b)[0]
    rho = v.reshape(d, d)
    return (rho + dagger(rho)) / 2


def driven_two_level_ops(rabi, detuning, gamma, gamma_phi=0.0):
    """(H, jump_ops) of the optical Bloch equations in the rotating frame
    (ħ = 1): H = −Δ|1⟩⟨1| + (Ω/2)σ_x, L₁ = √Γ σ₋, L₂ = √(γ_φ/2) σ_z.
    Frequencies in units of Γ or any common unit."""
    h = -detuning * np.diag([0, 1]).astype(complex) + 0.5 * rabi * SIGMA_X
    jumps = [np.sqrt(gamma) * SIGMA_MINUS]
    if gamma_phi:
        jumps.append(np.sqrt(gamma_phi / 2) * SIGMA_Z)
    return h, jumps


def cavity_annihilation(n_max):
    """Annihilation operator a on the Fock space truncated to n = 0 … n_max−1."""
    return np.diag(np.sqrt(np.arange(1, n_max)), k=1).astype(complex)


def cavity_coherent_state(alpha, n_max):
    """Coherent state |α⟩ in the truncated Fock basis, renormalized."""
    from scipy.special import gammaln
    n = np.arange(n_max)
    c = np.exp(-abs(alpha) ** 2 / 2 - 0.5 * gammaln(n + 1)) * np.power(complex(alpha), n)
    return c / np.linalg.norm(c)


def cat_coherence(rho, alpha_t):
    """Coherence factor c of ρ ∝ |β⟩⟨β| + |−β⟩⟨−β| + c(|β⟩⟨−β| + h.c.),
    β = alpha_t real, from the photon-number parity R = Tr(ρP)/Tr ρ:
    c = (R − e)/(1 − R e), e = exp(−2β²)."""
    parity = np.diag((-1.0) ** np.arange(rho.shape[0]))
    r = np.real(np.trace(rho @ parity) / np.trace(rho))
    e = np.exp(-2 * alpha_t**2)
    return (r - e) / (1 - r * e)


def zeno_survival(n_measurements, total_angle=np.pi):
    """Probability of still finding |0⟩ after a Rabi rotation by total_angle
    about x, interrupted by n projective measurements onto {|0⟩, |1⟩}:
    simulated as n steps of rotation by total_angle/n followed by projection."""
    step = linalg.expm(-0.5j * total_angle / n_measurements * SIGMA_X)
    proj = np.diag([1.0, 0.0]).astype(complex)
    psi = np.array([1.0, 0.0], dtype=complex)
    for _ in range(n_measurements):
        psi = proj @ (step @ psi)
    return float(np.vdot(psi, psi).real)
