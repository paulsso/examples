# --- Chapter 7: the Dirac field ---------------------------------------------
# Natural units ħ = c = 1, metric (+, −, −, −), Dirac representation unless
# stated. Spinors are normalized to ū u = 2m, v̄ v = −2m.


def dirac_gamma_matrices(representation="dirac"):
    """γ^μ, μ = 0…3, as an array of shape (4, 4, 4). 'dirac': γ⁰ = diag(1, −1)
    (2×2 blocks), γⁱ = [[0, σⁱ], [−σⁱ, 0]]. 'weyl' (chiral): γ⁰ = [[0, 1], [1, 0]],
    γⁱ = [[0, σⁱ], [−σⁱ, 0]]. Dimensionless."""
    zero, one = np.zeros((2, 2), complex), SIGMA_0
    if representation == "dirac":
        g0 = np.block([[one, zero], [zero, -one]])
    elif representation == "weyl":
        g0 = np.block([[zero, one], [one, zero]])
    else:
        raise ValueError(representation)
    gs = [np.block([[zero, s], [-s, zero]]) for s in PAULI]
    return np.array([g0] + gs)


def dirac_gamma5(representation="dirac"):
    """γ⁵ = iγ⁰γ¹γ²γ³ (Hermitian, squares to 1). Dimensionless."""
    g = dirac_gamma_matrices(representation)
    return 1j * g[0] @ g[1] @ g[2] @ g[3]


def feynman_slash(p, representation="dirac"):
    """p̸ = γ^μ p_μ = p⁰γ⁰ − p·γ for a four-vector p = (p⁰, p¹, p², p³)."""
    g = dirac_gamma_matrices(representation)
    p = np.asarray(p, dtype=complex)
    return p[0] * g[0] - p[1] * g[1] - p[2] * g[2] - p[3] * g[3]


def dirac_bar(psi):
    """Dirac adjoint ψ̄ = ψ†γ⁰ (Dirac representation) as a row vector."""
    return np.conj(psi) @ dirac_gamma_matrices("dirac")[0]


def dirac_spinor_u(p3, m, s):
    """Positive-energy spinor u(p, s), Dirac representation, s = 0 (spin up
    along z) or 1 (down): u = (√(E + m) χ_s, (σ·p) χ_s/√(E + m)). ū u = 2m.
    p3 is the 3-momentum (GeV); returns a complex 4-vector."""
    p3 = np.asarray(p3, dtype=float)
    e = np.sqrt(m * m + p3 @ p3)
    chi = np.eye(2, dtype=complex)[s]
    sp = p3[0] * SIGMA_X + p3[1] * SIGMA_Y + p3[2] * SIGMA_Z
    return np.concatenate([np.sqrt(e + m) * chi, sp @ chi / np.sqrt(e + m)])


def dirac_spinor_v(p3, m, s):
    """Negative-energy spinor v(p, s) = ((σ·p) η_s/√(E + m), √(E + m) η_s),
    Dirac representation, with η_s = (0, 1), (−1, 0) for s = 0, 1 so that
    v(p, s) = iγ²u(p, s)*. v̄ v = −2m."""
    p3 = np.asarray(p3, dtype=float)
    e = np.sqrt(m * m + p3 @ p3)
    eta = np.array([[0, 1], [-1, 0]], dtype=complex)[s]
    sp = p3[0] * SIGMA_X + p3[1] * SIGMA_Y + p3[2] * SIGMA_Z
    return np.concatenate([sp @ eta / np.sqrt(e + m), np.sqrt(e + m) * eta])


def dirac_spin_sum(p3, m, kind="u"):
    """Σ_s u ū (kind 'u') or Σ_s v v̄ (kind 'v') as a 4×4 matrix."""
    f = dirac_spinor_u if kind == "u" else dirac_spinor_v
    return sum(np.outer(f(p3, m, s), dirac_bar(f(p3, m, s))) for s in (0, 1))


def spinor_lorentz_generators(representation="dirac"):
    """S^{μν} = (i/4)[γ^μ, γ^ν], shape (4, 4, 4, 4)."""
    g = dirac_gamma_matrices(representation)
    return np.array([[0.25j * commutator(g[m], g[n]) for n in range(4)] for m in range(4)])


def spinor_transformation(omega, representation="dirac"):
    """S(Λ) = exp(−(i/2) ω_{μν} S^{μν}) for an antisymmetric 4×4 array ω_{μν}
    (lower indices). A boost of rapidity η along x has ω_{01} = −ω_{10} = η;
    a rotation by θ about z has ω_{12} = −ω_{21} = θ."""
    gen = spinor_lorentz_generators(representation)
    return linalg.expm(-0.5j * np.einsum("mn,mnab->ab", np.asarray(omega, float), gen))


def vector_transformation(omega):
    """The vector representation Λ = exp(ω^μ_ν) for the same ω_{μν}: Λ^μ_ν,
    with ω^μ_ν = g^{μρ} ω_{ρν}."""
    return linalg.expm(np.diag([1.0, -1.0, -1.0, -1.0]) @ np.asarray(omega, float))


def jordan_wigner_annihilators(n_modes):
    """Fermionic annihilation operators c_j (j = 0 … n−1) on the 2ⁿ-dimensional
    Fock space, built by the Jordan–Wigner construction
    c_j = Z ⊗ … ⊗ Z ⊗ a ⊗ 1 ⊗ … ⊗ 1, a = |0⟩⟨1|. They satisfy {c_i, c_j†} = δ_ij."""
    a = np.array([[0, 1], [0, 0]], dtype=complex)
    ident = np.eye(2, dtype=complex)
    return [kron(*([SIGMA_Z] * j + [a] + [ident] * (n_modes - j - 1))) for j in range(n_modes)]


def lattice_dirac_fock_hamiltonian(momenta, m):
    """Second-quantized free Dirac Hamiltonian in 1 + 1 dimensions,
    H = Σ_k Σ_ab c†_{k a} h(k)_{ab} c_{k b} with h(k) = k σ_x + m σ_z (α = σ_x,
    β = σ_z), for the listed momenta, built with Jordan–Wigner fermions.
    Returns (H, number operator N, single-particle energies). Natural units."""
    momenta = list(momenta)
    c = jordan_wigner_annihilators(2 * len(momenta))
    dim = c[0].shape[0]
    ham = np.zeros((dim, dim), complex)
    single = []
    for i, k in enumerate(momenta):
        h = k * SIGMA_X + m * SIGMA_Z
        single.extend(np.linalg.eigvalsh(h))
        for a in range(2):
            for b in range(2):
                if h[a, b] != 0:
                    ham += h[a, b] * dagger(c[2 * i + a]) @ c[2 * i + b]
    number = sum(dagger(cj) @ cj for cj in c)
    return ham, number, np.sort(np.array(single))
