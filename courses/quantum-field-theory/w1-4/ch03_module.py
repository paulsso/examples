# --- Chapter 3: the quantized chain, Fock space and the Casimir energy --------
# Natural units ħ = c = 1; lattice quantities in units of the spacing a, or
# with the length L of the box set to 1, as each docstring says.


def chain_zero_point_energy(stiffness):
    """Ground-state energy E₀ = ½ Σ_k ω_k of the quantized chain φ̈ = −Kφ,
    from the normal-mode frequencies ω_k = √(eigenvalues of K). Units of 1/length."""
    return 0.5 * float(np.sum(np.sqrt(linalg.eigvalsh(stiffness))))


def chain_fock_hamiltonian(stiffness, nmax):
    """H = Σ_j ½π_j² + ½ Σ_ij K_ij φ_i φ_j for a chain of n unit-mass oscillators,
    written in the truncated Fock basis of the uncoupled sites (nmax levels each):
    φ_j = (b_j + b_j†)/√(2Ω_j), π_j = i√(Ω_j/2)(b_j† − b_j), Ω_j = √K_jj.
    Returns a dense real symmetric (nmax^n)² matrix (ħ = 1)."""
    k = np.asarray(stiffness, dtype=float)
    n = k.shape[0]
    om = np.sqrt(np.diag(k))
    b = np.diag(np.sqrt(np.arange(1.0, nmax)), 1)
    num = np.diag(np.arange(nmax, dtype=float))
    x = b + b.T                                   # √(2Ω) φ on one site
    eye = np.eye(nmax)

    def site(op, j):
        return kron(*[op if i == j else eye for i in range(n)]).real

    h = sum(om[j] * site(num + 0.5 * eye, j) for j in range(n))   # diagonal terms are exact
    for i in range(n):
        for j in range(i + 1, n):
            ops = [eye] * n
            ops[i], ops[j] = x, x
            h = h + k[i, j] * kron(*ops).real / (2.0 * np.sqrt(om[i] * om[j]))
    return h


def casimir_lattice_energy(n, a=1.0):
    """Zero-point energy of the massless chain with n interior sites and fixed
    ends, L = (n + 1)a, by diagonalizing K. Natural units, energy in 1/a."""
    return chain_zero_point_energy(lattice_kg_stiffness(n, a, 0.0, periodic=False))


def casimir_lattice_closed_form(n, a=1.0):
    """Closed form of the same sum, ½Σ_j (2/a) sin(jπ/(2(n+1))) = (1/(2a))[cot(πa/(4L)) − 1]."""
    length = (n + 1) * a
    return (1.0 / np.tan(np.pi * a / (4.0 * length)) - 1.0) / (2.0 * a)


def casimir_cutoff_energy(length, eps):
    """E(L, ε) = ½ Σ_n ω_n e^{−εω_n}, ω_n = nπ/L: the regulated zero-point energy of a
    massless field between Dirichlet points a distance L apart (natural units),
    summed term by term until the terms are below 10⁻²⁶ of the first."""
    t = eps * np.pi / length
    n = np.arange(1, int(60.0 / t) + 2, dtype=float)
    return float(0.5 * np.pi / length * np.sum(n * np.exp(-n * t)))


def casimir_cutoff_finite_part(length, eps):
    """E(L, ε) minus its divergent bulk term L/(2πε²); tends to −π/(24L) as ε → 0."""
    return casimir_cutoff_energy(length, eps) - length / (2.0 * np.pi * eps**2)
