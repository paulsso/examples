# --- Chapter 9: Gauge theories, ghosts and BRST -------------------------------
#  Lie-algebra data of SU(N) (dimensionless), and a two-variable model of
#  gauge fixing with Faddeev–Popov determinants and Gribov copies.
from scipy import integrate


def gell_mann_matrices():
    """The eight Gell-Mann matrices λ¹…λ⁸ of SU(3), shape (8, 3, 3), in the
    standard order, normalized Tr(λᵃλᵇ) = 2δᵃᵇ. Dimensionless."""
    lam = np.zeros((8, 3, 3), dtype=complex)
    lam[0][0, 1] = lam[0][1, 0] = 1
    lam[1][0, 1], lam[1][1, 0] = -1j, 1j
    lam[2][0, 0], lam[2][1, 1] = 1, -1
    lam[3][0, 2] = lam[3][2, 0] = 1
    lam[4][0, 2], lam[4][2, 0] = -1j, 1j
    lam[5][1, 2] = lam[5][2, 1] = 1
    lam[6][1, 2], lam[6][2, 1] = -1j, 1j
    lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
    return lam


def sun_generators(n):
    """Generators Tᵃ (a = 1…N²−1) of the fundamental representation of SU(N),
    shape (N²−1, N, N): the generalized Gell-Mann matrices divided by 2, so
    Tr(TᵃTᵇ) = ½δᵃᵇ. For N = 2 they are σ/2. Order: for each pair j < k the
    symmetric then the antisymmetric matrix, then the N−1 diagonal ones.
    Dimensionless."""
    gens = []
    for j in range(n):
        for k in range(j + 1, n):
            s = np.zeros((n, n), dtype=complex)
            s[j, k] = s[k, j] = 1
            a = np.zeros((n, n), dtype=complex)
            a[j, k], a[k, j] = -1j, 1j
            gens += [s / 2, a / 2]
    for l in range(1, n):
        d = np.zeros(n)
        d[:l] = 1
        d[l] = -l
        gens.append(np.diag(d).astype(complex) / np.sqrt(2 * l * (l + 1)))
    return np.array(gens)


def structure_constants(generators):
    """Structure constants f^{abc} from [Tᵃ, Tᵇ] = i f^{abc} Tᶜ, for generators
    normalized Tr(TᵃTᵇ) = ½δᵃᵇ: f^{abc} = −2i Tr([Tᵃ, Tᵇ] Tᶜ). Returns a
    real array of shape (n, n, n). Dimensionless."""
    t = np.asarray(generators)
    comm = np.einsum("aij,bjk->abik", t, t) - np.einsum("bij,ajk->abik", t, t)
    f = -2j * np.einsum("abij,cji->abc", comm, t)
    return f.real


def jacobi_violation(f):
    """max |f^{abe}f^{ecd} + f^{bce}f^{ead} + f^{cae}f^{ebd}| over all a, b, c, d:
    zero (to rounding) when f are the structure constants of a Lie algebra."""
    j = (np.einsum("abe,ecd->abcd", f, f) + np.einsum("bce,ead->abcd", f, f)
         + np.einsum("cae,ebd->abcd", f, f))
    return float(np.max(np.abs(j)))


def adjoint_generators(f):
    """Adjoint-representation generators (T_A^a)_{bc} = −i f^{abc}, shape (n, n, n)."""
    return -1j * np.asarray(f, dtype=complex)


def quadratic_casimir(generators):
    """The quadratic Casimir C_R of an irreducible representation: Σ_a TᵃTᵃ = C_R·1.
    Returns the scalar C_R (the mean of the diagonal of Σ TᵃTᵃ). Dimensionless."""
    t = np.asarray(generators)
    c = np.einsum("aij,ajk->ik", t, t)
    return float(np.real(np.trace(c)) / c.shape[0])


def dynkin_index(generators):
    """The index T_R of a representation: Tr(TᵃTᵇ) = T_R δᵃᵇ (from a = b = 1)."""
    t = np.asarray(generators)
    return float(np.real(np.trace(t[0] @ t[0])))


def gauge_orbit_model_action(r):
    """Gauge-invariant action of the two-variable gauge model: S = (r² − 1)²,
    with r = |x| for x ∈ ℝ². The 'gauge group' is SO(2) rotating x. Dimensionless."""
    return (np.asarray(r, dtype=float) ** 2 - 1.0) ** 2


def gauge_orbit_partition_function():
    """Z = ∫ d²x e^{−S(|x|)} for the gauge model, by direct 2D quadrature over
    the square [−3, 3]² (e^{−S} is below 1e-27 outside it). No gauge fixing."""
    val, _ = integrate.dblquad(
        lambda y, x: np.exp(-gauge_orbit_model_action(np.hypot(x, y))),
        -3, 3, -3, 3, epsabs=1e-12, epsrel=1e-12)
    return val


def gauge_fixed_partition_function(mode):
    """Z for the gauge model with gauge condition G(x) = x₂ = 0 inserted via
    Faddeev–Popov: (gauge volume 2π) × ∫ dx₁ Δ(x₁) e^{−S(|x₁|)}.

    mode = "naive":  Δ = |∂G/∂θ| = |x₁| at every zero of G — counts both
                      Gribov copies (x₁ = ±r) of each orbit;
    mode = "copies": Δ = |x₁|/2, the true determinant (1/Δ = Σ over the two
                      copies of 1/|∂G/∂θ|);
    mode = "signed": Δ = x₁, the signed determinant that a ghost (Grassmann)
                      integral produces — the copies cancel.
    """
    weight = {"naive": lambda x: abs(x), "copies": lambda x: abs(x) / 2,
              "signed": lambda x: x}[mode]
    val, _ = integrate.quad(lambda x: weight(x) * np.exp(-gauge_orbit_model_action(abs(x))),
                            -3, 3, points=[0.0], epsabs=1e-13, epsrel=1e-12)
    return 2 * np.pi * val
