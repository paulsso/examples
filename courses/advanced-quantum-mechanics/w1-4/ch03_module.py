# --- Chapter 3: Clebsch–Gordan coefficients, 3j symbols, Landé g --------------
# Angular momenta in units of ħ; j and m may be half-integers (floats such as
# 0.5 or 1.5). Product basis |j1 m1⟩|j2 m2⟩ ordered m1 = j1…−j1 (slow index),
# m2 = j2…−j2 (fast index), the order of kron.
from functools import lru_cache


def _half_int_key(*js):
    return tuple(int(round(2 * j)) for j in js)


@lru_cache(maxsize=None)
def _coupled_basis_cached(tj1, tj2):
    j1, j2 = tj1 / 2, tj2 / 2
    a = angular_momentum_matrices(j1)
    b = angular_momentum_matrices(j2)
    d1, d2 = a[0].shape[0], b[0].shape[0]
    jt = [kron(x, np.eye(d2)) + kron(np.eye(d1), y) for x, y in zip(a, b)]
    j2op = sum(x @ x for x in jt)
    jminus = jt[0] - 1j * jt[1]
    mtot = np.real(np.diag(jt[2]))
    m1 = np.repeat(j1 - np.arange(d1), d2)
    cols, labels = [], []
    big_j = j1 + j2
    while big_j >= abs(j1 - j2) - 1e-9:
        idx = np.flatnonzero(np.abs(mtot - big_j) < 1e-9)
        w, v = linalg.eigh(j2op[np.ix_(idx, idx)])
        k = np.argmin(np.abs(w - big_j * (big_j + 1)))
        top = np.zeros(d1 * d2, dtype=complex)
        top[idx] = v[:, k]
        lead = idx[np.argmax(m1[idx])]          # the component with the largest m1
        top *= np.conj(top[lead]) / abs(top[lead])   # Condon–Shortley: ⟨j1 j1; j2 J−j1|J J⟩ > 0
        state, m = top, big_j
        while m >= -big_j - 1e-9:
            cols.append(state)
            labels.append((big_j, m))
            if m - 1 >= -big_j - 1e-9:
                state = jminus @ state / np.sqrt(big_j * (big_j + 1) - m * (m - 1))
            m -= 1
        big_j -= 1
    c = np.real(np.array(cols).T)
    return c, tuple(labels)


def coupled_basis(j1, j2):
    """Clebsch–Gordan matrix C for j1 ⊗ j2: column k is the coupled state
    |J M⟩ = labels[k] written in the product basis (real, Condon–Shortley
    phases). Built by diagonalizing J² in each top-M subspace and lowering
    with J₋. Returns (C, labels) with labels ordered J = j1+j2 … |j1−j2|,
    M = J … −J."""
    c, labels = _coupled_basis_cached(*_half_int_key(j1, j2))
    return c.copy(), list(labels)


def clebsch_gordan(j1, m1, j2, m2, big_j, big_m):
    """⟨j1 m1; j2 m2 | J M⟩ in the Condon–Shortley convention (dimensionless)."""
    if abs(m1 + m2 - big_m) > 1e-9 or not (abs(j1 - j2) - 1e-9 <= big_j <= j1 + j2 + 1e-9):
        return 0.0
    if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(big_m) > big_j + 1e-9:
        return 0.0
    c, labels = _coupled_basis_cached(*_half_int_key(j1, j2))
    col = next(k for k, (jj, mm) in enumerate(labels) if abs(jj - big_j) < 1e-9 and abs(mm - big_m) < 1e-9)
    row = int(round(j1 - m1)) * int(round(2 * j2 + 1)) + int(round(j2 - m2))
    return float(c[row, col])


def wigner_3j(j1, j2, j3, m1, m2, m3):
    """Wigner 3j symbol (j1 j2 j3; m1 m2 m3)
    = (−1)^(j1−j2−m3) ⟨j1 m1; j2 m2 | j3 −m3⟩ / √(2 j3 + 1)."""
    phase = (-1) ** int(round(j1 - j2 - m3))
    return phase * clebsch_gordan(j1, m1, j2, m2, j3, -m3) / np.sqrt(2 * j3 + 1)


def spherical_components(vx, vy, vz):
    """Spherical components {+1: −(V_x + iV_y)/√2, 0: V_z, −1: (V_x − iV_y)/√2}
    of a vector operator given as three matrices."""
    return {1: -(vx + 1j * vy) / np.sqrt(2), 0: vz, -1: (vx - 1j * vy) / np.sqrt(2)}


def lande_g_factor(big_j, l, s, g_s=2.0):
    """Landé g_J of an LS-coupled level (g_L = 1, electron spin g-factor g_s):
    g_J = [J(J+1) + L(L+1) − S(S+1)]/[2J(J+1)] + g_s [J(J+1) − L(L+1) + S(S+1)]/[2J(J+1)].
    With g_s = 2 this is 1 + [J(J+1) + S(S+1) − L(L+1)]/[2J(J+1)]."""
    jj, ll, ss = big_j * (big_j + 1), l * (l + 1), s * (s + 1)
    return (jj + ll - ss) / (2 * jj) + g_s * (jj - ll + ss) / (2 * jj)


def bohr_magneton_frequency():
    """μ_B/h = eħ/(2 m_e h) in Hz per tesla (≈ 13.996 GHz/T)."""
    return E_CHARGE * HBAR / (2 * M_E) / H_PLANCK
