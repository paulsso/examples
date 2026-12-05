# --- Chapter 9: atomic structure (fine structure, Zeeman, Stark, hyperfine) ---
from scipy import special, integrate

MC2_EV = M_E * C_LIGHT**2 / EV                     # electron rest energy, eV
RYDBERG_EV = 0.5 * ALPHA**2 * MC2_EV               # infinite-mass Rydberg energy, eV
MU_B_EV_PER_T = sc.physical_constants["Bohr magneton in eV/T"][0]
G_PROTON = sc.physical_constants["proton g factor"][0]
A_ELECTRON = sc.physical_constants["electron mag. mom. anomaly"][0]


def fine_structure_terms(n, l, j, Z=1):
    """The three α² corrections to the Bohr level n of a hydrogen-like ion,
    returned as (relativistic kinetic, spin–orbit, Darwin) in eV, each as a
    first-order expectation value in |n l j⟩ (infinite nuclear mass)."""
    en = -Z**2 * RYDBERG_EV / n**2
    unit = en**2 / MC2_EV                          # E_n²/(mc²)
    rel = -0.5 * unit * (4 * n / (l + 0.5) - 3)
    if l == 0:
        so, darwin = 0.0, 2 * n * unit
    else:
        so = unit * n * (j * (j + 1) - l * (l + 1) - 0.75) / (l * (l + 0.5) * (l + 1))
        darwin = 0.0
    return rel, so, darwin


def fine_structure_energy(n, j, Z=1):
    """E_nj = E_n [1 + (Zα/n)² (n/(j+½) − ¾)] in eV, measured from the
    ionization threshold (infinite nuclear mass). Vectorized over n, j."""
    n = np.asarray(n, dtype=float)
    j = np.asarray(j, dtype=float)
    en = -Z**2 * RYDBERG_EV / n**2
    return en * (1 + (Z * ALPHA / n) ** 2 * (n / (j + 0.5) - 0.75))


def _ch09_jmats(j):
    """(Jx, Jy, Jz) for angular momentum j, basis m = j, j−1, …, −j; units ħ."""
    m = j - np.arange(int(round(2 * j)) + 1)
    jp = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), k=1).astype(complex)
    return (jp + jp.T) / 2, (jp - jp.T) / 2j, np.diag(m).astype(complex)


def lsj_operators(l, s=0.5):
    """L = (Lx, Ly, Lz) and S = (Sx, Sy, Sz) on the product space of orbital
    l and spin s, basis |m_l⟩⊗|m_s⟩ with m descending; units ħ."""
    lm, sm = _ch09_jmats(l), _ch09_jmats(s)
    il, is_ = np.eye(int(2 * l + 1)), np.eye(int(round(2 * s + 1)))
    return tuple(np.kron(a, is_) for a in lm), tuple(np.kron(il, a) for a in sm)


def zeeman_hamiltonian(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0):
    """H = ξ L·S + μ_B B (L_z + g_s S_z) on one n l manifold, in eV, for a
    field B (tesla) along z and spin–orbit constant ξ (eV)."""
    lv, sv = lsj_operators(l, s)
    ls = sum(a @ b for a, b in zip(lv, sv))
    return xi_ev * ls + MU_B_EV_PER_T * b_tesla * (lv[2] + g_s * sv[2])


def zeeman_levels(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0):
    """Sorted eigenvalues (eV) of zeeman_hamiltonian; b_tesla may be an array,
    giving shape (len(B), (2l+1)(2s+1))."""
    b = np.atleast_1d(np.asarray(b_tesla, dtype=float))
    out = np.array([linalg.eigvalsh(zeeman_hamiltonian(x, xi_ev, l, s, g_s)) for x in b])
    return out if np.ndim(b_tesla) else out[0]


def zeeman_slopes(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0):
    """dE/dB of each level in units of μ_B (dimensionless), by the
    Hellmann–Feynman theorem ⟨L_z + g_s S_z⟩, sorted by energy at field B."""
    lv, sv = lsj_operators(l, s)
    w, v = linalg.eigh(zeeman_hamiltonian(b_tesla, xi_ev, l, s, g_s))
    mu = lv[2] + g_s * sv[2]
    return np.real(np.einsum("ik,ij,jk->k", v.conj(), mu, v))


def zeeman_weak_field_shift(l, s, j, mj, b_tesla, g_s=2.0):
    """Anomalous-Zeeman shift g_J μ_B B m_j in eV, with the Landé factor
    g_J = [J(J+1)(1 + g_s) + (L(L+1) − S(S+1))(1 − g_s)] / (2J(J+1))."""
    jj, ll, ss = j * (j + 1), l * (l + 1), s * (s + 1)
    g = (jj * (1 + g_s) + (ll - ss) * (1 - g_s)) / (2 * jj)
    return g * MU_B_EV_PER_T * np.asarray(b_tesla) * mj


def hydrogen_z_matrix_element(n1, l1, n2, l2, Z=1):
    """⟨n1 l1 m=0| z |n2 l2 m=0⟩ in units of a₀, for l2 = l1 ± 1: the radial
    integral by quadrature times the angular factor ⟨l 0|cos θ|l+1 0⟩ =
    (l+1)/√((2l+1)(2l+3))."""
    if abs(l1 - l2) != 1:
        return 0.0
    lo = min(l1, l2)
    ang = (lo + 1) / np.sqrt((2 * lo + 1) * (2 * lo + 3))
    return ang * radial_dipole_integral(n1, l1, n2, l2, z=Z)     # Chapter 4


def polarizability_1s_pseudospectrum(n_grid=2000, r_max=30.0):
    """Static dipole polarizability of hydrogen 1s (atomic units a₀³, i.e.
    4πε₀a₀³) as the second-order sum α = 2 Σ_k |⟨1s|z|k⟩|²/(E_k − E_1s) over
    the l = 1 eigenstates of a finite-difference radial Hamiltonian in a box
    [0, r_max]: bound states plus a discretized continuum.
    Returns (alpha, energies E_k, contributions) in hartree units."""
    r, h = grid(n_grid, r_max, centered=False)
    e0, u0 = linalg.eigh_tridiagonal(1 / h**2 - 1 / r, -0.5 / h**2 * np.ones(n_grid - 1),
                                     select="i", select_range=(0, 0))
    e1, u1 = linalg.eigh_tridiagonal(1 / h**2 - 1 / r + 1 / r**2, -0.5 / h**2 * np.ones(n_grid - 1))
    radial = (u0[:, 0] * r) @ u1                      # ∫ u_1s r u_k dr (grid-normalized)
    contrib = 2 * (radial**2 / 3) / (e1 - e0[0])      # angular factor |⟨00|cosθ|10⟩|² = 1/3
    return float(contrib.sum()), e1, contrib


def hydrogen_hyperfine_frequency(n=1, reduced_mass=True, anomaly=True):
    """Ground-state-type (s-state) hyperfine splitting of hydrogen in Hz:
    ΔE = (4/3) g_p (m_e/m_p) α⁴ m_e c² / n³, optionally times the reduced-mass
    factor (1 + m_e/m_p)⁻³ and the electron moment (1 + a_e)."""
    de = 4 / 3 * G_PROTON * (M_E / M_P) * ALPHA**4 * MC2_EV / n**3
    if reduced_mass:
        de /= (1 + M_E / M_P) ** 3
    if anomaly:
        de *= 1 + A_ELECTRON
    return de * EV / H_PLANCK


def lamb_shift_s_leading(n, bethe_log):
    """Leading-order (Bethe-type) QED shift of the hydrogen nS level in Hz:
    (4α⁵mc²/(3πn³)) [ln(α⁻²) − ln(k₀/Ry) + 19/30], self-energy plus vacuum
    polarization. bethe_log = ln(k₀/Ry) (2.811769893 for 2S)."""
    de = 4 * ALPHA**5 * MC2_EV / (3 * np.pi * n**3) * (np.log(ALPHA**-2) - bethe_log + 19 / 30)
    return de * EV / H_PLANCK
