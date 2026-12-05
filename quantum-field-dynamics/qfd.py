"""qfd.py — the shared code of the Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group course.

The chapter notebooks (notebooks/chNN-*.ipynb) import this module, and
theory_examples.py checks every number THEORY.md quotes through it.
Units: SI where constants appear; model units (ħ = m = 1, or natural
units) inside the calculations, as each function's docstring says.
"""

# ============================================================================
#  Shared core: constants, grids, Hamiltonians, time evolution, spins.
#  Chapter functions follow below, one block per chapter.
# ============================================================================

import numpy as np
from scipy import constants as sc
from scipy import linalg

# --- Physical constants (CODATA 2022, via scipy.constants) ------------------
HBAR = sc.hbar                 # J s
H_PLANCK = sc.h                # J s
C_LIGHT = sc.c                 # m/s
K_B = sc.k                     # J/K
E_CHARGE = sc.e                # C
M_E = sc.m_e                   # kg
M_P = sc.m_p                   # kg
ALPHA = sc.fine_structure      # ≈ 1/137.036
EV = sc.eV                     # J per eV
A0 = sc.physical_constants["Bohr radius"][0]                  # m
HARTREE_EV = sc.physical_constants["Hartree energy in eV"][0]  # ≈ 27.211 eV
HBARC_MEV_FM = sc.hbar * sc.c / (1e6 * sc.eV) * 1e15          # ≈ 197.327 MeV fm


# --- Grids and Hamiltonians (units ħ = m = 1 unless stated) ------------------
def grid(n, length, centered=True):
    """n equally spaced interior points of a box of the given length.
    Returns (x, h). With centered=True the box is [-L/2, L/2]."""
    h = length / (n + 1)
    x = h * np.arange(1, n + 1) - (length / 2 if centered else 0.0)
    return x, h


def fd_hamiltonian(potential, h, mass=1.0, hbar=1.0):
    """Second-order finite-difference H = -ħ²/(2m) d²/dx² + V on a uniform
    grid with Dirichlet walls. `potential` is the array V(x_i). Dense."""
    v = np.asarray(potential, dtype=float)
    n = v.size
    t = hbar**2 / (2 * mass * h**2)
    return np.diag(v + 2 * t) - t * np.eye(n, k=1) - t * np.eye(n, k=-1)


def eigenstates(hamiltonian, k=None, h=None):
    """Lowest k eigenvalues and eigenvectors (columns) of a Hermitian matrix.
    With the grid spacing h, eigenvectors are normalized so sum |ψ|² h = 1."""
    w, v = linalg.eigh(hamiltonian)
    if k is not None:
        w, v = w[:k], v[:, :k]
    if h is not None:
        v = v / np.sqrt(h)
    return w, v


def evolve(hamiltonian, psi0, t, hbar=1.0):
    """ψ(t) = exp(-iHt/ħ) ψ(0) through the eigendecomposition of H."""
    w, v = linalg.eigh(hamiltonian)
    return v @ (np.exp(-1j * w * t / hbar) * (v.conj().T @ psi0))


def norm_on_grid(psi, h):
    return float(np.sum(np.abs(psi) ** 2) * h)


# --- Linear algebra helpers ---------------------------------------------------
def dagger(a):
    return np.conj(np.transpose(a))


def commutator(a, b):
    return a @ b - b @ a


def anticommutator(a, b):
    return a @ b + b @ a


def kron(*ops):
    out = np.array([[1.0 + 0j]])
    for op in ops:
        out = np.kron(out, op)
    return out


def expectation(op, state):
    """⟨ψ|A|ψ⟩ for a state vector, or Tr(ρA) for a density matrix."""
    state = np.asarray(state)
    if state.ndim == 1:
        return complex(np.vdot(state, op @ state))
    return complex(np.trace(state @ op))


def partial_trace(rho, dims, keep):
    """Reduced density matrix of the subsystems listed in `keep`."""
    dims = list(dims)
    n = len(dims)
    rho = np.asarray(rho).reshape(dims + dims)
    keep = sorted(keep)
    trace_out = [i for i in range(n) if i not in keep]
    for count, i in enumerate(sorted(trace_out, reverse=True)):
        m = n - count  # current number of subsystems
        rho = np.trace(rho, axis1=i, axis2=i + m)
    d = int(np.prod([dims[i] for i in keep]))
    return rho.reshape(d, d)


# --- Spin ½ -------------------------------------------------------------------
SIGMA_0 = np.eye(2, dtype=complex)
SIGMA_X = np.array([[0, 1], [1, 0]], dtype=complex)
SIGMA_Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
SIGMA_Z = np.array([[1, 0], [0, -1]], dtype=complex)
PAULI = (SIGMA_X, SIGMA_Y, SIGMA_Z)

# <!-- CHAPTER BLOCKS -->
