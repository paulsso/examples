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

import itertools
import math
from fractions import Fraction
from math import factorial

import numpy as np
from scipy import constants as sc
from scipy import integrate, linalg, optimize, special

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

# ============================================================================
#  Chapter 1 — Path Integrals for Fields
# ============================================================================

# --- Chapter 1: Path integrals for fields --------------------------------------



def gaussian_integral_closed(a_matrix, source=None):
    """Closed form of the N-dimensional Gaussian integral (dimensionless):
        ∫ dᴺx exp(−½ xᵀAx + Jᵀx) = (2π)^{N/2} (det A)^{−1/2} exp(½ JᵀA⁻¹J).
    A must be symmetric positive definite (ValueError otherwise); `source`
    is J (default 0)."""
    a = np.asarray(a_matrix, dtype=float)
    n = a.shape[0]
    j = np.zeros(n) if source is None else np.asarray(source, dtype=float)
    if not np.allclose(a, a.T) or np.linalg.eigvalsh(a).min() <= 0:
        raise ValueError("A must be symmetric positive definite")
    sign, logdet = np.linalg.slogdet(a)
    return float((2 * np.pi) ** (n / 2) * np.exp(-0.5 * logdet + 0.5 * j @ linalg.solve(a, j)))


def gaussian_integral_grid(a_matrix, source=None, half_width=10.0, points=61):
    """The same integral by brute force: an equal-weight sum (weight h per
    node, equivalent to the trapezoid rule here, since the endpoints are
    negligible) on a tensor-product grid of `points` nodes per axis on
    [−half_width, half_width]^N (dimensionless; fine for N ≤ 3). Returns (Z, mean, second) where
    mean[i] = ⟨x_i⟩ and second[i, j] = ⟨x_i x_j⟩ under the normalized weight.
    A must be symmetric (ValueError otherwise, as in gaussian_integral_closed):
    xᵀAx sees only the symmetric part of A, so a non-symmetric A would be
    silently replaced by (A + Aᵀ)/2, and det A would not be the determinant
    of the kernel actually integrated."""
    a = np.asarray(a_matrix, dtype=float)
    n = a.shape[0]
    j = np.zeros(n) if source is None else np.asarray(source, dtype=float)
    if not np.allclose(a, a.T):
        raise ValueError("A must be symmetric: x^T A x sees only (A + A^T)/2")
    axis = np.linspace(-half_width, half_width, points)
    h = axis[1] - axis[0]
    xs = np.stack(np.meshgrid(*([axis] * n), indexing="ij"), axis=-1).reshape(-1, n)
    expo = -0.5 * np.einsum("pi,ij,pj->p", xs, a, xs) + xs @ j
    w = np.exp(expo)
    z = float(w.sum() * h**n)
    p = w / w.sum()
    mean = p @ xs
    second = np.einsum("p,pi,pj->ij", p, xs, xs)
    return z, mean, second


def gaussian_moment_grid(a_matrix, powers, half_width=10.0, points=61):
    """⟨Π_i x_i^{powers[i]}⟩ for the normalized weight exp(−½xᵀAx) by the
    same tensor-product equal-weight sum (equivalent to the trapezoid rule
    here, since the endpoints are negligible; dimensionless)."""
    a = np.asarray(a_matrix, dtype=float)
    n = a.shape[0]
    axis = np.linspace(-half_width, half_width, points)
    xs = np.stack(np.meshgrid(*([axis] * n), indexing="ij"), axis=-1).reshape(-1, n)
    w = np.exp(-0.5 * np.einsum("pi,ij,pj->p", xs, a, xs))
    f = np.prod(xs ** np.asarray(powers), axis=1)
    return float((w * f).sum() / w.sum())


def wick_pairings(n):
    """All perfect matchings of the labels 0..n−1 (n even), as lists of pairs:
    the terms of Wick's theorem for an n-point Gaussian moment."""
    if n % 2:
        return []
    def rec(items):
        if not items:
            yield []
            return
        first, rest = items[0], items[1:]
        for k, other in enumerate(rest):
            for tail in rec(rest[:k] + rest[k + 1:]):
                yield [(first, other)] + tail
    return list(rec(list(range(n))))


def free_field_kernel(shape, mass, spacing=1.0):
    """The matrix A of the free scalar lattice action S = ½ φᵀAφ on a periodic
    hypercubic lattice of the given shape (d = len(shape)), Euclidean signature:
        S = Σ_x a^d [½ Σ_μ ((φ_{x+μ} − φ_x)/a)² + ½ m² φ_x²],
    so A = a^{d−2} (−Δ_lat + m²a²). Natural units ħ = c = 1; mass in inverse
    length, spacing a in length. Dense (prod(shape)² entries)."""
    shape = tuple(int(s) for s in shape)
    d, nsites = len(shape), int(np.prod(shape))
    idx = np.arange(nsites).reshape(shape)
    lap = np.zeros((nsites, nsites))
    for mu in range(d):
        for step in (1, -1):
            nb = np.roll(idx, -step, axis=mu).ravel()
            lap[np.arange(nsites), nb] += 1.0
    lap -= 2 * d * np.eye(nsites)
    return spacing ** (d - 2) * (-lap + (mass * spacing) ** 2 * np.eye(nsites))


def lattice_propagator_fourier(shape, mass):
    """Free lattice propagator G(x) = ⟨φ_x φ_0⟩ in lattice units (a = 1) on a
    periodic lattice, from momentum space:
        G(x) = (1/V) Σ_p e^{ip·x} / (m² + Σ_μ 4 sin²(p_μ/2)),
    p_μ = 2πk_μ/L_μ. Returns an array of the lattice's shape."""
    shape = tuple(int(s) for s in shape)
    ps = np.meshgrid(*[2 * np.pi * np.fft.fftfreq(s) for s in shape], indexing="ij")
    phat2 = sum(4 * np.sin(p / 2) ** 2 for p in ps)
    return np.real(np.fft.ifftn(1.0 / (mass**2 + phat2)))


class Grassmann:
    """An element of a finite Grassmann algebra: a dict mapping a sorted tuple
    of generator indices (a monomial θ_{i1}θ_{i2}…, i1 < i2 < …) to its
    coefficient. Generators anticommute: θ_iθ_j = −θ_jθ_i, θ_i² = 0."""

    def __init__(self, terms=None):
        self.terms = {k: v for k, v in (terms or {}).items() if v != 0}

    @staticmethod
    def generator(i):
        return Grassmann({(i,): 1.0})

    @staticmethod
    def scalar(c):
        return Grassmann({(): c})

    def __add__(self, other):
        other = other if isinstance(other, Grassmann) else Grassmann.scalar(other)
        out = dict(self.terms)
        for k, v in other.terms.items():
            out[k] = out.get(k, 0) + v
        return Grassmann(out)

    __radd__ = __add__

    def __neg__(self):
        return Grassmann({k: -v for k, v in self.terms.items()})

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if not isinstance(other, Grassmann):
            return Grassmann({k: v * other for k, v in self.terms.items()})
        out = {}
        for k1, v1 in self.terms.items():
            for k2, v2 in other.terms.items():
                if set(k1) & set(k2):
                    continue
                seq = list(k1 + k2)
                # sign of the permutation that sorts seq (count inversions)
                inv = sum(1 for p in range(len(seq)) for q in range(p + 1, len(seq)) if seq[p] > seq[q])
                key = tuple(sorted(seq))
                out[key] = out.get(key, 0) + (-1) ** inv * v1 * v2
        return Grassmann(out)

    def __rmul__(self, c):
        return self * c

    def exp(self):
        """exp(X) for an element with zero body (nilpotent): the series stops."""
        if self.terms.get((), 0) != 0:
            raise ValueError("exp needs an element without a scalar part")
        out, power = Grassmann.scalar(1.0), Grassmann.scalar(1.0)
        for k in range(1, 64):
            power = power * self
            if not power.terms:
                break
            out = out + power * (1.0 / factorial(k))
        return out

    def integrate(self, i):
        """Berezin integral ∫dθ_i: ∫dθ_i 1 = 0, ∫dθ_i θ_i = 1, acting from the
        left (θ_i is moved to the front of each monomial first)."""
        out = {}
        for k, v in self.terms.items():
            if i in k:
                pos = k.index(i)
                key = k[:pos] + k[pos + 1:]
                out[key] = out.get(key, 0) + (-1) ** pos * v
        return Grassmann(out)

    def body(self):
        """The scalar (degree-0) coefficient."""
        return self.terms.get((), 0.0)


def berezin(expr, measure):
    """∫ dθ_{measure[0]} dθ_{measure[1]} … expr: the rightmost differential
    acts first. Returns a Grassmann element (a scalar if all are integrated)."""
    for i in reversed(measure):
        expr = expr.integrate(i)
    return expr


def grassmann_gaussian(a_matrix, insert=None):
    """∫ Π_i dθ̄_i dθ_i  X · exp(−θ̄ᵀAθ) for N complex Grassmann pairs, with
    θ̄_i = generator 2i and θ_i = generator 2i+1. X = 1, or X = θ_i θ̄_j for
    insert = (i, j). With X = 1 the result is det A (not det A^{−1/2});
    divided by det A, insert (i, j) gives the propagator (A⁻¹)_ij."""
    a = np.asarray(a_matrix, dtype=float)
    n = a.shape[0]
    tb = [Grassmann.generator(2 * i) for i in range(n)]
    th = [Grassmann.generator(2 * i + 1) for i in range(n)]
    action = Grassmann()
    for i in range(n):
        for j in range(n):
            action = action + tb[i] * th[j] * a[i, j]
    integrand = (-action).exp()
    if insert is not None:
        i, j = insert
        integrand = th[i] * tb[j] * integrand
    measure = [g for i in range(n) for g in (2 * i, 2 * i + 1)]
    return float(berezin(integrand, measure).body())


def grassmann_pfaffian(a_antisym):
    """∫ dθ_N … dθ_1 exp(½ θᵀAθ) for N real Grassmann generators and an
    antisymmetric N×N matrix A: the Pfaffian Pf(A), with Pf(A)² = det A."""
    a = np.asarray(a_antisym, dtype=float)
    n = a.shape[0]
    th = [Grassmann.generator(i) for i in range(n)]
    quad = Grassmann()
    for i in range(n):
        for j in range(n):
            if a[i, j] != 0:
                quad = quad + th[i] * th[j] * (0.5 * a[i, j])
    return float(berezin(quad.exp(), list(range(n))[::-1]).body())


def fresnel_truncated(half_width, eps=0.0):
    """∫_{−L}^{L} dx exp((i − ε) x²/2), L = half_width (dimensionless): the
    one-mode Minkowski path integral, with the Feynman damping ε ≥ 0.
    Evaluated as √(2π/α) erf(L√(α/2)), α = ε − i (complex erf)."""
    alpha = eps - 1j
    return complex(np.sqrt(2 * np.pi / alpha) * special.erf(half_width * np.sqrt(alpha / 2)))


# ============================================================================
#  Chapter 2 — Euclidean Field Theory and Statistical Mechanics
# ============================================================================

# --- Chapter 2: Euclidean field theory and statistical mechanics -------------


def lattice_mass(mass, spacing):
    """Dimensionless lattice mass m̂ of the 1D (or zero-momentum) free lattice
    field: cosh m̂ = 1 + m²a²/2, i.e. m̂ = 2 arcsinh(ma/2). The correlator decays
    as e^{−m̂|n|} per site, so the measured (physical) mass is m̂/a ≠ m.
    Natural units: mass in inverse length, spacing in length. Vectorized."""
    return 2.0 * np.arcsinh(np.asarray(mass) * np.asarray(spacing) / 2.0)


def lattice_propagator_1d(n, mass, spacing, sites=None):
    """Closed-form two-point function ⟨φ_n φ_0⟩ of the 1D Euclidean free lattice
    field (physical units, the field of S = Σ a[½((φ_{n+1}−φ_n)/a)² + ½m²φ²]):
        infinite lattice:  G(n) = a e^{−m̂|n|} / (2 sinh m̂),
        periodic, N sites: G(n) = a cosh(m̂(N/2 − n)) / (2 sinh m̂ sinh(N m̂/2)),
    with 0 ≤ n < N in the periodic case. Vectorized in n."""
    mh = lattice_mass(mass, spacing)
    n = np.abs(np.asarray(n, dtype=float))
    if sites is None:
        return spacing * np.exp(-mh * n) / (2 * np.sinh(mh))
    return spacing * np.cosh(mh * (sites / 2 - n)) / (2 * np.sinh(mh) * np.sinh(sites * mh / 2))


def effective_mass(correlator, spacing=1.0):
    """m_eff(n) = ln(G(n)/G(n+1))/a: the mass read off a correlator, as lattice
    practitioners do. Returns an array one shorter than `correlator`."""
    g = np.asarray(correlator, dtype=float)
    return np.log(g[:-1] / g[1:]) / spacing


def gaussian_transfer_matrix(mass, spacing, phi_max=10.0, points=201):
    """Transfer matrix of the 1D free lattice field in lattice-field units
    (φ_lat = φ/√a, so S = Σ[½(φ_{n+1}−φ_n)² + ½M²φ_n²], M = ma), discretized on
    a uniform φ grid with the equal weight h (equivalent to the trapezoid rule
    here, since the endpoints are negligible):
        T_ij = h exp(−¼M²φ_i² − ½(φ_i − φ_j)² − ¼M²φ_j²).
    Symmetric. Returns (T, phi). Its eigenvalues are λ_k = √(2π) e^{−m̂(k+½)},
    i.e. T/√(2π) = e^{−aH} with H the oscillator of frequency ω = m̂/a."""
    phi = np.linspace(-phi_max, phi_max, points)
    h = phi[1] - phi[0]
    msq = (mass * spacing) ** 2
    t = np.exp(-0.25 * msq * phi[:, None] ** 2 - 0.5 * (phi[:, None] - phi[None, :]) ** 2
               - 0.25 * msq * phi[None, :] ** 2)
    return h * t, phi


def lattice_log_partition_1d(sites, mass, spacing):
    """ln Z of the periodic 1D free lattice field in lattice-field units, with
    the measure Π_n dφ_n/√(2π): ln Z = −½ ln det(−Δ_lat + m²a²), by a
    determinant of the N×N kernel (core helper free_field_kernel, a = 1)."""
    kernel = free_field_kernel((sites,), mass * spacing, 1.0)
    sign, logdet = np.linalg.slogdet(kernel)
    return float(-0.5 * logdet)


def ising_chain_correlation_length(coupling):
    """Correlation length (in lattice sites) of the 1D Ising chain at reduced
    coupling K = J/(k_B T), from the eigenvalues of its 2×2 transfer matrix
    T = [[e^K, e^−K], [e^−K, e^K]]: ξ = 1/ln(λ₀/λ₁). The closed form
    ξ = −1/ln tanh K is ising_chain_xi_closed_form (Chapter 7)."""
    k = float(coupling)
    t = np.array([[np.exp(k), np.exp(-k)], [np.exp(-k), np.exp(k)]])
    lam = np.sort(np.linalg.eigvalsh(t))[::-1]
    return float(1.0 / np.log(lam[0] / lam[1]))


# ============================================================================
#  Chapter 3 — Perturbation Theory from the Generating Functional
# ============================================================================

# --- Chapter 3: Perturbation theory from the generating functional ----------



def zero_dim_action(x, lam):
    """Euclidean action of zero-dimensional φ⁴ theory (dimensionless, m = 1):
    S(x) = x²/2 + λx⁴/4!. Vectorized in x."""
    x = np.asarray(x, dtype=float)
    return 0.5 * x**2 + lam * x**4 / 24.0


def _zero_dim_saddle(lam, source):
    """The real root of S'(x) = J, x + λx³/6 = J (unique for λ ≥ 0)."""
    if lam == 0:
        return float(source)
    return float(optimize.brentq(lambda x: x + lam * x**3 / 6 - source,
                                 -abs(source) - 1, abs(source) + 1, xtol=1e-15))


def zero_dim_w(lam, source=0.0, hbar=1.0, moment=0, points=4001):
    """W(J) = ħ ln Z(J) of zero-dimensional φ⁴ theory, with
        Z(J) = ∫ dx/√(2πħ) exp(−[S(x) − Jx]/ħ),
    by the trapezoid rule on `points` nodes spanning ±40√ħ around the saddle
    (exponentially accurate for this smooth, rapidly decaying integrand;
    dimensionless). With moment = k returns ⟨x^k⟩_J instead. Z(0) = 1 at
    λ = 0, so W counts only the interaction."""
    xs = _zero_dim_saddle(lam, source)
    e0 = zero_dim_action(xs, lam) - source * xs
    x = xs + np.linspace(-40.0, 40.0, points) * math.sqrt(hbar)
    w = np.exp(-(zero_dim_action(x, lam) - source * x - e0) / hbar)
    if moment:
        return float(np.sum(x**moment * w) / np.sum(w))
    z = np.sum(w) * (x[1] - x[0])
    return float(-e0 + hbar * math.log(z / math.sqrt(2 * math.pi * hbar)))


def zero_dim_effective_action(phi, lam, hbar=1.0):
    """1PI effective action Γ(φ) = Jφ − W(J) with φ = W'(J) = ⟨x⟩_J: the
    numerical Legendre transform of zero_dim_w (dimensionless). Returns
    (Γ, J)."""
    mean = lambda j: zero_dim_w(lam, j, hbar, moment=1) - phi
    j0 = phi + lam * phi**3 / 6  # classical source S'(φ)
    j = optimize.brentq(mean, j0 - 2.0, j0 + 2.0, xtol=1e-14, rtol=1e-15)
    return float(j * phi - zero_dim_w(lam, j, hbar)), float(j)


def _series_log(c, order):
    """Coefficients of ln(Σ c_n λⁿ) (c_0 = 1), exact (Fractions)."""
    out = [Fraction(0)] * (order + 1)
    for n in range(1, order + 1):
        acc = n * c[n]
        for k in range(1, n):
            acc -= k * out[k] * c[n - k]
        out[n] = Fraction(acc, n)
    return out


def _series_div(a, b, order):
    out = [Fraction(0)] * (order + 1)
    for n in range(order + 1):
        acc = a[n] - sum(out[k] * b[n - k] for k in range(n))
        out[n] = acc / b[0]
    return out


def _series_mul(a, b, order):
    return [sum(a[k] * b[n - k] for k in range(n + 1)) for n in range(order + 1)]


def zero_dim_series(order=2):
    """Exact perturbative coefficients (Fractions) of zero-dimensional φ⁴ in
    powers of λ, by expanding e^{−λx⁴/24} under the Gaussian and using
    ⟨x^{2k}⟩₀ = (2k−1)!!. Returns a dict of coefficient lists [c_0, …, c_order]:
      'Z'  Z(λ) = ⟨e^{−λx⁴/24}⟩₀,       'W'  ln Z,
      'G2' connected ⟨x²⟩_c = W''(0),   'G4' connected ⟨x⁴⟩_c = W''''(0),
      'Gamma2' Γ''(0) = 1/G2,           'Gamma4' Γ''''(0) = −G4/G2⁴."""
    def dfact(k):  # (k−1)!! for even k, ⟨x^k⟩₀
        out = 1
        for j in range(k - 1, 0, -2):
            out *= j
        return out

    def moment_series(power):
        return [Fraction((-1) ** n * dfact(4 * n + power), 24**n * math.factorial(n))
                for n in range(order + 1)]

    z0, z2, z4 = moment_series(0), moment_series(2), moment_series(4)
    w = _series_log(z0, order)
    x2 = _series_div(z2, z0, order)
    x4 = _series_div(z4, z0, order)
    g4 = [x4[n] - 3 * _series_mul(x2, x2, order)[n] for n in range(order + 1)]
    gam2 = _series_div([Fraction(1)] + [Fraction(0)] * order, x2, order)
    x2_4 = _series_mul(_series_mul(x2, x2, order), _series_mul(x2, x2, order), order)
    gam4 = [-c for c in _series_div(g4, x2_4, order)]
    return {"Z": z0, "W": w, "G2": x2, "G4": g4, "Gamma2": gam2, "Gamma4": gam4}


def zero_dim_partial_sums(lam, nmax):
    """Partial sums Z_N(λ) = Σ_{n≤N} (−λ/24)ⁿ (4n−1)!!/n! of the asymptotic
    series of Z(λ), for N = 0..nmax (floats; dimensionless)."""
    vals, acc = [], 0.0
    for n in range(nmax + 1):
        dfact = float(np.prod(np.arange(4 * n - 1, 0, -2, dtype=float)))
        acc += (-lam / 24.0) ** n * dfact / math.factorial(n)
        vals.append(acc)
    return np.array(vals)


# ============================================================================
#  Chapter 4 — Loops, Divergences and Regularization
# ============================================================================

# --- Chapter 4: Loops, divergences and regularization ------------------------


def coupling_mass_dimension(dim, field_power):
    """Mass dimension of the coupling g of g φⁿ/n! in d spacetime dimensions
    (natural units ħ = c = 1, [φ] = (d − 2)/2): [g] = d − n(d − 2)/2.
    Renormalizable by power counting iff [g] ≥ 0. Vectorized."""
    return np.asarray(dim) - np.asarray(field_power) * (np.asarray(dim) - 2) / 2


def superficial_degree(dim, external, vertices, field_power=4):
    """Superficial degree of divergence of a φⁿ diagram with E external legs
    and V vertices in d dimensions: D = d − (d − 2)E/2 − [g]V, with
    [g] = coupling_mass_dimension(d, n). For φ⁴: D = d − (d−2)E/2 + (d−4)V."""
    return dim - (dim - 2) * external / 2 - coupling_mass_dimension(dim, field_power) * vertices


def loop_integral_dimreg(dim, power, delta):
    """The Euclidean one-loop master integral in d dimensions (natural units):
        ∫ d^dk/(2π)^d 1/(k² + Δ)ⁿ = Γ(n − d/2) / ((4π)^{d/2} Γ(n)) Δ^{d/2 − n},
    analytic in d; it has poles where n − d/2 = 0, −1, … (e.g. n = 2, d = 4).
    Δ in mass², result in mass^{d − 2n}. Vectorized in dim and delta."""
    dim = np.asarray(dim, dtype=float)
    return (special.gamma(power - dim / 2) / ((4 * np.pi) ** (dim / 2) * special.gamma(power))
            * np.asarray(delta, dtype=float) ** (dim / 2 - power))


def loop_integral_radial(dim, power, delta, cutoff=np.inf, numerator=0):
    """The same integral by direct radial quadrature, for any real d > 0:
        S_d/(2π)^d ∫₀^Λ dk k^{d−1} k^{2·numerator} / (k² + Δ)ⁿ,
    S_d = 2π^{d/2}/Γ(d/2) the area of the unit sphere in d dimensions.
    Λ = cutoff (∞ when it converges). Natural units; Δ in mass²."""
    sphere = 2 * np.pi ** (dim / 2) / special.gamma(dim / 2)
    f = lambda k: k ** (dim - 1 + 2 * numerator) / (k * k + delta) ** power
    if np.isinf(cutoff):
        val = integrate.quad(f, 0, np.inf, epsabs=0, epsrel=1e-12, limit=400)[0]
    else:
        val = integrate.quad(f, 0, cutoff, epsabs=0, epsrel=1e-12, limit=400)[0]
    return float(sphere / (2 * np.pi) ** dim * val)


def bubble_cutoff(cutoff, mass):
    """One-loop φ⁴ bubble at zero external momentum with a hard Euclidean
    cutoff |k| < Λ in d = 4 (dimensionless; natural units):
        ∫^Λ d⁴k/(2π)⁴ 1/(k² + m²)² = [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)] / (16π²)."""
    r = (np.asarray(cutoff, dtype=float) / mass) ** 2
    return (np.log1p(r) - r / (1 + r)) / (16 * np.pi**2)


def bubble_msbar(p2, mass2, mu2):
    """The MS-bar-subtracted one-loop bubble in d = 4 at Euclidean external
    momentum p² ≥ 0 (dimensionless; p², m², μ² in mass²), as a Feynman-
    parameter integral done by quadrature:
        B(p²) = (1/16π²) ∫₀¹ dx ln(μ² / (m² + x(1−x)p²))."""
    f = lambda x: np.log(mu2 / (mass2 + x * (1 - x) * p2))
    return float(integrate.quad(f, 0.0, 1.0, epsabs=1e-14, epsrel=1e-13)[0] / (16 * np.pi**2))


def feynman_parameter_integral(a, b):
    """∫₀¹ dx 1/[x a + (1 − x) b]², which Feynman's identity says equals
    1/(ab) for a, b > 0. By quadrature."""
    return float(integrate.quad(lambda x: 1.0 / (x * a + (1 - x) * b) ** 2, 0, 1,
                                     epsabs=0, epsrel=1e-13)[0])


def vacuum_polarization_zero(dim, mass, cutoff=np.inf):
    """The combination that the QED Ward identity forces to vanish (the photon
    mass term of the one-loop vacuum polarization at q = 0 is ∝ e²δ_μν P):
        P = ∫ d^dk/(2π)^d [ (2/d) k²/(k² + m²)² − 1/(k² + m²) ].
    Radial quadrature (natural units; result in mass^{d−2}). Converges without
    a cutoff only for d < 2, where it is 0 for every d; with a 4D cutoff it
    is −Λ⁴/(32π²(Λ² + m²)) ≠ 0."""
    return (2 / dim) * loop_integral_radial(dim, 2, mass**2, cutoff, numerator=1) \
        - loop_integral_radial(dim, 1, mass**2, cutoff)


G_FERMI_GEV2 = sc.physical_constants["Fermi coupling constant"][0]   # GeV⁻² (CODATA 2022)


# ============================================================================
#  Chapter 5 — Renormalization of φ⁴ Theory
# ============================================================================

# --- Chapter 5: renormalization of phi^4 theory -------------------------------
# Euclidean conventions: S_E = ∫ d⁴x [½(∂φ)² + ½m²φ² + (λ/4!)φ⁴], natural
# units ħ = c = 1. Masses, momenta and renormalization scales share one unit
# (any: GeV, or units of m); λ is dimensionless.


LOOP_16PI2 = 16 * np.pi**2   # 16π², the one-loop factor of four dimensions


def phi4_beta_one_loop(lam, n_components=1):
    """One-loop β function μ dλ/dμ of the (λ/4!)(φ²)² theory with N real
    components: (N + 8)λ²/(3·16π²), which is 3λ²/(16π²) for N = 1. Dimensionless."""
    lam = np.asarray(lam, dtype=float)
    return (n_components + 8) * lam**2 / (3 * LOOP_16PI2)


def phi4_bubble_msbar(p2, m=1.0, mu=1.0):
    """MS-bar finite part of the Euclidean one-loop bubble
        B(p²) = ∫ d^dk/(2π)^d 1/((k² + m²)((k + p)² + m²)),
    i.e. B̄(p²) = −(1/16π²) ∫₀¹ dx ln[(m² + x(1−x)p²)/μ²], by quadrature over the
    Feynman parameter. p2 = Euclidean p² ≥ 0 (unit²); m, mu in the same unit.
    Dimensionless. Vectorized over p2. The same integral as Chapter 4's
    bubble_msbar(p2, m², μ²), which takes squared masses."""
    p2 = np.asarray(p2, dtype=float)
    out = np.vectorize(lambda q: bubble_msbar(q, m**2, mu**2))(p2)
    return float(out) if out.ndim == 0 else out


def phi4_vertex_one_loop(s, t, u, lam, m=1.0, mu=1.0):
    """Renormalized 1PI four-point vertex Γ⁽⁴⁾ of λφ⁴/4! at one loop in MS-bar,
        Γ⁽⁴⁾ = λ − (λ²/2)[B̄(s) + B̄(t) + B̄(u)],
    with λ = λ(μ) the MS-bar coupling and s, t, u the Euclidean squared channel
    momenta (unit²). Dimensionless. Γ⁽⁴⁾ is the effective quartic coupling."""
    return lam - 0.5 * lam**2 * (phi4_bubble_msbar(s, m, mu) + phi4_bubble_msbar(t, m, mu)
                                 + phi4_bubble_msbar(u, m, mu))


def phi4_symmetric_vertex(q, lam, m=1.0, mu=1.0):
    """Γ⁽⁴⁾ at the Euclidean symmetric point s = t = u = q² (one loop, MS-bar
    coupling λ at scale μ). q, m, mu in one unit; dimensionless. This is the
    momentum-subtraction (MOM) coupling λ_MOM(q)."""
    return phi4_vertex_one_loop(q**2, q**2, q**2, lam, m, mu)


def phi4_mom_beta(lam, q, m=1.0):
    """Mass-dependent one-loop β function of the MOM coupling,
        q dΓ⁽⁴⁾/dq = (3λ²/16π²) ∫₀¹ dx x(1−x)q²/(m² + x(1−x)q²),
    which tends to 3λ²/(16π²) for q ≫ m and to 0 for q ≪ m (decoupling).
    q, m in one unit; dimensionless. Vectorized over q."""
    q = np.asarray(q, dtype=float)

    def one(qq):
        return integrate.quad(lambda x: x * (1 - x) * qq**2 / (m**2 + x * (1 - x) * qq**2),
                              0.0, 1.0, epsabs=1e-14, epsrel=1e-12, limit=200)[0]
    out = 3 * lam**2 / LOOP_16PI2 * np.vectorize(one)(q)
    return float(out) if out.ndim == 0 else out


def phi4_msbar_from_mom(lam_mom, q_ref, m=1.0, mu=1.0):
    """One-loop scheme conversion: the MS-bar coupling λ(μ) that reproduces a
    measured MOM coupling λ_MOM at q_ref, λ = λ_MOM + (3/2)λ_MOM² B̄(q_ref²).
    q_ref, m, mu in one unit; dimensionless."""
    return lam_mom + 1.5 * lam_mom**2 * phi4_bubble_msbar(q_ref**2, m, mu)


def phi4_mom_prediction(lam_mom, q_ref, q, m=1.0):
    """One-loop prediction in the MOM scheme: Γ⁽⁴⁾ at the symmetric point at
    scale q from its measured value λ_MOM at q_ref,
        Γ⁽⁴⁾(q) = λ_MOM + (3/2)λ_MOM² [B̄(q_ref²) − B̄(q²)],
    in which μ cancels (B̄ is evaluated at μ = q_ref). q_ref, q, m in one unit;
    dimensionless. Vectorized over lam_mom."""
    return lam_mom + 1.5 * lam_mom**2 * (phi4_bubble_msbar(q_ref**2, m, q_ref)
                                         - phi4_bubble_msbar(q**2, m, q_ref))


# ============================================================================
#  Chapter 6 — The Renormalization Group
# ============================================================================

# --- Chapter 6: the renormalization group -------------------------------------
# Natural units ħ = c = 1. RG "time" t = ln(μ/μ₀) is dimensionless; couplings
# are dimensionless (λ of λφ⁴/4!, or dimensionless r = m²/μ², u = λμ^{-ε} in
# d = 4 − ε dimensions).



def phi4_beta_two_loop(lam):
    """Two-loop β function of the single-component λφ⁴/4! coupling (MS-bar):
    μ dλ/dμ = 3λ²/(16π²) − (17/3) λ³/(16π²)². Dimensionless."""
    lam = np.asarray(lam, dtype=float)
    g = lam / (16 * np.pi**2)
    return 16 * np.pi**2 * (3 * g**2 - 17.0 / 3.0 * g**3)


def phi4_running_coupling(t, lam0):
    """Closed-form one-loop running λ(t) = λ₀/(1 − 3λ₀t/(16π²)), t = ln(μ/μ₀).
    Dimensionless; diverges at the Landau pole. Vectorized over t."""
    t = np.asarray(t, dtype=float)
    return lam0 / (1 - 3 * lam0 * t / (16 * np.pi**2))


def phi4_landau_pole(lam0):
    """RG time of the one-loop Landau pole, ln(μ_L/μ₀) = 16π²/(3λ₀). Dimensionless."""
    return 16 * np.pi**2 / (3 * lam0)


def phi4_flow_numeric(t_values, lam0, beta=None, rtol=1e-11, atol=1e-13):
    """Integrate dλ/dt = β(λ) from λ(0) = λ₀ to the RG times t_values,
    t = ln(μ/μ₀), with an adaptive Runge–Kutta method (DOP853). The times must
    run monotonically away from 0: increasing for the ultraviolet (t > 0),
    decreasing for the infrared (t < 0). `beta` defaults to
    the one-loop phi4_beta_one_loop. Returns λ at t_values (dimensionless)."""
    beta = phi4_beta_one_loop if beta is None else beta
    t_values = np.atleast_1d(np.asarray(t_values, dtype=float))
    sol = integrate.solve_ivp(lambda t, y: [float(beta(y[0]))], (0.0, float(t_values[-1])), [lam0],
                                    method="DOP853", t_eval=t_values, rtol=rtol, atol=atol)
    return sol.y[0]


def phi4_fixed_order_vertex(q_over_mu, lam_mu):
    """Leading-log one-loop four-point vertex of the massless theory at the
    symmetric point, Γ⁽⁴⁾(q) = λ(μ) + (3λ(μ)²/16π²) ln(q/μ), with λ(μ) the MOM
    coupling Γ⁽⁴⁾(μ). (With λ(μ) in MS-bar the massless vertex has an extra
    constant −3λ²/16π².) Dimensionless."""
    return lam_mu + 3 * lam_mu**2 / (16 * np.pi**2) * np.log(q_over_mu)


def phi4_beta_epsilon(couplings, eps):
    """One-loop flow of the dimensionless couplings (r, u) = (m²/μ², λμ^{-ε}) of
    λφ⁴/4! in d = 4 − ε (MS-bar): μ dr/dμ = (−2 + u/16π²) r,
    μ du/dμ = −εu + 3u²/(16π²). Returns the array (β_r, β_u), dimensionless."""
    r, u = couplings
    return np.array([(-2 + u / (16 * np.pi**2)) * r, -eps * u + 3 * u**2 / (16 * np.pi**2)])


def phi4_wilson_fisher_point(eps):
    """Nontrivial one-loop fixed point (r*, u*) = (0, 16π²ε/3) of phi4_beta_epsilon."""
    return np.array([0.0, 16 * np.pi**2 * eps / 3])


def rg_stability_matrix(beta, point, step=1e-6):
    """Linearize a flow μ dg/dμ = β(g) at a fixed point: the matrix
    M_ij = ∂β_i/∂g_j by central differences (relative step), and its eigenvalues
    sorted ascending. A negative eigenvalue −y is a relevant direction with RG
    eigenvalue y (it grows toward the infrared); positive ones are irrelevant.
    Units: those of β/g (dimensionless for dimensionless couplings)."""
    point = np.asarray(point, dtype=float)
    n = point.size
    m = np.empty((n, n))
    for j in range(n):
        h = step * max(1.0, abs(point[j]))
        dp = np.zeros(n)
        dp[j] = h
        m[:, j] = (np.asarray(beta(point + dp)) - np.asarray(beta(point - dp))) / (2 * h)
    return m, np.sort(linalg.eigvals(m).real)


def operator_coupling_dimension(n_fields, n_derivatives=0, d=4):
    """Mass dimension of the coupling g of a scalar operator ∂^k φ^n in d
    dimensions: [g] = d − n(d − 2)/2 − k. Positive: relevant; zero: marginal;
    negative: irrelevant. Vectorized. With k = 0 this is Chapter 4's
    coupling_mass_dimension(d, n)."""
    return coupling_mass_dimension(d, n_fields) - np.asarray(n_derivatives)


def operator_relevance(n_fields, n_derivatives=0, d=4):
    """'relevant', 'marginal' or 'irrelevant' by the sign of operator_coupling_dimension."""
    g = operator_coupling_dimension(n_fields, n_derivatives, d)
    return "relevant" if g > 1e-12 else ("irrelevant" if g < -1e-12 else "marginal")


# ============================================================================
#  Chapter 7 — Critical Phenomena and Universality
# ============================================================================

# --- Chapter 7: critical phenomena and universality ---------------------------
# Ising units: coupling J = 1 and k_B = 1, so temperatures T are in units of
# J/k_B and K = J/(k_B T) is dimensionless. Spins s = ±1.




def curie_weiss_magnetization(T, h=0.0, z=4, J=1.0):
    """Mean-field (Curie–Weiss) magnetization per spin, the stable root of
    m = tanh((zJm + h)/T): the largest root (m ≥ 0) for h = 0, and for h ≠ 0
    the root of largest |m| with the sign of h; z is the coordination number (4: square lattice),
    so T_c^MF = zJ. T and h in units of J (k_B = 1). Vectorized over T."""
    def one(tt):
        f = lambda m: m - np.tanh((z * J * m + h) / tt)
        if h == 0.0 and tt >= z * J:
            return 0.0
        lo = 1e-300 if h == 0.0 else -1.0
        return optimize.brentq(f, lo, 1.0, xtol=1e-15, rtol=2e-15, maxiter=500)
    out = np.vectorize(one)(np.asarray(T, dtype=float))
    return float(out) if out.ndim == 0 else out


def onsager_tc(J=1.0):
    """Exact critical temperature of the square-lattice Ising model,
    T_c = 2J/ln(1 + √2) ≈ 2.269 J/k_B (Onsager 1944)."""
    return 2 * J / np.log(1 + np.sqrt(2))


def onsager_magnetization(T, J=1.0):
    """Spontaneous magnetization of the square-lattice Ising model (Yang 1952),
    M = (1 − sinh⁻⁴(2J/T))^{1/8} below T_c, 0 above. T in units of J/k_B."""
    T = np.asarray(T, dtype=float)
    x = 1 - np.sinh(2 * J / T) ** -4.0
    return np.where(x > 0, np.abs(x) ** 0.125, 0.0)


def ising_ring_partition(n_sites, K):
    """Partition function of a periodic Ising chain of n_sites spins with
    nearest-neighbour coupling K (dimensionless), from the 2×2 transfer matrix:
    Z = (2 cosh K)^N + (2 sinh K)^N."""
    return (2 * np.cosh(K)) ** n_sites + (2 * np.sinh(K)) ** n_sites


def ising_ring_partition_brute(n_sites, K):
    """The same Z (dimensionless) by summing e^{K Σ s_i s_{i+1}} over all 2^N
    configurations; a brute-force check for small N."""
    total = 0.0
    for s in itertools.product((1, -1), repeat=n_sites):
        s = np.array(s)
        total += np.exp(K * np.sum(s * np.roll(s, -1)))
    return float(total)


def decimate_chain(K):
    """Exact b = 2 decimation of the 1D Ising chain: tanh K' = tanh² K,
    i.e. K' = ½ ln cosh 2K. Returns (K', A) with the spin-independent factor
    A = 2√(cosh 2K) per removed spin. Dimensionless, vectorized."""
    K = np.asarray(K, dtype=float)
    return 0.5 * np.log(np.cosh(2 * K)), 2 * np.sqrt(np.cosh(2 * K))


def ising_chain_xi_closed_form(K):
    """Correlation length of the 1D Ising chain in lattice spacings,
    ξ = −1/ln tanh K (from ⟨s₀s_r⟩ = tanh^r K). The same ξ from the
    eigenvalues of the transfer matrix is ising_chain_correlation_length
    (Chapter 2)."""
    return -1.0 / np.log(np.tanh(np.asarray(K, dtype=float)))


def migdal_kadanoff_2d(K, bond_moving_first=True):
    """One b = 2 Migdal–Kadanoff step on the square lattice. Moving bonds first
    (double them, then decimate): K' = ½ ln cosh 4K. Decimating first (then
    double): K' = ln cosh 2K. Dimensionless, vectorized."""
    K = np.asarray(K, dtype=float)
    return 0.5 * np.log(np.cosh(4 * K)) if bond_moving_first else np.log(np.cosh(2 * K))


def rg_fixed_point_1d(recursion, bracket):
    """Nontrivial fixed point K* = R(K*) of a one-coupling recursion inside
    `bracket`, and the thermal exponent ν = ln b / ln R'(K*) for b = 2.
    Both dimensionless."""
    k_star = optimize.brentq(lambda k: recursion(k) - k, *bracket, xtol=1e-15, rtol=2e-15)
    h = 1e-6
    slope = (recursion(k_star + h) - recursion(k_star - h)) / (2 * h)
    return float(k_star), float(np.log(2.0) / np.log(slope))


def epsilon_expansion_exponents(eps, n_components=1, order=2):
    """ε-expansion of the O(N) Wilson–Fisher exponents in d = 4 − ε:
        ν = ½ + (N+2)ε/(4(N+8)) + (N+2)(N²+23N+60)ε²/(8(N+8)³),
        η = (N+2)ε²/(2(N+8)²).
    order = 1 keeps ν to O(ε) (and η = 0). Returns (ν, η)."""
    n = n_components
    nu = 0.5 + (n + 2) * eps / (4 * (n + 8))
    eta = 0.0
    if order >= 2:
        nu += (n + 2) * (n**2 + 23 * n + 60) * eps**2 / (8 * (n + 8) ** 3)
        eta = (n + 2) * eps**2 / (2 * (n + 8) ** 2)
    return nu, eta


def phi4_anomalous_dimension(lam):
    """Two-loop field anomalous dimension of single-component λφ⁴/4!:
    γ_φ = λ²/(12(16π²)²). Dimensionless; η = 2γ_φ at a fixed point."""
    return np.asarray(lam, dtype=float) ** 2 / (12 * (16 * np.pi**2) ** 2)


def log_log_slope(x, y):
    """Least-squares slope of ln y against ln x: a critical exponent from data
    y ∝ x^slope (both positive arrays)."""
    return float(np.polyfit(np.log(x), np.log(y), 1)[0])


# ============================================================================
#  Chapter 8 — The Effective Potential and Symmetry Breaking
# ============================================================================

# --- Chapter 8: the effective potential and symmetry breaking -----------------
# Natural units ħ = c = 1. Field values and masses in one unit (any: GeV, or
# units of the renormalization scale μ); potentials in unit⁴. Euclidean
# conventions: V_eff(φ) = Γ[φ]/(volume) for constant φ.



def cw_one_loop(m2, mu=1.0, c=1.5):
    """One-loop Coleman–Weinberg contribution of ONE real bosonic degree of
    freedom with field-dependent mass² m2, in MS-bar:
        V₁ = m⁴/(64π²) [ln(m²/μ²) − c],
    c = 3/2 for scalars (and fermions), 5/6 for gauge bosons in dimensional
    regularization. Multiply by the number of degrees of freedom (negative for
    fermions). m2 in unit², mu in unit; returns unit⁴. For m2 < 0 the result is
    complex (principal branch, Im V₁ = +m⁴/(64π)). Vectorized."""
    m2 = np.asarray(m2)
    if np.any(np.real(m2) < 0):
        m2 = m2.astype(complex)
    with np.errstate(divide="ignore", invalid="ignore"):
        v = m2**2 / (64 * np.pi**2) * (np.log(m2 / mu**2) - c)
    return np.where(m2 == 0, 0.0, v)


def scalar_qed_potential(phi, e, lam, mu=1.0):
    """One-loop effective potential of massless scalar QED (Coleman–Weinberg
    1973) in MS-bar, for the real radial field φ = √2|Φ| ≥ 0:
        V = λφ⁴/4! + 3 × V₁(m_V² = e²φ², c = 5/6).
    The scalar loops are O(λ²) ~ O(e⁸) and are dropped. The potential depends on
    the field components (φ₁, φ₂) of Φ = (φ₁ + iφ₂)/√2 only through φ² = φ₁² + φ₂².
    φ, mu in one unit; V in unit⁴. Vectorized over φ."""
    r2 = np.asarray(phi, dtype=float) ** 2
    return lam * r2**2 / 24 + 3 * np.real(cw_one_loop(e**2 * r2, mu, 5.0 / 6.0))


def _ch08_derivative(f, x, h):
    return (f(x + h) - f(x - h)) / (2 * h)


def scalar_qed_masses(e, lam, mu=1.0):
    """Radiative symmetry breaking in massless scalar QED: the minimum v of
    scalar_qed_potential (root of dV/dφ, numerically), the scalar mass²
    m_S² = V''(v) by finite differences, and the vector mass² m_V² = e²v².
    Returns (v, m_S², m_V²) in unit, unit², unit²."""
    V = lambda p: float(scalar_qed_potential(p, e, lam, mu))
    # dV/dφ = φ³ g(φ) with g monotonic in ln φ; bracket the nonzero root
    g = lambda lp: _ch08_derivative(V, np.exp(lp), 1e-6 * np.exp(lp)) / np.exp(3 * lp)
    lv = optimize.brentq(g, np.log(mu / e) - 40, np.log(mu / e) + 40, xtol=1e-14)
    v = float(np.exp(lv))
    h = 1e-3 * v
    ms2 = (V(v + h) - 2 * V(v) + V(v - h)) / h**2
    return v, ms2, (e * v) ** 2


def potential_hessian(potential, x, step=1e-4):
    """Hessian ∂²V/∂φ_a∂φ_b of a scalar function of a field vector x by central
    differences (relative step). Returns (matrix, ascending eigenvalues); the
    eigenvalues are the masses² of the fluctuations about x (unit² for V in
    unit⁴ and φ in unit)."""
    x = np.asarray(x, dtype=float)
    n = x.size
    h = step * max(1.0, float(np.max(np.abs(x))))
    hess = np.empty((n, n))
    for a in range(n):
        for b in range(n):
            ea, eb = np.eye(n)[a] * h, np.eye(n)[b] * h
            hess[a, b] = (potential(x + ea + eb) - potential(x + ea - eb)
                          - potential(x - ea + eb) + potential(x - ea - eb)) / (4 * h * h)
    hess = 0.5 * (hess + hess.T)
    return hess, np.sort(linalg.eigvalsh(hess))


def _ch08_double_well(phi):
    return -0.5 * phi**2 + 0.25 * phi**4


_CH08_GRID = np.linspace(-4.0, 4.0, 40001)


def _ch08_moments(J, n):
    f = -n * _ch08_double_well(_CH08_GRID) + J * _CH08_GRID
    fmax = f.max()
    w = np.exp(f - fmax)
    dx = _CH08_GRID[1] - _CH08_GRID[0]
    z = np.sum(w) * dx
    mean = np.sum(w * _CH08_GRID) * dx / z
    var = np.sum(w * (_CH08_GRID - mean) ** 2) * dx / z
    return fmax + np.log(z), mean, var


def double_well_effective_action_0d(phi_c, n):
    """Exact effective action of the zero-dimensional 'field theory'
    Z(J) = ∫dφ exp(−N s(φ) + Jφ), s(φ) = −φ²/2 + φ⁴/4 (minima at ±1, s = −1/4),
    by Legendre transform: W = ln Z, φ_c = W'(J), Γ(φ_c) = Jφ_c − W(J).
    N plays the role of the volume (or 1/ħ). Returns (Γ/N, Γ''(φ_c)/N) with
    Γ'' = 1/W''(J) > 0: Γ is convex. Dimensionless; |φ_c| < 1.5."""
    J = optimize.brentq(lambda j: _ch08_moments(j, n)[1] - phi_c, -60.0 * n, 60.0 * n, xtol=1e-13)
    w, _, var = _ch08_moments(J, n)
    return (J * phi_c - w) / n, 1.0 / (var * n)


def double_well_one_loop_action_0d(phi, n):
    """Loop expansion of the same Γ to one loop: N s(φ) + ½ ln(N s''(φ)/2π),
    divided by N. Complex where s''(φ) = 3φ² − 1 < 0 (|φ| < 1/√3)."""
    phi = np.asarray(phi, dtype=float)
    s2 = (3 * phi**2 - 1).astype(complex)
    return _ch08_double_well(phi) + 0.5 * np.log(n * s2 / (2 * np.pi)) / n


# ============================================================================
#  Chapter 9 — Gauge Theories, Ghosts and BRST
# ============================================================================

# --- Chapter 9: Gauge theories, ghosts and BRST -------------------------------
#  Lie-algebra data of SU(N) (dimensionless), and a two-variable model of
#  gauge fixing with Faddeev–Popov determinants and Gribov copies.


def gell_mann_matrices():
    """The eight Gell-Mann matrices λ¹…λ⁸ of SU(3), shape (8, 3, 3), in the
    standard order (λ¹, λ², λ³ Pauli in the (1, 2) block; λ⁴, λ⁵ in the (1, 3)
    block; λ⁶, λ⁷ in the (2, 3) block; λ⁸ diagonal), normalized
    Tr(λᵃλᵇ) = 2δᵃᵇ. Note: sun_generators(3) spans the same algebra as
    gell_mann_matrices()/2 but orders the generators differently, so the
    individual f^{abc} labels differ between the two. Dimensionless."""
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
    symmetric then the antisymmetric matrix (pairs in the order (1,2), (1,3),
    …, (2,3), …), then the N−1 diagonal ones. This is NOT the standard
    Gell-Mann order for N = 3: sun_generators(3) is gell_mann_matrices()/2
    permuted as (λ¹, λ², λ⁴, λ⁵, λ⁶, λ⁷, λ³, λ⁸)/2, so traces, Casimirs and the
    norm of f^{abc} agree but individual f^{abc} entries are labelled
    differently. Use gell_mann_matrices()/2 for the textbook f^{123} = 1,
    f^{458} = √3/2. Dimensionless."""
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


# ============================================================================
#  Chapter 10 — Asymptotic Freedom and Running in QCD
# ============================================================================

# --- Chapter 10: Asymptotic freedom and running in QCD -----------------------
#  Natural units; energies in GeV. Couplings α_s = g²/4π in the MS-bar scheme.
#  β-function convention: with a = α_s/(4π),
#      da/d ln μ² = −β₀a² − β₁a³ − β₂a⁴ − β₃a⁵,
#  so that at one loop μ dα_s/dμ = −(β₀/2π) α_s².

M_Z_GEV = 91.1876                 # Z mass (PDG), GeV
ALPHA_S_MZ = 0.118                # α_s(M_Z), MS-bar, 5 flavours (PDG world average ≈ 0.118)
M_CHARM_GEV = 1.27                # MS-bar m_c(m_c), GeV: the 3 ↔ 4 flavour threshold
M_BOTTOM_GEV = 4.18               # MS-bar m_b(m_b), GeV: the 4 ↔ 5 flavour threshold
M_TOP_GEV = 172.5                 # top pole mass, GeV: the 5 ↔ 6 flavour threshold
M_TAU_GEV = sc.physical_constants["tau mass energy equivalent in MeV"][0] / 1e3
M_MU_GEV = sc.physical_constants["muon mass energy equivalent in MeV"][0] / 1e3
M_E_GEV = sc.physical_constants["electron mass energy equivalent in MeV"][0] / 1e3


def qcd_beta0(n_f, n_c=3):
    """One-loop coefficient β₀ = (11 C_A − 4 T_F n_f)/3 for SU(n_c) with n_f
    Dirac quark flavours in the fundamental (C_A = n_c, T_F = ½);
    β₀ = 11 − 2n_f/3 for QCD. Positive β₀ means asymptotic freedom. Vectorized."""
    return (11 * n_c - 2 * np.asarray(n_f, dtype=float)) / 3


def qcd_beta_coefficients(n_f):
    """(β₀, β₁, β₂, β₃) of QCD (n_c = 3) in the MS-bar scheme, in the
    a = α_s/4π convention above (β₂, β₃: Tarasov–Vladimirov–Zharkov 1980;
    van Ritbergen–Vermaseren–Larin 1997). Dimensionless."""
    z3 = special.zeta(3)
    b0 = 11 - 2 * n_f / 3
    b1 = 102 - 38 * n_f / 3
    b2 = 2857 / 2 - 5033 * n_f / 18 + 325 * n_f**2 / 54
    b3 = (149753 / 6 + 3564 * z3 - (1078361 / 162 + 6508 * z3 / 27) * n_f
          + (50065 / 162 + 6472 * z3 / 81) * n_f**2 + 1093 * n_f**3 / 729)
    return b0, b1, b2, b3


def alpha_s_one_loop(q, alpha_ref, q_ref, n_f):
    """Closed-form one-loop running at fixed n_f:
    1/α_s(Q) = 1/α_s(Q_ref) + (β₀/2π) ln(Q/Q_ref). Q in GeV. Vectorized in q."""
    return 1.0 / (1.0 / alpha_ref + qcd_beta0(n_f) / (2 * np.pi) * np.log(np.asarray(q) / q_ref))


def lambda_qcd_one_loop(alpha, q, n_f):
    """One-loop Λ_QCD (GeV): α_s(Q) = 4π/(β₀ ln(Q²/Λ²)) ⇒ Λ = Q exp(−2π/(β₀ α_s(Q)))."""
    return q * np.exp(-2 * np.pi / (qcd_beta0(n_f) * alpha))


def lambda_qcd_two_loop(alpha, q, n_f):
    """Two-loop Λ_QCD (GeV), defined by the exact two-loop relation
    ln(Q²/Λ²) = 1/(β₀a) + (β₁/β₀²) ln(β₀²a/(β₀ + β₁a)),  a = α_s(Q)/4π,
    whose large-Q expansion is the standard a = 1/(β₀L) − β₁ ln L/(β₀³L²)."""
    b0, b1, _, _ = qcd_beta_coefficients(n_f)
    a = alpha / (4 * np.pi)
    big_l = 1 / (b0 * a) + b1 / b0**2 * np.log(b0**2 * a / (b0 + b1 * a))
    return q * np.exp(-big_l / 2)


def n_flavours(q):
    """Number of active quark flavours at scale Q (GeV), with thresholds at
    m_c(m_c), m_b(m_b) and m_t."""
    return 3 + (q >= M_CHARM_GEV) + (q >= M_BOTTOM_GEV) + (q >= M_TOP_GEV)


def alpha_s_run(q, alpha_ref=ALPHA_S_MZ, q_ref=M_Z_GEV, loops=1):
    """α_s(Q) from α_s(Q_ref) by integrating the 'loops'-loop β function
    (1 ≤ loops ≤ 4) numerically in ln μ², changing n_f at the quark
    thresholds with α_s continuous there (exact at one loop; at higher loops
    the MS-bar matching adds O(α_s³) steps, about 0.08 % at m_b and 0.2 % at
    m_c). Q in GeV; scalar
    or array."""
    def one(qq):
        edges = [M_CHARM_GEV, M_BOTTOM_GEV, M_TOP_GEV]
        lo, hi = sorted((q_ref, qq))
        pts = [q_ref] + [m for m in (edges if qq > q_ref else edges[::-1]) if lo < m < hi] + [qq]
        a = alpha_ref / (4 * np.pi)
        for start, stop in zip(pts[:-1], pts[1:]):
            nf = n_flavours(np.sqrt(start * stop))
            b = qcd_beta_coefficients(nf)[:loops]

            def rhs(_t, y, b=b):
                return [-sum(bk * y[0] ** (k + 2) for k, bk in enumerate(b))]
            sol = integrate.solve_ivp(rhs, (2 * np.log(start), 2 * np.log(stop)), [a],
                                            method="DOP853", rtol=1e-12, atol=1e-15)
            a = sol.y[0, -1]
        return 4 * np.pi * a
    if np.ndim(q) == 0:
        return float(one(float(q)))
    return np.array([one(float(x)) for x in np.ravel(q)]).reshape(np.shape(q))


def qed_inverse_alpha_leptonic(q):
    """One-loop 1/α(Q) of QED with only the three charged leptons running
    (on-shell α(0) = ALPHA, step thresholds at the lepton masses):
    1/α(Q) = 1/α − (2/3π) Σ_ℓ ln(Q/m_ℓ) for Q > m_ℓ. Q in GeV. Vectorized."""
    q = np.asarray(q, dtype=float)
    out = np.full(q.shape, 1 / ALPHA)
    for m in (M_E_GEV, M_MU_GEV, M_TAU_GEV):
        out = out - 2 / (3 * np.pi) * np.log(np.maximum(q / m, 1.0))
    return out


# ============================================================================
#  Chapter 11 — Anomalies, Instantons and Topology
# ============================================================================

# --- Chapter 11: Anomalies, instantons and topology --------------------------
#  π⁰ → γγ in natural units (masses in MeV, widths in eV); Standard-Model
#  anomaly sums in exact rational arithmetic; the double-well instanton in
#  model units ħ = m = 1; winding numbers of lattice U(1) fields (radians).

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


# ============================================================================
#  Chapter 12 — Lattice Field Theory
# ============================================================================

# --- Chapter 12: Lattice field theory ------------------------------------------
#  Lattice units (a = 1) throughout: couplings β, temperatures T in units of
#  J/k_B, energies per site in units of J. Every Monte Carlo routine takes a
#  seed for np.random.default_rng.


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
        return special.ive(1, beta) / special.ive(0, beta)
    b = beta.reshape(1, -1)
    n = np.arange(-40, 41)[:, None]
    i_n = special.ive(n, b)                         # e^{−β} I_n(β)
    di_n = 0.5 * (special.ive(n - 1, b) + special.ive(n + 1, b))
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
    model by summing all 2^(L²) states (L ≤ 4; L = 5 needs ~15 GB). T scalar."""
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
    (the automatic windowing of Madras and Sokal 1988, with c = window). `series` is one chain, or (chains, n): the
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
    plateaus at the true error ≈ σ√(2τ_int/N) once blocks outlast τ_int. By
    default levels = ⌊log₂ n⌋ − 5, so the last level still has between 64
    and 128 blocks per chain (fewer would make the error estimate itself too
    noisy); pass `levels` to override."""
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
