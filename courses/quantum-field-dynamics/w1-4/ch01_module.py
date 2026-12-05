# --- Chapter 1: Path integrals for fields --------------------------------------
from math import factorial

from scipy import special


def gaussian_integral_closed(a_matrix, source=None):
    """Closed form of the N-dimensional Gaussian integral (dimensionless):
        ∫ dᴺx exp(−½ xᵀAx + Jᵀx) = (2π)^{N/2} (det A)^{−1/2} exp(½ JᵀA⁻¹J).
    A must be symmetric positive definite; `source` is J (default 0)."""
    a = np.asarray(a_matrix, dtype=float)
    n = a.shape[0]
    j = np.zeros(n) if source is None else np.asarray(source, dtype=float)
    sign, logdet = np.linalg.slogdet(a)
    if sign <= 0:
        raise ValueError("A must be positive definite")
    return float((2 * np.pi) ** (n / 2) * np.exp(-0.5 * logdet + 0.5 * j @ linalg.solve(a, j)))


def gaussian_integral_grid(a_matrix, source=None, half_width=10.0, points=61):
    """The same integral by brute force: the trapezoid rule on a tensor-product
    grid of `points` nodes per axis on [−half_width, half_width]^N
    (dimensionless; fine for N ≤ 3). Returns (Z, mean, second) where
    mean[i] = ⟨x_i⟩ and second[i, j] = ⟨x_i x_j⟩ under the normalized weight."""
    a = np.asarray(a_matrix, dtype=float)
    n = a.shape[0]
    j = np.zeros(n) if source is None else np.asarray(source, dtype=float)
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
    same tensor-product trapezoid rule (dimensionless)."""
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
