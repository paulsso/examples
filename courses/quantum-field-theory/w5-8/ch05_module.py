# --- Chapter 5: interacting fields, Wick's theorem, Feynman diagrams ---------
import functools
import itertools
import math
from fractions import Fraction

from scipy import integrate, special


def phi4_zero_dim_coefficient(n):
    """Coefficient c_n of λⁿ in the zero-dimensional φ⁴ "partition function"
    Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!}/√(2π) = Σ c_n λⁿ, as an exact Fraction:
    c_n = (−1)ⁿ (4n − 1)!! / (4!ⁿ n!). Dimensionless."""
    n = int(n)
    double_fact = 1
    for k in range(4 * n - 1, 0, -2):
        double_fact *= k
    return Fraction((-1) ** n * double_fact, 24**n * math.factorial(n))


def phi4_zero_dim_partition(lam):
    """Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!}/√(2π) by adaptive quadrature (λ ≥ 0).
    Dimensionless; vectorized over λ."""
    def one(l):
        f = lambda x: math.exp(-0.5 * x * x - l * x**4 / 24.0)
        val, _ = integrate.quad(f, -np.inf, np.inf, epsabs=1e-14, epsrel=1e-13)
        return val / math.sqrt(2 * math.pi)
    return np.vectorize(one, otypes=[float])(lam)


def phi4_zero_dim_partition_bessel(lam):
    """The same Z(λ) in closed form, λ > 0:
    Z = ½√(12/λ) e^{3/(4λ)} K_{1/4}(3/(4λ)) / √(2π). Dimensionless; vectorized."""
    lam = np.asarray(lam, dtype=float)
    z = 3.0 / (4.0 * lam)
    return 0.5 * np.sqrt(12.0 / lam) * special.kve(0.25, z) / math.sqrt(2 * math.pi)


def phi4_zero_dim_partial_sums(lam, n_max):
    """Partial sums S_N = Σ_{n=0}^{N} c_n λⁿ for N = 0 … n_max (array of length
    n_max + 1). Dimensionless."""
    terms = np.array([float(phi4_zero_dim_coefficient(n)) * lam**n for n in range(n_max + 1)])
    return np.cumsum(terms)


def phi4_optimal_truncation(lam, n_max=60):
    """Optimal truncation of the asymptotic series: the order n* of the smallest
    term |c_n λⁿ| (n ≥ 1), that term, and the partial sum S_{n*−1} that stops
    just before it. Returns (n_star, smallest_term, partial_sum)."""
    terms = np.array([abs(float(phi4_zero_dim_coefficient(n))) * lam**n for n in range(n_max + 1)])
    n_star = int(np.argmin(terms[1:]) + 1)
    return n_star, float(terms[n_star]), float(phi4_zero_dim_partial_sums(lam, n_star - 1)[-1])


def _wick_matchings(items):
    """All perfect matchings (Wick contractions) of a list of field labels."""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for i in range(len(rest)):
        for tail in _wick_matchings(rest[:i] + rest[i + 1:]):
            yield [(first, rest[i])] + tail


@functools.lru_cache(maxsize=None)
def _phi4_wick_classes(n_vertices, n_external):
    """Cached core of phi4_wick_diagrams: ((canonical edges, count), …),
    largest count first."""
    # node ids: externals 0 … E−1, vertices E … E+n−1; one entry per field
    fields = list(range(n_external)) + [n_external + v for v in range(n_vertices) for _ in range(4)]
    names = [f"e{i}" for i in range(n_external)] + [f"v{v}" for v in range(n_vertices)]
    relabel = [list(range(n_external)) + [n_external + q for q in p]
               for p in itertools.permutations(range(n_vertices))]
    classes = {}
    for matching in _wick_matchings(list(range(len(fields)))):
        pairs = [(fields[a], fields[b]) for a, b in matching]
        key = min(tuple(sorted((min(r[a], r[b]), max(r[a], r[b])) for a, b in pairs)) for r in relabel)
        classes[key] = classes.get(key, 0) + 1
    out = [(tuple((names[a], names[b]) for a, b in key), count) for key, count in classes.items()]
    return tuple(sorted(out, key=lambda kv: (-kv[1], kv[0])))


def phi4_wick_diagrams(n_vertices, n_external):
    """Enumerate every Wick contraction of ⟨φ(x₁)…φ(x_E) (φ⁴)ⁿ⟩ and group the
    contractions into Feynman diagrams (graphs with labelled external points
    and unlabelled vertices). Returns a list of dicts, one per diagram:
      'edges'     — the canonical multigraph, tuple of (a, b) with 'e0', … for
                    external points and 'v0', … for vertices;
      'count'     — number of contractions giving this diagram;
      'weight'    — count/(4!ⁿ n!) as a Fraction = 1/S (S the symmetry factor);
      'connected' — True if the graph is connected;
      'vacuum_free' — True if every vertex is joined to an external point.
    Practical for 4n + E ≤ 14."""
    classes = _phi4_wick_classes(int(n_vertices), int(n_external))
    norm = 24**n_vertices * math.factorial(n_vertices)
    out = []
    for edges, count in classes:
        nodes = {f"e{i}" for i in range(n_external)} | {f"v{v}" for v in range(n_vertices)}
        adj = {x: set() for x in nodes}
        for a, b in edges:
            adj[a].add(b)
            adj[b].add(a)

        def component(start):
            seen, stack = {start}, [start]
            while stack:
                for y in adj[stack.pop()]:
                    if y not in seen:
                        seen.add(y)
                        stack.append(y)
            return seen
        start = "e0" if n_external else "v0"
        connected = component(start) == nodes if nodes else True
        reach = set().union(*(component(f"e{i}") for i in range(n_external))) if n_external else set()
        vacuum_free = all(f"v{v}" in reach for v in range(n_vertices))
        out.append({"edges": edges, "count": count, "weight": Fraction(count, norm),
                    "connected": connected, "vacuum_free": vacuum_free})
    return out
