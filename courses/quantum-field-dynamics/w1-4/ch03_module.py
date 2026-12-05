# --- Chapter 3: Perturbation theory from the generating functional ----------
import math
from fractions import Fraction

from scipy import optimize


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
