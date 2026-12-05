from scipy import integrate, special

# --- Chapter 4: correlators, the commutator and propagators -------------------
# Natural units ħ = c = 1; t, r in 1/m when m = 1. D(x) = ⟨0|φ(x)φ(0)|0⟩.


def wightman_function(t, r, m):
    """D(t, r) = ⟨0|φ(t, x)φ(0)|0⟩ of the free scalar of mass m > 0 (natural units):
    m K₁(m s)/(4π² s), s = √(r² − t²). Exact for spacelike (t, r); for complex
    t = t − iε it is the regulated function, analytic in the lower half t-plane."""
    t = np.asarray(t, dtype=complex)
    s = np.sqrt(r**2 - t**2)
    return m * special.kv(1, m * s) / (4 * np.pi**2 * s)


def wightman_equal_time_numeric(r, m):
    """D(0, r) by numerical k-integration: (1/(4π² r)) ∫₀^∞ (p/E) sin(pr) dp, with
    E = √(p² + m²). The massless part ∫ sin(pr) dp = 1/r (Abel limit) is done
    analytically and the decaying rest, ∫ (p/E − 1) sin(pr) dp, by QUADPACK's
    Fourier quadrature (QAWF)."""
    rest, _ = integrate.quad(lambda p: p / np.sqrt(p * p + m * m) - 1.0, 0.0, np.inf,
                             weight="sin", wvar=r, limlst=200)
    return (1.0 / r + rest) / (4 * np.pi**2 * r)


def pauli_jordan_numeric(t, r, m, eps):
    """⟨0|[φ(t, x), φ(0)]|0⟩ regulated by e^{−εE}, by numerical k-integration:
    −2i ∫ d³p/((2π)³ 2E) e^{ip·x} sin(Et) e^{−εE}. Equals D(t − iε, r) − D(−t − iε, r)."""
    f = lambda p: -1j * np.sin(np.sqrt(p**2 + m**2) * t) * np.exp(-eps * np.sqrt(p**2 + m**2)) \
        / np.sqrt(p**2 + m**2)
    return radial_fourier_3d(f, r, pmax=45.0 / eps)


def pauli_jordan(t, r, m):
    """The ε → 0 commutator ⟨0|[φ(t, x), φ(0)]|0⟩ off the light cone: zero for
    r > |t|, and +i sgn(t) m J₁(mσ)/(4πσ), σ = √(t² − r²), inside it."""
    t, r = np.asarray(t, float), np.asarray(r, float)
    sigma = np.sqrt(np.maximum(t**2 - r**2, 1e-300))
    inside = 1j * np.sign(t) * m * special.j1(m * sigma) / (4 * np.pi * sigma)
    return np.where(t**2 > r**2, inside, 0.0 + 0.0j)


def mode_propagator(t, omega, eps, kind="feynman"):
    """Closed-form Green's functions of one field mode, G(t) = ∫ dk₀/(2π) e^{−ik₀t} G̃(k₀),
    at finite ε (natural units; ε has units of ω² for feynman, of ω otherwise):
      feynman  G̃ = i/(k₀² − ω² + iε)     → e^{−iω'|t|}/(2ω'),  ω' = √(ω² − iε)
      retarded G̃ = i/((k₀ + iε)² − ω²)   → −i θ(t) e^{−εt} sin(ωt)/ω
      advanced G̃ = i/((k₀ − iε)² − ω²)   → +i θ(−t) e^{εt} sin(ωt)/ω.
    All three satisfy (d²/dt² + ω²) G = −i δ(t) as ε → 0."""
    t = np.asarray(t, dtype=float)
    if kind == "feynman":
        w = np.sqrt(omega**2 - 1j * eps)
        return np.exp(-1j * w * np.abs(t)) / (2 * w)
    if kind == "retarded":
        return np.where(t > 0, -1j * np.exp(-eps * np.abs(t)) * np.sin(omega * t) / omega, 0.0)
    if kind == "advanced":
        return np.where(t < 0, 1j * np.exp(-eps * np.abs(t)) * np.sin(omega * t) / omega, 0.0)
    raise ValueError(kind)


def mode_propagator_numeric(t, omega, eps, kind="feynman"):
    """The same Green's function by numerical k₀-integration along the real axis,
    with no contour: QUADPACK on [−K, K] (the near-poles at ±ω flagged) plus the
    1/k₀² tails by Fourier quadrature (QAWF). t is a float."""
    if kind == "feynman":
        gt = lambda k: 1j / (k * k - omega**2 + 1j * eps)
    else:
        s = 1j * eps if kind == "retarded" else -1j * eps
        gt = lambda k: 1j / ((k + s) ** 2 - omega**2)
    cut = 4.0 * omega + 10.0

    def fourier(part, trig):        # ∫_{−∞}^{∞} part(G̃(k)) trig(kt) dk
        g = lambda k: part(gt(k))
        mid, _ = integrate.quad(lambda k: g(k) * trig(k * t), -cut, cut, points=[-omega, omega],
                                limit=500, epsabs=1e-13, epsrel=1e-12)
        if t == 0.0:
            return mid + 2 * integrate.quad(lambda k: 0.5 * (g(k) + g(-k)), cut, np.inf)[0] \
                if trig is np.cos else mid
        w = "cos" if trig is np.cos else "sin"
        right = integrate.quad(g, cut, np.inf, weight=w, wvar=abs(t))[0]
        left = integrate.quad(lambda k: g(-k), cut, np.inf, weight=w, wvar=abs(t))[0]
        sign = 1.0 if (trig is np.cos or t > 0) else -1.0
        return mid + sign * (right + (left if trig is np.cos else -left))

    cos_part = fourier(np.real, np.cos) + 1j * fourier(np.imag, np.cos)
    sin_part = fourier(np.real, np.sin) + 1j * fourier(np.imag, np.sin)
    return (cos_part - 1j * sin_part) / (2 * np.pi)
