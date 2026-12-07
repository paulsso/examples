import re,glob
def wc(s): return len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", s)))
R=[
("""Every earlier chapter of this book has done quantum mechanics with operators and states: a Hamiltonian, its eigenvectors, and the unitary `e^{−iHt/ħ}` that moves a state forward in time. Feynman (1948) found a second formulation that is completely equivalent and looks nothing like the first.""",
"""The earlier chapters did quantum mechanics with operators and states. Feynman (1948) found an equivalent formulation that looks nothing like it."""),
("""The idea pays off in three ways, and the chapter follows them. First, it turns the semiclassical physics of [Chapter 7](07-wkb.md) into a picture: the WKB phase and its mysterious `π/4` are the stationary phase of the sum over paths, and the Maslov phase is what happens when a family of paths focuses. Second, it treats quadratic Lagrangians exactly, and we derive the oscillator kernel of Mehler with its prefactor (the Van Vleck determinant) and its phase jumps at the focal points. Third, a rotation to imaginary time turns the oscillating phases into positive Boltzmann weights.""",
"""The idea pays off in three ways. It turns the semiclassical physics of Chapter 7 into a picture: the WKB `π/4` is the stationary phase of the sum over paths, and the Maslov phase is what happens when a family of paths focuses. It treats quadratic Lagrangians exactly, giving Mehler's oscillator kernel with its Van Vleck prefactor and its phase jumps. And a rotation to imaginary time turns the phases into positive Boltzmann weights."""),
("""As the damping is removed, the phase creeps to exactly `±π/4` and the modulus to `√π`. The sign of the phase is the sign of `a`, the curvature of the exponent. A Gaussian integral over an oscillating phase contributes `e^{+iπ/4}` when the phase curves upward and `e^{−iπ/4}` when it curves downward.""",
"""As the damping is removed, the phase creeps to exactly `±π/4` and the modulus to `√π`: an oscillating Gaussian integral contributes `e^{+iπ/4}` when its phase curves upward and `e^{−iπ/4}` when it curves downward."""),
("""Write `t₁ = s`, `t₂ = t − s`. The exponent of the integrand is `(im/2ħ)[(x_b − y)²/t₂ + (y − x_a)²/t₁]`. Its `y²` coefficient is `(im/2ħ)(1/t₁ + 1/t₂) = (im/2ħ)(t/(t₁t₂))`. Completing the square, the minimum over `y` lies at the point `y* = (t₂x_a + t₁x_b)/t` of the straight line from `x_a` to `x_b`, and the value of the exponent there is `im(x_b − x_a)²/(2ħt)`.""",
"""Write `t₁ = s`, `t₂ = t − s`. The exponent `(im/2ħ)[(x_b − y)²/t₂ + (y − x_a)²/t₁]` has `y²` coefficient `(im/2ħ)(t/(t₁t₂))`. Its stationary point `y* = (t₂x_a + t₁x_b)/t` lies on the straight line from `x_a` to `x_b`, where the exponent is `im(x_b − x_a)²/(2ħt)`."""),
("""Expand both sides to second order: `e^{A}e^{B} = 1 + A + B + A²/2 + AB + B²/2 + …`, while `e^{A + B + C} = 1 + A + B + C + (A + B)²/2 + …`, whose second-order part is `(A² + AB + BA + B²)/2 + C`. Matching requires `C = (AB − BA)/2 = [A, B]/2`.""",
"""To second order, `e^{A}e^{B} = 1 + A + B + A²/2 + AB + B²/2`, while `e^{A + B + C} = 1 + A + B + C + (A² + AB + BA + B²)/2`. Matching requires `C = [A, B]/2`."""),
("""Each interior point appears in two kinetic terms, `(x_k − x_{k−1})²/(2ε) + (x_{k+1} − x_k)²/(2ε)`, giving `2/ε` on the diagonal and `−1/ε` beside it. Each `V(x_k) = x_k²/2` appears with weight `ε/2` in two slices, giving `−ε` on the diagonal.""",
"""Each interior point appears in two kinetic terms, giving `2/ε` on the diagonal and `−1/ε` beside it, and in two potential terms of weight `ε/2`, giving `−ε` on the diagonal."""),
("""As a global phase on a single oscillator the sign is unobservable. It is observable when the oscillator is one arm of an interferometer whose other arm does not oscillate: then the `−1`, two Maslov phases of `−π/2`, shifts the fringes by half a fringe spacing.""",
"""As a global phase the sign is unobservable, but in an interferometer whose other arm does not oscillate the `−1` (two Maslov phases of `−π/2`) shifts the fringes by half a spacing."""),
("""The phrase "integral over all paths" suggests a measure on the space of paths. For the Euclidean path integral there is one: the free part `e^{−S_E}` with its normalization is the Wiener measure of Brownian motion, a genuine probability measure, and the Feynman–Kac formula is a theorem. For the real-time path integral there is not.""",
"""For the Euclidean path integral there is a measure on the space of paths: the free part of `e^{−S_E}` is the Wiener measure of Brownian motion, and the Feynman–Kac formula is a theorem. For the real-time path integral there is none."""),
("""The prefactor has a classical meaning. `−∂S_cl/∂x_a = p_a` is the initial momentum, so `∂²S_cl/∂x_a∂x_b = −∂p_a/∂x_b`: it measures how the end point moves when the initial momentum is varied. A large value means that a wide fan of initial momenta lands in a small interval of `x_b`, and the amplitude there is large.""",
"""Since `−∂S_cl/∂x_a = p_a`, the prefactor is `|∂p_a/∂x_b|`: a large value means that a wide fan of initial momenta lands in a small interval of `x_b`, and the amplitude there is large."""),
("""For a quadratic Lagrangian the expansion of `S[x_cl + η]` stops at second order, and the second-order term involves only `η`, because the coefficients of `η̇²` and `η²` are constants.""",
"""For a quadratic Lagrangian `S[x_cl + η]` stops at second order, with constant coefficients of `η̇²` and `η²`."""),
("""Where does the sliced product get the phase from? In `time_sliced_kernel` each Fresnel integral contributes `√(iπħ/A)` with the principal root. As `t` grows past `π/ω`, one of the coefficients `A` in the chain passes through zero and changes sign. The principal root then switches""",
"""In `time_sliced_kernel` each Fresnel integral contributes `√(iπħ/A)` with the principal root. As `t` grows past `π/ω`, one coefficient `A` in the chain changes sign, and the root switches"""),
]
done=set()
for p in sorted(glob.glob('part[1-4].md')):
    s=open(p).read(); b0=wc(s)
    for i,(a,b) in enumerate(R):
        if a in s: s=s.replace(a,b); done.add(i)
    open(p,'w').write(s); print(p,b0,wc(s))
print([i for i in range(len(R)) if i not in done])
