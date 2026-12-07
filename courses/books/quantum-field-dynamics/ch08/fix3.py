p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/08-effective-potential.md'
s=open(p).read()
def rep(a,b):
    global s
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
rep("Chapter 7 met the same ideas in Landau theory, where the free energy as a function of the magnetization plays the role of `V_eff`; Chapter 9 needs the gauge-boson loop count used here.",
    "Chapter 7's mean-field theory is the saddle point of the same `Γ` for the Ising model, and its fluctuation corrections are the loops computed here; Chapter 9 explains the ghosts that a general gauge adds to the vector loop.")
rep("MS-bar removes the combination `1/ε − γ + ln 4π` (with a counterterm proportional to `m²`, hence to `φ²` and `λφ²`, of the forms already in the Lagrangian). What remains is",
    "MS-bar removes the combination `1/ε − γ + ln 4π`. After integration over `m²` the removed pole is proportional to `m⁴(φ)`, a constant plus a `φ²` plus a `φ⁴` term, so the counterterms that remove it have the form of terms already in the Lagrangian (Exercise 8.5). What remains is")
rep("The same number must come from the third derivative of `cw_one_loop` with respect to `m²`, since `d³/dφ⁶`-terms of `V₁(m₀² + λφ²/2)` are `(λ/2)³ V₁'''(m₀²)/3!`:",
    "The same number must come from the third derivative of `cw_one_loop` with respect to `m²`, since the `φ⁶` term of `V₁(m₀² + λφ²/2)` is `(λ/2)³V₁'''(m₀²)φ⁶/3!`:")
rep("each of which is a `λφ⁴/4!` vertex with two legs attached to the constant background (`4!/(2!·2!)` ways to choose them, times `1/4!`, times `φ²`, gives `λφ²/4`, and the two orientations of the pair of internal legs give `λφ²/2`).",
    "each of which is a `λφ⁴/4!` vertex with two of its legs on the constant background. Choosing those two legs in `(4 choose 2) = 6` ways turns `(λ/4!)(φ + η)⁴` into `(λ/4)φ²η² = ½(λφ²/2)η²`, a mass insertion `λφ²/2` in the quadratic form of `η`.")
rep("In zero dimensions there is no momentum integral, and the same derivation gives `Γ₁ = ½ ln(S''(φ)/2π)` (the `2π` depends on the normalization of the measure), which is the column `S + (ħ/2) ln S''` of Example 8.1.",
    "In zero dimensions there is no momentum integral, and the same derivation gives `Γ₁ = ½ ln S''(φ)` with the normalized measure `dx/√(2πħ)` of Example 8.1 (its column `S + (ħ/2) ln S''`), or `½ ln(S''/2π)` with the bare measure `dx` used in Sub chapter 8.3.")
rep("It is an `ε × (1/ε)` effect, a finite piece born from a divergence, of the same family as the anomalies of Chapter 11.",
    "It is an `ε × (1/ε)` effect, a finite piece left behind by a regulator as it is removed, the kind of effect that Chapter 11 meets as the anomaly.")
rep("The Grassmann Gaussian gives `det(∂̸ + m_f)`, the power `+1`, where a real boson gives `det^{−1/2}`; `ln det(∂̸ + m) = ½ ln det(−∂² + m²)` per spinor component pair, and the four components of a Dirac spinor give `n_dof = 4` with an overall minus sign relative to a boson.",
    "The Grassmann Gaussian gives `det(∂̸ + m_f)` to the power `+1`, so `Γ₁ = −ln det(∂̸ + m_f)`, where a real boson gives `+½ ln det(−∂² + m²)`. Since `(∂̸ + m)(−∂̸ + m) = −∂² + m²` and both factors have the same determinant, `ln det(∂̸ + m) = ½ ln det[(−∂² + m²)·1₄] = 4 × ½ ln det(−∂² + m²)`: four bosonic units with a minus sign.")
open(p,'w').write(s)
