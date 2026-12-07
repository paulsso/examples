p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/05-phi4-renormalization.md'; s=open(p).read()
rep=[
("Each bubble has `D = 4 − 2·2 = 0`, a logarithmic divergence, and the divergence is the same constant in every channel because it comes from the region `k → ∞` where the external momentum is negligible. One counterterm `δ_λ` therefore removes all three: that is renormalizability at work, as Example 5.1 promised.",
 "Each bubble has `D = 0`, a logarithmic divergence, and the divergence is the same constant in every channel because it comes from `k → ∞`, where the external momentum is negligible. One counterterm `δ_λ` removes all three, as Example 5.1 promised."),
("The last line checks the identity on random momenta. The symmetric point is not on shell, and need not be: a renormalization condition only has to be a well-defined number, and Euclidean momenta keep every quantity real ([§5.2.2](#522-feynman-parameters-and-the-closed-form) shows what happens otherwise).",
 "The last line checks the identity on random momenta. The symmetric point is not on shell, and need not be: a renormalization condition only has to be a well-defined real number."),
("Below the mass the effective coupling barely moves. Above it, it grows by about the same amount for each factor of ten in `q`. One theory therefore has a whole family of MOM couplings, one per scale, and quoting \"the coupling\" means quoting a number and the scale at which it holds. A zoom lens is the picture: the scene is fixed, and `λ_MOM(q)` is the scene at magnification `q`.",
 "Below the mass the effective coupling barely moves; above it, it grows by about the same amount per factor of ten in `q`. One theory has a family of MOM couplings, one per scale, like a zoom lens: the scene is fixed, and `λ_MOM(q)` is the scene at magnification `q`."),
(" The lesson is that `μ dλ_B/dμ = 0` must be applied order by order, consistently.", ""),
]
for a,b in rep:
    assert a in s, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
print("ok")
