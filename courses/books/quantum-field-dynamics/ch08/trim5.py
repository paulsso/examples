p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/08-effective-potential.md'
s=open(p).read()
def para(start, new):
    global s
    assert s.count(start)==1, start[:50]
    i=s.index(start); j=s.index("\n\n", i)
    s=s[:i]+new+s[j:]
def rep(a,b):
    global s
    assert s.count(a)==1, a[:50]
    s=s.replace(a,b)
rep("and the exact `V_eff` would again be flat between `−v` and `+v` in the infinite-volume limit.", "and the exact `V_eff` would again be flat inside the circle `|φ| < v` in the infinite-volume limit.")
para("The \"minimum\" sits at", "The \"minimum\" sits at `v ≈ μe^{−524}` for `λ = 0.1`, the expansion parameter there is −2 whatever `λ` is, and the running coupling at that scale is about `λ/2`, still positive. In scalar QED with `μ = m_V` the logarithm at the minimum is zero (Example 8.13). A minimum is trustworthy only if some choice of `μ` makes the logarithms at it small.")
para("The `N + 8` counts the loops", "The `N + 8` counts the loops: 9 units from the radial mode and one from each angular mode. In scalar QED the same argument applied to the photon loop gives `β_λ ⊃ 24 × 6e⁴/(64π²) = 9e⁴/(4π²)`: the photon loop drives `λ` up as `μ` grows, independently of `λ`.")
para("`V_eff` is a physical quantity, the vacuum energy density", "`V_eff` is the vacuum energy density as a function of the field, so it cannot depend on the arbitrary scale `μ`: the explicit `ln μ²` in `V₁` must be compensated by running couplings. This reproduces the β functions of Chapters 5 and 6 and explains where the radiative minimum comes from.")
para("How can the field average to zero", "How can the field average to `0.5` at the cost of the wells' minimum? Not by sitting at `φ = 0.5`, but by spending some of its time in each well. A small source tilts the wells, weighting the right one by `e^{+J}` and the left by `e^{−J}`, so for large `N`")
para("Every picture of symmetry breaking shows a double well", "Every picture of symmetry breaking shows a double well. The exact effective potential can never look like that: it is convex, because variances are positive. This sub chapter proves it, computes an exact convex `Γ` in zero dimensions, and explains the flat bottom between the minima.")
para("Why so light? The scalar mass measures", "Why so light? The scalar mass is the curvature of a potential whose depth comes entirely from a loop, while the vector mass `eφ` is a tree-level effect, so the squared masses differ by one loop factor. The scalar is the pseudo-dilaton of the broken scale invariance: its mass can only come from the loop that breaks it.")
open(p,'w').write(s)
