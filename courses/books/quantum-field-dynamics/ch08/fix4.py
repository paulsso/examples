p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/08-effective-potential.md'
s=open(p).read()
def rep(a,b):
    global s
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
rep("it is the same theory as `λ = 3e⁴/(8π²)` at the scale `μ e^{−1/6}`.", "it is the same theory as `λ = 3e⁴/(8π²)` at the scale `μe^{1/6}`.")
rep("and stays below `10⁻³` up to `e ≈ 5`.", "and stays below `10⁻³` up to `e ≈ 1.65`.")
rep("Because `ln φ² → −∞`, `V < 0` for small `φ ≠ 0`: the origin is a local *maximum* along every direction, however small `e` is, as long as `λ` is of order `e⁴` so that the expansion holds out to `φ ~ v`.",
    "Because `ln φ² → −∞`, the one-loop `V` is negative for small `φ ≠ 0`, however small `e` is: the origin is a local *maximum* in every direction, but an extremely flat one.")
rep("(the `λ²` and `e²λ` terms are of order `e⁶` and `e⁸` here)", "(the `e²λ` and `λ²` terms of the full β function are of order `e⁶` and `e⁸` here)")
rep("Compare scalar QED, where the same column would read `3e²/(8π²) × 0 = 0` at the minimum of Example 8.13: a minimum is trustworthy only if the logarithms at it are small for some choice of `μ`.",
    "In scalar QED with `μ = m_V`, by contrast, the logarithm at the minimum is exactly zero (Example 8.13). A minimum is trustworthy only if the logarithms at it can be made small by some choice of `μ`.")
open(p,'w').write(s)
