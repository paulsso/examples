p='/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/08-effective-potential.md'
s=open(p).read()
def para(start, new):
    global s
    assert s.count(start)==1, start[:50]
    i=s.index(start); j=s.index("\n\n", i)
    s=s[:i]+new+s[j:]
para("**Example 8.4** (Tr ln on a lattice", "**Example 8.4** (Tr ln on a lattice is a volume times a momentum sum). `free_field_kernel` builds the matrix `A = −Δ_lat + m²` of Chapter 2 on a periodic `6⁴` lattice (1296 sites, lattice units). Its log-determinant per site is compared with the average over the lattice momenta of `ln(m² + p̂²)`, `p̂² = Σ_μ 4 sin²(p_μ/2)`:")
para("**Example 8.11** (Counting species", "**Example 8.11** (Counting species with (−1)^F). In the Standard Model the masses of the `W`, `Z` and top quark are all proportional to the Higgs field, so their `m⁴` measures their weight in `V₁`. The `W±` have six degrees of freedom, the `Z` three, the top twelve (four spinor components, three colours):")
para("**Example 8.21** (Variances make W convex", "**Example 8.21** (Variances make W convex and Γ convex). For the zero-dimensional double well of the next topic, `Z(J) = ∫dφ e^{−Ns(φ) + Jφ}` with `s(φ) = −φ²/2 + φ⁴/4` and `N = 10`, the program finds by its own quadrature the source that gives `φ_c = 0.3`, and compares `W''` with the variance, and `Γ''/N` from `double_well_effective_action_0d` with `1/(NW'')`:")
para("A complex scalar `Φ` of charge `e`", "A complex scalar `Φ` of charge `e` couples to the photon through `|D_μΦ|²`, `D_μ = ∂_μ + ieA_μ`. Write `Φ = (φ₁ + iφ₂)/√2` and `φ² = φ₁² + φ₂²`. The tree potential is `λφ⁴/4!` with no `φ²` term: the theory is classically scale invariant.")
para("The columns agree because plane waves", "The columns agree because plane waves are the exact eigenvectors of `A`. The lattice is a crystal of spacetime whose Brillouin zone is a natural cutoff, so its `V₁` is finite. The absolute value depends on that cutoff; the difference between two masses, 0.033 per site, is what responds to the field. Section 8.1.3 makes this separation exact.")
open(p,'w').write(s)
