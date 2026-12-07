
## 12.4 The Continuum Limit and Lattice Fermions

A lattice result is a number in lattice units, measured at one value of the bare coupling. It becomes physics only when the lattice spacing is sent to zero with the physical quantities held fixed. This sub chapter takes that limit for the string tension of Section 12.2, shows how asymptotic freedom tells a four-dimensional simulation where the limit lies and what it costs to approach it, and then turns to the field that refuses to be discretized naively, the fermion.

### 12.4.1 Approaching the Continuum

The lattice spacing is not an input of a lattice simulation. The input is the dimensionless bare coupling `β`, and the spacing is *measured*, by comparing a computed dimensionless number such as `σa²` with a physical one. The continuum limit is then the limit of `β` in which `a` goes to zero in physical units, which is a critical point of the statistical system: correlation lengths in lattice units, `ξ/a`, diverge.

#### Scaling of the String Tension

In two dimensions the coupling `g` has the dimension of a mass, and the continuum theory has one physical scale. The string tension in physical units must be a pure number times `g²`. That number follows from Gauss's law. With one space dimension, a charge `+g` at `x = 0` and `−g` at `x = R` produce `∂_xE = g[δ(x) − δ(x − R)]`, so the electric field is `E = g` between them and zero outside: the field lines have nowhere to spread. The field energy `∫E²/2 dx = g²R/2` grows linearly, and

    σ = g²/2    (continuum two-dimensional U(1)).

On the lattice, `σa² = −ln(I₁(β)/I₀(β))` and `β = 1/(g²a²)`, so the dimensionless ratio is

    σ/g² = (σa²)/(g²a²) = β σa².

As `β → ∞` at fixed `g`, the spacing `a = 1/(g√β)` goes to zero, and `β σa²` must tend to ½. The **scaling** test is whether it does, and how fast.

**Example 12.23** (the string tension towards the continuum). The exact `σa²` at couplings from 1 to 256, which shrink the spacing by a factor of 16:

{{12.23}}

`σ/g²` falls from 0.81 at `β = 1` to 0.50098 at `β = 256`, approaching the Coulomb value ½. The last column multiplies the deviation by `β = 1/(g²a²)` and tends to ¼: the deviation is `g²a²/4`, a correction of order `a²`. This is the pattern of every lattice computation. A dimensionless physical ratio, computed at a sequence of spacings, approaches its continuum value along a curve that is a power series in `a²` (for the Wilson gauge action) whose first coefficient can itself be measured. At `β = 1` the lattice spacing is comparable to the physical length `1/g`, and the lattice result is 60% off; at `β = 16` it is 3% off; at `β = 256` it is 0.2% off.

#### The O(a²) Correction and Extrapolation

The asymptotic series of the Bessel functions gives more terms. With `x = 1/β` and the expansion `I₁/I₀ = 1 − x/2 − x²/8 − x³/8 + …` (Exercise 12.8 and one more order),

    σa² = −ln(1 − u),  u = x/2 + x²/8 + x³/8,
    σa² = u + u²/2 + u³/3 + … = x/2 + x²/4 + 11x³/48 + …,

so

    σ/g² = ½ + g²a²/4 + 11 g⁴a⁴/48 + O(a⁶).

Only even powers of `a` appear, as Symanzik's analysis of lattice artefacts predicts for an action whose leading irrelevant operators have dimension six. Knowing the form of the corrections lets us remove the leading one. If `f(a) = f₀ + c a² + …`, two spacings determine both `f₀` and `c`: with `a²` in the ratio 4 : 1 (`β = 64` and `256`), `f₀ ≈ (4f(256) − f(64))/3`. This is Richardson extrapolation, the same elimination of a known power that the computational-physics book applied to finite differences.

**Example 12.24** (the `O(a²)` correction and extrapolation). The three-term series against the exact ratio, and the extrapolation:

{{12.24}}

The remainder after three terms falls by 65 when `β` grows by 4, the `1/β³` of the next term. The extrapolation from `β = 64` and 256 lands at 0.499986, about seventy times closer to ½ than the finer lattice alone; what remains, `−(11/48)/16384 = −1.4×10⁻⁵`, comes from the `1/β²` term, which a two-point extrapolation does not remove. In a real simulation each `f(a)` carries a statistical error, and an extrapolation amplifies errors (here by `√17/3 ≈ 1.4` for equal errors on the two inputs), so the gain is smaller, but the principle is the same: a continuum result is a fit, and the fit's form comes from theory.

#### Asymptotic Freedom Sets the Lattice Spacing

In four-dimensional SU(N), `g` is dimensionless and there is no scale in the classical theory. The scale comes from the running coupling, through the dimensional transmutation of Chapter 10: `Λ = μ exp(−8π²/(β₀g²(μ)))` at one loop, with `β₀ = 11N/3 − 2n_f/3` (`qfd.qcd_beta0`). On the lattice the natural scale is `μ = 1/a` and `g` is the bare coupling, so with `g² = 2N/β`,

    aΛ = exp(−8π²/(β₀ g²)) = exp(−4π²β/(Nβ₀)).

As `β → ∞` the spacing vanishes exponentially in units of `1/Λ`: the continuum limit of an asymptotically free theory sits at infinite `β`, zero bare coupling. This is the zoom lens of the renormalization group read backwards. The lens setting is `β`; turning it up magnifies the picture, so the same physical object (a proton, of size `~1/Λ`) covers more and more lattice sites. A theory without asymptotic freedom, like `φ⁴` in four dimensions, has no such fixed point at weak coupling, and its continuum limit is free, the triviality met in Chapters 5 and 6.

**Example 12.25** (the lattice spacing of SU(3) from asymptotic freedom). Pure SU(3) gauge theory, `n_f = 0`, `β₀ = 11`, at three couplings in the range where quenched simulations are run:

{{12.25}}

A change of `β` by 0.58 halves the lattice spacing. The one-loop formula is a guide, not a calibration: two-loop running adds a power of `g²` to the prefactor, the lattice `Λ` differs from the `Λ` of the MS-bar scheme of Chapter 10 by a large factor computed in perturbation theory, and at `β ≈ 6` the measured spacing does not yet follow the asymptotic formula closely. In practice `a` is fixed at each `β` by measuring a physical quantity in lattice units, such as a hadron mass or a length defined from the static potential, and dividing by its physical value.

The last line of the output is the price of the continuum. At fixed physical volume, halving `a` doubles the number of sites along each of four axes, a factor 16. The correlation length in lattice units doubles too, and local algorithms decorrelate in a time `∝ (ξ/a)^z` with `z ≈ 2`, another factor 4: halving the spacing costs 64 times more, before counting fermions or the freezing of topology from Section 12.3.3. This **critical slowing down** is the lattice face of the fact that the continuum limit is a critical point, the same physics that made the computational-physics book's Metropolis Ising simulation slow at `T_c`.

#### Exercises

**Exercise 12.22.** Derive `βσa² = ½ + 1/(4β) + 11/(48β²) + …` from `I₁/I₀ = 1 − 1/(2β) − 1/(8β²) − 1/(8β³) + …`, and check it at `β = 256`.

<details><summary>Answer</summary>

With `x = 1/β`, `u = x/2 + x²/8 + x³/8`; `u² = x²/4 + x³/8 + …`, `u³ = x³/8 + …`. Then `−ln(1 − u) = u + u²/2 + u³/3 = x/2 + (1/8 + 1/8)x² + (1/8 + 1/16 + 1/24)x³ = x/2 + x²/4 + 11x³/48`. Multiplying by `β`: `½ + x/4 + 11x²/48`. At `β = 256`: `0.5 + 0.0009765625 + 0.0000034968 = 0.5009800593`, against the exact 0.5009800781; the difference `1.9×10⁻⁸` is the next term.

</details>

**Exercise 12.23.** In two dimensions, why is the continuum Coulomb potential linear, and why does this make "confinement" in two-dimensional U(1) a less striking result than an area law in four dimensions?

<details><summary>Answer</summary>

Gauss's law in one space dimension gives a field that does not fall off with distance, `E = g`, so the energy grows like `g²R/2`: every two-dimensional gauge theory with charged probes confines, already classically. In four dimensions the classical field spreads over a sphere and the Coulomb potential falls like `1/R`; a linear potential there is a non-perturbative effect, the formation of a flux tube, which is why the area law of four-dimensional SU(3) is the real content of confinement.

</details>

**Exercise 12.24.** For pure SU(2) gauge theory, with `β = 4/g²`, find the change of `β` that halves the lattice spacing at one loop.

<details><summary>Answer</summary>

`β₀ = 11 × 2/3 = 22/3`, and `aΛ = exp(−4π²β/(2β₀))`. Halving `a` needs `4π²Δβ/(2β₀) = ln 2`, so `Δβ = 2β₀ ln 2/(4π²) = 0.2575`. The SU(2) spacing changes faster with `β` than the SU(3) one because `Nβ₀` is smaller.

</details>

### 12.4.2 Fermions and the Doubling Problem

Fermions enter the path integral as Grassmann variables, and integrating them out leaves the determinant of the lattice Dirac operator as a weight on the gauge fields, as in Chapter 1. Computing that determinant, or sampling with it, is the most expensive part of a lattice QCD simulation, but there is a more basic problem first: the obvious discretization of the Dirac operator describes the wrong number of particles.

#### The Naive Lattice Dirac Operator

The Euclidean Dirac action is `∫ψ̄(γ_μ∂_μ + m)ψ`, with Hermitian `γ_μ` obeying `{γ_μ, γ_ν} = 2δ_μν`. The derivative is first order, so the natural discretization is the symmetric difference, which keeps the operator anti-Hermitian like `∂_μ` itself:

    S = a^d Σ_x ψ̄(x) [ Σ_μ γ_μ (U_μ(x)ψ(x + μ̂) − U_μ†(x − μ̂)ψ(x − μ̂))/(2a) + m ψ(x) ],

with the link variables making it gauge invariant. For free fields (`U = 1`) the momentum-space operator is

    D(p) = (i/a) Σ_μ γ_μ sin(p_μ a) + m,    D(p)⁻¹ = (−(i/a)Σ_μ γ_μ sin(p_μ a) + m) / ((1/a²)Σ_μ sin²(p_μ a) + m²).

The propagator has a pole, a particle, wherever `Σ_μ sin²(p_μa)` vanishes. Near `p = 0`, `sin(p_μa)/a ≈ p_μ` and we have the continuum fermion. But `sin` also vanishes at `p_μ = π/a`, so every corner of the Brillouin zone, with each component either 0 or `π/a`, carries a light fermion too. These are the **doublers**: `2^d` species instead of one, 16 in four dimensions.

The difference with the scalar of Section 12.1.1 is the order of the derivative. The scalar's second difference gives `4 sin²(p/2)`, which vanishes only at `p = 0`; the fermion's first difference gives `sin p`, which vanishes twice per period. In position space, the symmetric difference couples `x` to `x ± μ̂` but never to `x` itself, so a field that alternates in sign from site to site, `(−1)^{x_μ}`, is as smooth to it as a constant: the operator splits the lattice into sublattices that do not talk to each other, and each carries its own copy of the fermion.

**Example 12.26** (counting naive fermion doublers). `qfd.naive_fermion_zero_modes(d)` counts the momenta of an 8-point-per-axis Brillouin zone where `Σ_μ sin² p_μ = 0`; the table shows the one-dimensional naive dispersion against the continuum:

{{12.26}}

The naive dispersion `sin p` follows `p` near 0, reaches its maximum at `p = π/2`, and returns to zero at the zone edge, where a second massless particle lives. With 8 or 16 points per axis the count is the same, `2^d`: the doublers are a property of the operator, not of the grid.

#### Wilson Fermions

Wilson's (1974) remedy adds to the action a second-derivative term that vanishes in the continuum limit but gives the doublers a mass of order the cutoff:

    S_W = S_naive − (r/2) a^{d+1} Σ_x ψ̄(x) Σ_μ (ψ(x + μ̂) + ψ(x − μ̂) − 2ψ(x))/a²,

the **Wilson term** `(r/2)aψ̄(−□)ψ` with a parameter `r` (usually 1). In momentum space it adds `(r/a)Σ_μ(1 − cos(p_μa))` to the mass. Near `p = 0` this is `(r/2)ap² → 0`, harmless; at a corner with `n_π` components equal to `π/a` it is `2rn_π/a`. So the species at the corners get masses

    m + 2r n_π/a,    with multiplicity C(d, n_π),

and as `a → 0` all but one become infinitely heavy and decouple. The sum of multiplicities is `Σ_k C(d, k) = 2^d`: every doubler is accounted for. `qfd.wilson_doubler_masses(d, r, m)` enumerates the corners and returns the masses with their multiplicities.

**Example 12.27** (Wilson fermion masses). In four dimensions, for `r = 1` and `r = ½`, and in one dimension the modulus of the free operator at the zone edge:

{{12.27}}

One species stays massless; the others sit at `2, 4, 6, 8` (in units of `r/a`) with multiplicities `1, 4, 6, 4, 1`, the binomial coefficients. In one dimension the Wilson operator `i sin p + (1 − cos p)` vanishes only at `p = 0`, while at `p = π` it has modulus `2r`.

The price is chiral symmetry. The Wilson term is a mass-like term, it does not anticommute with `γ₅`, and it breaks the chiral symmetry of massless quarks explicitly at finite `a`. The quark mass is no longer protected from additive renormalization, so the bare mass must be tuned to a critical value to make the pion massless, and the leading lattice artefacts are of order `a` rather than `a²`, which improved actions are designed to remove. For the physics of light quarks, where chiral symmetry and its spontaneous breaking are the essence (Chapter 8 and the quantum field theory book's Chapter 12), this is a heavy price.

#### Chirality, Nielsen–Ninomiya and Ginsparg–Wilson

Why not find a cleverer operator that has no doublers and keeps chiral symmetry? Nielsen and Ninomiya (1981) proved that none exists: a lattice fermion action that is local, translation invariant, Hermitian and chirally symmetric has as many left-handed as right-handed species. In one dimension the proof is a picture. The dispersion `E(p)` of a chiral fermion must be a smooth periodic function of `p` over the Brillouin zone; each zero of it is a massless particle, right-moving where `E` crosses zero upwards and left-moving where it crosses downwards. A smooth function around a circle crosses zero upwards as often as downwards, the way a road around an island goes downhill as often as uphill. In higher dimensions the same counting becomes a statement of homotopy theory, which is how the original paper proves it.

The doublers of the naive operator obey the theorem in an instructive way. Near a corner with components `p_μ = π + q_μ`, `sin(p_μ) = −sin(q_μ)`, so `D ≈ iΣ_μ s_μγ_μq_μ` with `s_μ = −1` for the components at `π`. The matrices `γ′_μ = s_μγ_μ` are another valid set of gamma matrices, and in that basis the chirality matrix is `γ′₅ = (Π_μ s_μ)γ₅ = (−1)^{n_π}γ₅`. The doublers come with alternating chirality, and since `Σ_k (−1)^k C(d, k) = (1 − 1)^d = 0`, the total chirality is zero. That is how the lattice "knows" about the anomaly of Chapter 11: each species contributes to the axial anomaly with the sign of its chirality, and the contributions cancel. With Wilson fermions the doublers are heavy, and the anomaly is recovered from the Wilson term, which breaks the symmetry explicitly; the anomaly, a symmetry lost in the measure, is lost on the lattice in the action instead.

The modern way around the theorem is to ask for less than exact chiral symmetry. Ginsparg and Wilson (1982) showed that a lattice Dirac operator obeying

    γ₅ D + D γ₅ = a D γ₅ D

describes the correct continuum chiral physics: the right side is local and vanishes for the low modes as `a → 0`. Lüscher (1998) found that such an operator has an exact lattice chiral symmetry, a deformed version of the continuum one, and that the anomaly appears in the Jacobian of the fermion measure, exactly as in Fujikawa's derivation of Chapter 11. Neuberger (1998) found an explicit solution, the **overlap operator**

    a D = 1 + X (X†X)^{−1/2},    X = a D_W − 1,

built from the Wilson operator `D_W` with a negative mass of `−1/a`. Because `X†X = (γ₅X)²`, this is `1 + γ₅ sign(γ₅X)`, and the Ginsparg–Wilson relation follows from `sign² = 1` in two lines (Exercise 12.27). The theorem of Nielsen and Ninomiya is escaped because the overlap operator breaks chiral symmetry in the precise, harmless way the relation allows.

**Example 12.28** (chiralities of the doublers and the overlap operator). The chirality sum over the corners for `d = 1 … 4`, then the free overlap operator in two dimensions (`γ₁ = σ_x`, `γ₂ = σ_y`, `γ₅ = σ_z`) at random momenta and at the corners:

{{12.28}}

The chiralities cancel in every dimension. The overlap operator obeys the Ginsparg–Wilson relation to rounding, while the Wilson operator violates chiral symmetry by up to `8r/a` at the corner `(π, π)`. The eigenvalues of the overlap lie on the circle `|λ − 1| = 1` of radius `1/a` through the origin: at `p = 0` the operator vanishes, a single massless fermion; at the three doubler corners its eigenvalue is `2/a`, a mass at the cutoff. For small momenta the eigenvalues are `±ip` with a real part `p²/2` of order `a`, the continuum Dirac operator up to the lattice artefact that the circle requires. One chiral fermion, no doublers, and a symmetry that is exact at finite lattice spacing: this is the operator behind modern lattice studies of chiral symmetry, at a cost of typically one to two orders of magnitude in computer time over Wilson fermions.

#### Exercises

**Exercise 12.25.** Count the Wilson-fermion species of each mass in `d` dimensions and check that they sum to `2^d`.

<details><summary>Answer</summary>

A species with `k` momentum components at `π` has mass `m + 2rk/a`. There are `C(d, k)` ways to choose those components, and `Σ_k C(d, k) = 2^d` by the binomial theorem. For `d = 4` the multiplicities are `1, 4, 6, 4, 1`; the program checks the sum for `d = 1 … 5`.

</details>

**Exercise 12.26.** In two dimensions with `r = 1`, compute the species masses at bare mass `m = −2`. What happens, and why is the overlap operator built from `D_W` at mass `−1`?

<details><summary>Answer</summary>

The masses `m + 2k` for `k = 0, 1, 2` with multiplicities `1, 2, 1` become `−2, 0, 2`: at `m = −2r` the two species with one component at `π` are massless and the physical one has mass `−2`. Varying `m` from 0 to `−4r` moves the massless point through the doubler masses. The overlap uses the mass `−1`, between the physical species (now at `−1`, negative) and the first doublers (at `+1`, positive): the sign function then distinguishes the physical fermion from all doublers, sending the first to 0 and the others to `2/a`.

</details>

**Exercise 12.27.** Show that `D = 1 + γ₅ε` with `ε` Hermitian and `ε² = 1` obeys `γ₅D + Dγ₅ = Dγ₅D` (with `a = 1`), and that its eigenvalues lie on the circle `|λ − 1| = 1`.

<details><summary>Answer</summary>

Left side: `γ₅ + ε + γ₅ + γ₅εγ₅ = 2γ₅ + ε + γ₅εγ₅`, using `γ₅² = 1`. Right side: `(1 + γ₅ε)γ₅(1 + γ₅ε) = (γ₅ + γ₅εγ₅)(1 + γ₅ε) = γ₅ + ε + γ₅εγ₅ + γ₅εε = 2γ₅ + ε + γ₅εγ₅`. Equal. `V = γ₅ε` is unitary (a product of two Hermitian involutions), so its eigenvalues have modulus 1, and those of `D = 1 + V` lie on the circle of radius 1 about 1. The program confirms both to `10⁻¹⁵`.

</details>

## Further reading

- K. G. Wilson, *Confinement of quarks*, Physical Review D, 1974.
- M. Creutz, *Quarks, Gluons and Lattices*, Cambridge University Press, 1983.
- I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge University Press, 1994.
- H. J. Rothe, *Lattice Gauge Theories: An Introduction*, 4th ed., World Scientific, 2012.
- C. Gattringer and C. B. Lang, *Quantum Chromodynamics on the Lattice: An Introductory Presentation*, Springer, 2010.
- H. B. Nielsen and M. Ninomiya, *Absence of neutrinos on a lattice (I). Proof by homotopy theory*, Nuclear Physics B, 1981.
- P. H. Ginsparg and K. G. Wilson, *A remnant of chiral symmetry on the lattice*, Physical Review D, 1982.
- H. Neuberger, *Exactly massless quarks on the lattice*, Physics Letters B, 1998.
- H. Flyvbjerg and H. G. Petersen, *Error estimates on averages of correlated data*, Journal of Chemical Physics, 1989.
- U. Wolff, *Monte Carlo errors with less errors*, Computer Physics Communications, 2004.
</content>
</invoke>
