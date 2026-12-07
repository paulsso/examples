
## 12.4 The Continuum Limit and Lattice Fermions

A lattice result becomes physics only when the spacing goes to zero with physical quantities held fixed. We take that limit for the string tension, see how asymptotic freedom locates it in four dimensions and what it costs, and then turn to the field that refuses naive discretization, the fermion.

### 12.4.1 Approaching the Continuum

The input of a simulation is the bare coupling `β`; the spacing is *measured*, by comparing a computed number such as `σa²` with a physical one. The continuum limit is the limit of `β` in which `a → 0`, a critical point where `ξ/a` diverges.

#### Scaling of the String Tension

In two dimensions `g` has the dimension of a mass, so the physical string tension is a number times `g²`, fixed by Gauss's law. Charges `+g` at 0 and `−g` at `R` give `∂_xE = g[δ(x) − δ(x − R)]`: `E = g` between them, zero outside, energy `g²R/2`, and

    σ = g²/2    (continuum two-dimensional U(1)).

With `σa² = −ln(I₁/I₀)` and `β = 1/(g²a²)`, the dimensionless ratio is

    σ/g² = (σa²)/(g²a²) = β σa².

As `β → ∞`, `a = 1/(g√β) → 0`, and `βσa²` must tend to ½.

**Example 12.23** (the string tension towards the continuum). Couplings from 1 to 256, a factor 16 in spacing:

{{12.23}}

`σ/g²` approaches ½: 61% off at `β = 1`, 3% at `β = 16`, 0.2% at `β = 256`. The last column tends to ¼, so the deviation is `g²a²/4`, an `O(a²)` correction. Every lattice computation follows this pattern: a dimensionless ratio approaching its continuum value along a power series in `a²` whose coefficients can be measured.

#### The O(a²) Correction and Extrapolation

One more order of the Bessel asymptotics, `I₁/I₀ = 1 − x/2 − x²/8 − x³/8 + …` with `x = 1/β`, gives

    σa² = −ln(1 − u),  u = x/2 + x²/8 + x³/8,
    σa² = u + u²/2 + u³/3 + … = x/2 + x²/4 + 11x³/48 + …,

so

    σ/g² = ½ + g²a²/4 + 11 g⁴a⁴/48 + O(a⁶).

Only even powers of `a` appear, as Symanzik's analysis predicts for an action whose leading irrelevant operators have dimension six. Knowing the form removes the leading term: with `a²` in the ratio 4 : 1 (`β = 64`, 256), `f₀ ≈ (4f(256) − f(64))/3`, the Richardson extrapolation the computational-physics book applied to finite differences.

**Example 12.24** (the `O(a²)` correction and extrapolation). The series against the exact ratio, and the extrapolation:

{{12.24}}

The remainder falls by 65 when `β` grows by 4, the next term's `1/β³`. The extrapolation, 0.499986, is about seventy times closer to ½ than the finer lattice; what remains, `−(11/48)/16384 = −1.4×10⁻⁵`, is the `1/β²` term. With statistical errors the gain is smaller, since extrapolation amplifies errors (by `√17/3 ≈ 1.4` here), but a continuum result is always a fit whose form comes from theory.

#### Asymptotic Freedom Sets the Lattice Spacing

In four-dimensional SU(N) the scale comes from dimensional transmutation ([§10.4](10-asymptotic-freedom.md#104-dimensional-transmutation-and-the-limits-of-perturbation-theory)): `Λ = μ exp(−8π²/(β₀g²(μ)))`, `β₀ = 11N/3 − 2n_f/3` (`qfd.qcd_beta0`). With `μ = 1/a` and `g² = 2N/β`,

    aΛ = exp(−8π²/(β₀ g²)) = exp(−4π²β/(Nβ₀)).

The continuum limit sits at `β = ∞`, zero bare coupling. This is the zoom lens of the renormalization group read backwards: turning up `β` magnifies the picture, so a proton of size `~1/Λ` covers ever more sites. `φ⁴` theory in four dimensions has no such fixed point at weak coupling, and its continuum limit is free, the triviality met in Chapters [5](05-phi4-renormalization.md) and [6](06-renormalization-group.md).

**Example 12.25** (the lattice spacing of SU(3) from asymptotic freedom). Pure SU(3), `β₀ = 11`, in the range of quenched simulations:

{{12.25}}

A change of `β` by 0.58 halves the spacing. The formula is a guide, not a calibration: two-loop running changes the prefactor, the lattice `Λ` differs from MS-bar's by a large perturbative factor, and at `β ≈ 6` the measured spacing does not yet follow the asymptotic form closely. In practice `a` is fixed by measuring a physical quantity in lattice units.

The last line is the price of the continuum: halving `a` at fixed volume multiplies the sites by 16 and, with local updates decorrelating in `(ξ/a)^z`, `z ≈ 2`, the autocorrelation time by 4, a factor 64 before fermions or topological freezing. This **critical slowing down** is the lattice face of the continuum limit being a critical point, the physics that slowed the computational-physics book's Ising simulation at `T_c`.

#### Exercises

**Exercise 12.16.** Derive `βσa² = ½ + 1/(4β) + 11/(48β²) + …` from `I₁/I₀ = 1 − 1/(2β) − 1/(8β²) − 1/(8β³) + …`, and check it at `β = 256`.

<details><summary>Answer</summary>

With `x = 1/β`, `u = x/2 + x²/8 + x³/8`; `u² = x²/4 + x³/8 + …`, `u³ = x³/8 + …`. Then `−ln(1 − u) = u + u²/2 + u³/3 = x/2 + (1/8 + 1/8)x² + (1/8 + 1/16 + 1/24)x³ = x/2 + x²/4 + 11x³/48`. Multiplying by `β`: `½ + x/4 + 11x²/48`. At `β = 256`: `0.5 + 0.0009765625 + 0.0000034968 = 0.5009800593`, against the exact 0.5009800781; the difference `1.9×10⁻⁸` is the next term.

</details>

**Exercise 12.17.** For pure SU(2) gauge theory, with `β = 4/g²`, find the change of `β` that halves the lattice spacing at one loop.

<details><summary>Answer</summary>

`β₀ = 11 × 2/3 = 22/3`, and `aΛ = exp(−4π²β/(2β₀))`. Halving `a` needs `4π²Δβ/(2β₀) = ln 2`, so `Δβ = 2β₀ ln 2/(4π²) = 0.2575`. The SU(2) spacing changes faster with `β` than the SU(3) one because `Nβ₀` is smaller.

</details>

### 12.4.2 Fermions and the Doubling Problem

Fermions enter as Grassmann variables, and integrating them out leaves the determinant of the lattice Dirac operator as a weight on the gauge fields ([§1.4](01-path-integrals.md#14-grassmann-integration-for-fermions)), the most expensive part of a QCD simulation. But first, the obvious discretization describes the wrong number of particles.

#### The Naive Lattice Dirac Operator

The Euclidean Dirac action is `∫ψ̄(γ_μ∂_μ + m)ψ`, with Hermitian `γ_μ`, `{γ_μ, γ_ν} = 2δ_μν`. The symmetric difference keeps the operator anti-Hermitian:

    S = a^d Σ_x ψ̄(x) [ Σ_μ γ_μ (U_μ(x)ψ(x + μ̂) − U_μ†(x − μ̂)ψ(x − μ̂))/(2a) + m ψ(x) ].

The links make it gauge invariant. For free fields (`U = 1`) the operator and its inverse are

    D(p) = (i/a) Σ_μ γ_μ sin(p_μ a) + m,    D(p)⁻¹ = (−(i/a)Σ_μ γ_μ sin(p_μ a) + m) / ((1/a²)Σ_μ sin²(p_μ a) + m²).

Particles sit where `Σ_μ sin²(p_μa)` vanishes: at `p = 0`, the continuum fermion, but also wherever components equal `π/a`. These **doublers** make `2^d` species, 16 in four dimensions.

The scalar's second difference gives `4 sin²(p/2)`, zero only at `p = 0`; the fermion's first difference gives `sin p`, zero twice per period. In position space the symmetric difference never couples `x` to itself, so a field alternating as `(−1)^{x_μ}` is as smooth to it as a constant.

**Example 12.26** (counting naive fermion doublers). `qfd.naive_fermion_zero_modes(d)` counts zone momenta with `Σ_μ sin²p_μ = 0`; the table compares the one-dimensional dispersion with the continuum:

{{12.26}}

`sin p` follows `p` near 0 and returns to zero at the edge, where a second particle lives. With 16 points per axis the count is the same: the doublers belong to the operator, not the grid.

#### Wilson Fermions

Wilson's (1974) remedy adds a second-derivative term that vanishes in the continuum but gives doublers a mass at the cutoff,

    S_W = S_naive − (r/2) a^{d+1} Σ_x ψ̄(x) Σ_μ (ψ(x + μ̂) + ψ(x − μ̂) − 2ψ(x))/a²,

the **Wilson term** `(r/2)aψ̄(−□)ψ`. In momentum space it adds `(r/a)Σ_μ(1 − cos p_μa)`: `(r/2)ap² → 0` near `p = 0`, and `2rn_π/a` at a corner with `n_π` components at `π/a`. The species masses are

    m + 2r n_π/a,    with multiplicity C(d, n_π),

and all but one decouple as `a → 0`. `qfd.wilson_doubler_masses(d, r, m)` enumerates them.

**Example 12.27** (Wilson fermion masses). Four dimensions for `r = 1` and `½`, and the one-dimensional operator at the zone edge:

{{12.27}}

One species stays massless; the others have multiplicities `1, 4, 6, 4, 1`, summing to `2^d`. In one dimension `i sin p + (1 − cos p)` vanishes only at `p = 0`.

The price is chiral symmetry: the mass-like Wilson term breaks it explicitly, the quark mass renormalizes additively and must be tuned to make the pion massless, and artefacts start at `O(a)`. For light-quark physics, where chiral symmetry breaking is the essence ([§8.4](08-effective-potential.md#84-goldstones-theorem-from-the-effective-action) and the quantum field theory book's Chapter 12), the price is heavy.

#### Chirality, Nielsen–Ninomiya and Ginsparg–Wilson

Nielsen and Ninomiya (1981) proved that no cleverer operator exists: a local, translation-invariant, Hermitian, chirally symmetric lattice action has as many left- as right-handed species. In one dimension the proof is a picture: a smooth periodic dispersion crosses zero upwards (right-movers) as often as downwards (left-movers), as a road around an island goes downhill as often as uphill. In higher dimensions the counting becomes homotopy theory.

Near a corner, `sin(π + q) = −sin q`, so `D ≈ iΣ_μ s_μγ_μq_μ` with `s_μ = −1` for components at `π`. In the equivalent basis `γ′_μ = s_μγ_μ` the chirality matrix is `(−1)^{n_π}γ₅`: the doublers alternate in chirality, and `Σ_k(−1)^kC(d, k) = 0`. Their axial anomalies ([§11.1](11-anomalies-instantons.md#111-the-axial-anomaly)) cancel. With Wilson fermions the anomaly comes back through the Wilson term: a symmetry lost in the measure is lost on the lattice in the action.

The modern way out asks for less. Ginsparg and Wilson (1982) showed that an operator obeying

    γ₅ D + D γ₅ = a D γ₅ D

has the correct continuum chiral physics, the right side being local and vanishing for low modes as `a → 0`. Lüscher (1998) found an exact, deformed lattice chiral symmetry for such operators, with the anomaly in the Jacobian of the measure as in Fujikawa's derivation of [§11.1.3](11-anomalies-instantons.md#1113-the-anomaly-in-the-measure). Neuberger (1998) gave the **overlap operator**

    a D = 1 + X (X†X)^{−1/2},    X = a D_W − 1,

built from `D_W` at mass `−1/a`. Since `X†X = (γ₅X)²`, it equals `1 + γ₅ sign(γ₅X)`, and the relation follows from `sign² = 1` (Exercise 12.20).

**Example 12.28** (chiralities of the doublers and the overlap operator). The chirality sums, then the free two-dimensional overlap (`γ₁ = σ_x`, `γ₂ = σ_y`, `γ₅ = σ_z`):

{{12.28}}

The overlap obeys the relation to rounding, while the Wilson operator violates chiral symmetry by up to `8r/a` at `(π, π)`. Its eigenvalues lie on the circle `|λ − 1| = 1`: zero at `p = 0`, `2/a` at the doublers, and `±ip` with real part `p²/2` at small `p`. One chiral fermion, no doublers, an exact symmetry at finite spacing, at typically one to two orders of magnitude more computer time than Wilson fermions.

#### Exercises

**Exercise 12.18.** Count the Wilson-fermion species of each mass in `d` dimensions and check that they sum to `2^d`.

<details><summary>Answer</summary>

A species with `k` momentum components at `π` has mass `m + 2rk/a`. There are `C(d, k)` ways to choose those components, and `Σ_k C(d, k) = 2^d` by the binomial theorem. For `d = 4` the multiplicities are `1, 4, 6, 4, 1`; the program checks the sum for `d = 1 … 5`.

</details>

**Exercise 12.19.** In two dimensions with `r = 1`, compute the species masses at bare mass `m = −2`. What happens, and why is the overlap operator built from `D_W` at mass `−1`?

<details><summary>Answer</summary>

The masses `m + 2k` for `k = 0, 1, 2` with multiplicities `1, 2, 1` become `−2, 0, 2`: at `m = −2r` the two species with one component at `π` are massless and the physical one has mass `−2`. Varying `m` from 0 to `−4r` moves the massless point through the doubler masses. The overlap uses the mass `−1`, between the physical species (now at `−1`, negative) and the first doublers (at `+1`, positive): the sign function then distinguishes the physical fermion from all doublers, sending the first to 0 and the others to `2/a`.

</details>

**Exercise 12.20.** Show that `D = 1 + γ₅ε` with `ε` Hermitian and `ε² = 1` obeys `γ₅D + Dγ₅ = Dγ₅D` (with `a = 1`), and that its eigenvalues lie on the circle `|λ − 1| = 1`.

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
