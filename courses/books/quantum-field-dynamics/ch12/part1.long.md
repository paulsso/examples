# Chapter 12 — Lattice Field Theory

Every chapter so far has computed a quantum field theory by expanding in a small coupling. Perturbation theory gave the loop corrections, the renormalization group resummed their logarithms, and asymptotic freedom told us that the strong coupling of QCD is small at short distances. None of this says what happens when the coupling is large. The proton mass, the confinement of quarks, the string of chromoelectric flux between a quark and an antiquark, and the topological structure of the vacuum all live at couplings where every series diverges or never starts. The tool that reaches them is the subject of this last chapter: put Euclidean spacetime on a finite grid of points, turn the path integral into an ordinary integral over finitely many variables, and evaluate that integral by Monte Carlo.

The idea is Wilson's (1974), and it has a simple picture. A lattice is a crystal of spacetime. The field lives on the atoms of the crystal, at the sites; gauge fields live on the bonds between them, as the phases a charged particle picks up when it hops from one site to the next. The spacing `a` between atoms is the shortest length the theory can resolve, so `π/a` is an ultraviolet cutoff, and unlike the cutoffs of Chapter 4 it is imposed before any expansion is made and it preserves gauge invariance exactly. The Euclidean path integral `∫Dφ e^{−S}` of Chapter 2 becomes the partition function of a statistical-mechanics system, and the methods that simulate magnets simulate quantum fields. The computational-physics book's Ising chapter (its Chapter 10) built those methods: the Metropolis rule, detailed balance, autocorrelation times and critical slowing down. This chapter uses them and adds what a field theorist needs on top.

After this chapter you can write down the lattice action of a scalar and of a gauge field and see why gauge invariance survives the discretization; solve two-dimensional compact U(1) gauge theory exactly, by gauge fixing and by the character expansion; run a Metropolis simulation of it with the course's `qfd.u1_metropolis`, and attach honest error bars to the result by autocorrelation analysis and binning; recognise the topological charge as the slowest mode of the simulation; take a continuum limit and measure its `O(a²)` corrections; and explain why fermions are the hardest field to put on a lattice, what Nielsen and Ninomiya proved about it, and how Wilson's term and the Ginsparg–Wilson relation answer it. Lattice quantities are in lattice units, `a = 1`, unless a formula shows `a` explicitly, and the signature is Euclidean throughout.

The chapter collects many threads of the book. The table lists the main reunions.

| Idea in this chapter | Where it appeared before | What changes here |
|---|---|---|
| lattice action and propagator `1/(p̂² + m²)` | the Euclidean lattice, Chapter 2 | the lattice is the definition of the theory, not a tool to evaluate it |
| a cutoff `π/a` and power divergences | regularization, Chapter 4 | the cutoff respects gauge invariance and needs no expansion |
| `aΛ = exp(−4π²β/(Nβ₀))` | dimensional transmutation, Chapter 10 | it tells us how to send `a → 0` |
| integer topological charge `Q` | instantons and topology, Chapter 11 | it becomes the slowest mode of the Markov chain |
| fermion species and the axial anomaly | anomalies, Chapter 11 | the lattice cannot have one chiral fermion |

All numbers come from `book/examples/ch12.py`, which runs in about ten seconds; the notebook `notebooks/ch12-lattice-field-theory.ipynb` draws the plots described here in words.

## 12.1 The Lattice as a Regulator

We put fields on a grid: first a scalar, whose discretization is close to the finite differences of numerical analysis, then a gauge field, whose discretization is not, because it must keep gauge invariance exact.

### 12.1.1 Scalar Fields on a Hypercubic Lattice

The simplest lattice field theory is the `φ⁴` theory of Chapters 3 to 8 with its derivatives replaced by differences. Three things follow at once: an action that is a function of finitely many variables, a momentum that lives in a bounded zone, and a cutoff that is built into the geometry.

#### Discretizing the Euclidean Action

The continuum Euclidean action of a real scalar with the `λφ⁴/4!` interaction is

    S = ∫ d^dx [ ½ (∂_μφ)² + ½ m² φ² + (λ/4!) φ⁴ ].

Replace the continuum by a **hypercubic lattice**: the points `x = a n` with `n ∈ ℤ^d`, with `L` sites along each of the `d` axes and periodic boundaries, so the lattice is a `d`-dimensional torus with `V = L^d` sites. Write `μ̂` for the unit vector in direction `μ`. The integral becomes a sum, `∫d^dx → a^d Σ_x`, and the derivative becomes a forward difference, `∂_μφ → (φ(x + aμ̂) − φ(x))/a`. Then

    S = Σ_x a^d [ ½ Σ_μ ((φ(x+aμ̂) − φ(x))/a)² + ½ m² φ(x)² + (λ/24) φ(x)⁴ ].

Every quantity can now be measured in units of `a`. The field of a scalar in `d` dimensions has mass dimension `(d − 2)/2`, so `a^{(d−2)/2} φ` is dimensionless; `am` is the mass in lattice units, and `a^{4−d}λ` the coupling. In these units, with `a = 1`,

    S = Σ_x [ ½ Σ_μ (φ(x+μ̂) − φ(x))² + ½ m² φ(x)² + (λ/24) φ(x)⁴ ],

which is exactly what `qfd.phi4_lattice_action(phi, m2, lam)` computes for an array `phi` with one axis per dimension:

```python
kin = sum(np.sum((np.roll(phi, -1, axis=ax) - phi) ** 2) for ax in range(phi.ndim))
return float(0.5 * kin + np.sum(0.5 * m2 * phi**2 + lam / 24 * phi**4))
```

The `np.roll` by `−1` along an axis fetches the neighbour `φ(x + μ̂)`, with the periodic wrap-around built in. The path integral is now an ordinary integral over `V` real numbers,

    Z = ∫ Π_x dφ(x) e^{−S[φ]},

the partition function of a classical spin system in which each "spin" is a real number with a double-well or single-well weight `e^{−m²φ²/2 − λφ⁴/24}` at each site, coupled ferromagnetically to its `2d` neighbours by the gradient term. That is the bridge of Chapter 2 made literal: the Euclidean field theory *is* a statistical-mechanics model, and its correlation length in lattice units, `ξ/a`, is the inverse of its lowest mass in lattice units.

**Example 12.1** (the `φ⁴` action of a constant field). For a constant field the gradient term vanishes and the action is the potential times the number of sites, `S = V(m²φ²/2 + λφ⁴/24)`. On a `4⁴` lattice, `V = 256`, with `m² = 0.3`, `λ = 2` and `φ = 0.7`, the potential per site is `0.15 × 0.49 + (2/24) × 0.2401 = 0.0735 + 0.0200083 = 0.0935083`. For a random field the program also recomputes the action with an explicit neighbour index, independently of `np.roll`:

{{12.1}}

The constant field tests the potential; the random field tests the difference operator in all four directions, including the wrap-around.

#### Lattice Momentum and the Free Propagator

Fourier analysis on a periodic lattice uses the plane waves `e^{ip·x}` with `p_μ = 2πk_μ/L`, `k_μ = 0, …, L − 1`. Momenta that differ by `2π` give the same wave on the sites, so the distinct momenta fill the **Brillouin zone** `−π < p_μ ≤ π` (in physical units, `|p_μ| ≤ π/a`), a name borrowed from the electrons of a crystal. A wave shorter than two lattice spacings cannot be represented: it is indistinguishable from a longer one, the aliasing of a sampled signal.

On a plane wave the forward difference acts as multiplication: `φ(x + μ̂) − φ(x) = (e^{ip_μ} − 1) φ(x)`. Its squared modulus is

    |e^{ip_μ} − 1|² = 2 − 2 cos p_μ = 4 sin²(p_μ/2) ≡ p̂_μ²,

which defines the **lattice momentum** `p̂_μ = 2 sin(p_μ/2)` (`(2/a) sin(ap_μ/2)` in physical units). The quadratic part of the action is diagonal in momentum space, `S₀ = (1/2V) Σ_p |φ̃(p)|² (p̂² + m²)`, and inverting it gives the free propagator

    G(p) = 1/(p̂² + m²),    p̂² = Σ_μ 4 sin²(p_μ/2).

For small `p`, `p̂ = p − p³/24 + …`, so the continuum `1/(p² + m²)` is recovered with corrections of relative order `p²a²`. At the edge of the zone the lattice momentum saturates at `p̂ = 2` instead of growing to `π`: the lattice is "softer" than the continuum at short wavelengths, the way a chain of masses and springs has a maximum frequency where a string has none. The function `qfd.lattice_propagator_fourier(shape, mass)` evaluates `G(x) = (1/V)Σ_p e^{ip·x}/(p̂² + m²)` with a fast Fourier transform.

**Example 12.2** (lattice momentum of a plane wave). The wave `cos(kn)` on a ring of `L = 16` sites with `k = 2π·3/16` has kinetic action `½ Σ_n (cos(k(n+1)) − cos(kn))²`. Since the average of `sin²` over a full number of periods is ½, this is `(L/4) p̂²`; the continuum would give `(L/4) k²`. The program checks this, tabulates `p̂/p` across the zone, and confirms on an 8×8 lattice that the momentum-space propagator is the inverse of the action's matrix `qfd.free_field_kernel`:

{{12.2}}

At a fifth of the zone, `p̂` is within 3% of `p`; at the zone edge it is 36% short, `p̂/p = 2/π`. Any lattice quantity dominated by momenta near `π/a` is therefore not a good approximation to its continuum counterpart, and quantities that are dominated by small momenta are. That is the whole art of the continuum limit, in one table.

#### The Lattice Cutoff Compared with Chapter 4

In Chapter 4 the ultraviolet divergences of loop integrals were tamed by a regulator: a hard momentum cutoff `|k| < Λ`, Pauli–Villars subtractions, or dimensional regularization. The lattice is one more regulator, and the simplest divergent integral shows how it compares. The **tadpole**, the one-loop mass correction of `φ⁴` theory, is proportional to `G(x = 0) = ∫ d⁴p/(2π)⁴ 1/(p² + m²)`, quadratically divergent in the continuum. On the lattice the integral runs over the Brillouin zone, and it is finite:

    G(0) = ∫_{−π}^{π} d⁴p/(2π)⁴ 1/(p̂² + m²)    (in units of 1/a²).

A neat trick evaluates it. Write `1/A = ∫_0^∞ e^{−tA} dt` with `A = p̂² + m² = m² + 8 − 2Σ_μ cos p_μ`; each momentum integral then factorizes, and `(1/2π)∫ e^{2t cos p} dp = I₀(2t)`, the modified Bessel function. So

    G(0) = ∫_0^∞ dt e^{−m²t} [e^{−2t} I₀(2t)]⁴,

a single integral. At large `t`, `e^{−2t}I₀(2t) → 1/√(4πt)`, the integrand falls like `1/(16π²t²)`, and the integral converges even at `m = 0`.

**Example 12.3** (the lattice tadpole: a cutoff without perturbation theory). The program evaluates the Bessel integral, compares it at `m = 0.5` with the direct momentum sum on a `32⁴` lattice, and then examines how `G(0)` depends on a small mass:

{{12.3}}

Three lessons sit in these lines. First, the massless value `G(0) = 0.15493339/a²` diverges like `1/a²` as `a → 0`: the quadratic divergence of the continuum reappears as a power of the inverse lattice spacing, as it must. Second, its coefficient is the lattice's own: a sphere `|p| < Λ = π/a` would give `Λ²/(16π²) = 1/(16a²)`, two and a half times smaller. Power divergences have regulator-dependent coefficients, which is why no physical prediction can depend on them; they are absorbed into the bare mass, exactly as the counterterms of Chapter 5 recalibrate an instrument. Third, the mass dependence carries a logarithm, `G(m) − G(0) ≈ (m²/16π²) ln m² + c m²`, and the program finds its coefficient by differentiating in `ln m²` between `m = 10⁻³` and `10⁻⁴`: `1/(16π²)` to five digits, the same coefficient as with any continuum regulator. Logarithmic divergences are universal, because they come from the region `m ≪ p ≪ 1/a`, where the lattice and the continuum agree; the constant `c` is not. This is the regulator independence of Chapter 4 seen from the lattice side.

#### Exercises

**Exercise 12.1.** Derive the free propagator `1/(p̂² + m²)` by writing the quadratic lattice action as `½ φᵀAφ` and showing that the plane waves are eigenvectors of `A`. What is the largest eigenvalue of `A` in `d` dimensions?

<details><summary>Answer</summary>

`A = −Δ_lat + m²`, where `(Δ_lat φ)(x) = Σ_μ [φ(x+μ̂) + φ(x−μ̂) − 2φ(x)]`, because each bond `(φ(x+μ̂) − φ(x))²` contributes `φ(x)²` to two sites and `−2φ(x)φ(x+μ̂)` to the cross term. On `e^{ip·x}`, `Δ_lat` gives `Σ_μ (e^{ip_μ} + e^{−ip_μ} − 2) = −Σ_μ 4 sin²(p_μ/2) = −p̂²`, so `A e^{ip·x} = (p̂² + m²) e^{ip·x}`, and the inverse of a diagonal operator is `1/(p̂² + m²)`. The largest eigenvalue is at the corner `p = (π, …, π)`: `4d + m²`.

</details>

**Exercise 12.2.** A free scalar of mass `m` on a lattice with continuous Euclidean time decays like `e^{−E t}`; with discrete time it decays like `e^{−Ê n}`, where `Ê` solves `p̂₀² = −(m² + p̂²_spatial)` at `p₀ = iÊ`. Show that `cosh Ê = 1 + (m² + p̂²)/2` and evaluate `Ê` at zero spatial momentum for `m = 0.5`. Compare with Chapter 2's lattice mass.

<details><summary>Answer</summary>

The time-momentum propagator `1/(4 sin²(p₀/2) + M²)`, `M² = m² + p̂²`, has its pole where `4 sin²(p₀/2) = −M²`. At `p₀ = iÊ`, `sin(iÊ/2) = i sinh(Ê/2)`, so `4 sinh²(Ê/2) = M²`, i.e. `2 cosh Ê − 2 = M²`. At `p = 0`: `Ê = 2 arcsinh(m/2) = 0.494933` for `m = 0.5`, a little below `m`. This is `qfd.lattice_mass(0.5, 1.0)`, the lattice mass `m̂` of Chapter 2: the decay rate of a lattice correlator is not the parameter in the action.

</details>

**Exercise 12.3.** The lattice momentum `p̂²` of a scalar vanishes only at `p = 0`. Why does this matter? Contrast it with the function `Σ_μ sin² p_μ` that will appear for fermions in Section 12.4.2.

<details><summary>Answer</summary>

The zeros of the inverse propagator are the low-energy particles of the theory. `p̂² = Σ 4 sin²(p_μ/2)` vanishes only where every `p_μ = 0`, so the scalar lattice theory has one light particle, as the continuum does. `Σ_μ sin² p_μ` also vanishes when any `p_μ = π`, at the `2^d` corners of the zone: a first-order operator built from symmetric differences has extra zeros, and each is an extra particle.

</details>

### 12.1.2 Gauge Fields on Links

A gauge field cannot be discretized by replacing derivatives with differences: the difference `ψ(x + μ̂) − ψ(x)` of a charged field compares two values that transform with different phases, and the result has no definite gauge transformation. Wilson's solution keeps the gauge symmetry exact by putting the gauge field on the links between sites.

#### Parallel Transporters and Exact Gauge Invariance

Recall from Chapter 9 why the covariant derivative exists. Under a local transformation `ψ(x) → Ω(x)ψ(x)`, with `Ω(x)` in U(1) or SU(N), the field at two points transforms differently, so comparing them needs a connection that carries the phase from one point to the other. On a lattice the natural object is the **link variable** or **parallel transporter**

    U_μ(x) = e^{i a g A_μ(x)},

an element of the gauge group attached to the link from `x` to `x + μ̂` (for SU(N), `A_μ = A_μ^a T^a` with `Tr T^aT^b = ½δ^{ab}`). Its defining property is the transformation law

    U_μ(x) → Ω(x) U_μ(x) Ω†(x + μ̂),

which makes `ψ̄(x) U_μ(x) ψ(x + μ̂)` invariant: the `Ω†(x)` from `ψ̄(x)` cancels the `Ω(x)` on the left of the link, and the `Ω†(x + μ̂)` on its right cancels the `Ω(x + μ̂)` of `ψ(x + μ̂)`. The link variable is a tiny Wilson line of length `a`. A charged particle hopping from `x + μ̂` to `x` picks up the phase `U_μ(x)`, like a traveller whose currency is converted at every border by the local exchange rate.

The **plaquette** is the product of links around the smallest closed square of the lattice, an elementary square in the `μν` plane:

    U_p = U_μ(x) U_ν(x + μ̂) U_μ†(x + ν̂) U_ν†(x).

Each `Ω` at an internal corner cancels between consecutive links, and only `Ω(x) … Ω†(x)` survives, so `Tr U_p` is gauge invariant. For U(1), with `U = e^{iθ}`, the plaquette is a phase `e^{iθ_p}` and its angle is

    θ_p(x, y) = θ₁(x, y) + θ₂(x+1, y) − θ₁(x, y+1) − θ₂(x, y),

which is `qfd.u1_plaquette_angles(theta)` for a two-dimensional field stored as an array of shape `(2, L, L)`. A gauge transformation `Ω(x) = e^{iα(x)}` shifts each link angle by `α(x) − α(x + μ̂)`, and the four shifts cancel around the square: a discrete version of the statement that the curl of a gradient vanishes.

**Example 12.4** (gauge invariance of the plaquette). The program draws a random 8×8 U(1) field, applies a random gauge transformation, and compares links, plaquettes and the Wilson action of the next topic:

{{12.4}}

Individual link angles change by up to π; the plaquettes change by rounding only, and so does the Wilson action. A quantity that is not gauge invariant, the sum of the cosines of the link angles, changes completely. This is the exactness Wilson's construction buys. The continuum regulators of Chapter 4 either broke gauge invariance (a momentum cutoff on the photon) or preserved it only by working in a fictitious dimension; the lattice preserves it configuration by configuration, at any spacing, with no expansion. Elitzur's theorem, that a local gauge symmetry cannot break spontaneously, is a statement about this exact lattice symmetry.

#### The Plaquette and Wilson's Action

For a smooth field the plaquette is close to the identity, and its deviation measures the field strength. Expanding `U_μ(x) = e^{iagA_μ(x)}` around the corner `x` with the Baker–Campbell–Hausdorff formula, the four exponents combine to

    U_p = exp(i a² g F_μν(x) + O(a³)),    F_μν = ∂_μA_ν − ∂_νA_μ − ig[A_μ, A_ν]:

the plaquette is the parallel transport around a small loop, and by Stokes's theorem that is the flux of `F` through it. Wilson's (1974) action sums a gauge-invariant function of every plaquette, chosen to vanish for `U_p = 1`:

    S_W = β Σ_p (1 − (1/N) Re Tr U_p),    β = 2N/g²    (SU(N), d = 4);
    S_W = β Σ_p (1 − cos θ_p),            β = 1/(g² a^{4−d})    (U(1)).

The normalization follows from the expansion. With `X = a²gF_μν`, `1 − (1/N) Re Tr e^{iX} = (1/2N) Tr X² + O(X⁴) = (a⁴g²/2N) Tr F_μν²`. Multiplying by `β = 2N/g²` leaves `a⁴ Tr F_μν² = ½ a⁴ Σ_a (F_μν^a)²` per plaquette. Summing over the plaquettes, one for each site and each pair `μ < ν`, and turning `a⁴Σ_x` into `∫d⁴x`, gives

    S_W → ∫ d⁴x ½ Σ_{μ<ν} Σ_a (F^a_μν)² = ∫ d⁴x ¼ Σ_{μ,ν} F^a_μν F^a_μν,

the Euclidean Yang–Mills action of Chapter 9. For U(1), `1 − cos θ_p ≈ θ_p²/2 = ½a⁴g²F_μν²`, and `β = 1/(g²a^{4−d})` reproduces `¼∫F²` in `d` dimensions. In two dimensions the coupling `g` has mass dimension one, and `β = 1/(g²a²)` is the dimensionless combination: small `a` means large `β`. In four dimensions `g` is dimensionless and `β = 2N/g²` is just the inverse coupling.

The choice of `Re Tr U_p` is not unique. Any function with the right expansion gives the same continuum limit; the differences are terms of order `a²` (operators of dimension six), which vanish as `a → 0`. That freedom is used in practice to build "improved" actions whose `O(a²)` errors are smaller, and it is the lattice version of universality: many microscopic theories, one continuum limit, as different metals boil alike.

**Example 12.5** (Wilson's action for small plaquettes, U(1), SU(2) and SU(3)). Take `U_p = e^{iεX}` with `X = 1` for U(1) and `X` a random traceless Hermitian matrix with `Tr X² = ½` for SU(2) and SU(3), built from `qfd.sun_generators`, and compare `1 − (1/N) Re Tr U_p` with its leading term `ε² Tr X²/(2N)`:

{{12.5}}

The ratio approaches 1 with a correction of relative order `ε²`, which is the `O(a²)` lattice artefact. The next term of the series is `1 − ε² Tr X⁴/(12 Tr X²)`; for U(1) it is `1 − ε²/12`, and for SU(2) and SU(3) it is `1 − ε²/48`, the same for both, because every traceless Hermitian 2×2 or 3×3 matrix obeys `Tr X⁴ = ½(Tr X²)²` (a consequence of the Cayley–Hamilton theorem). The program also checks each number against the Taylor series of `Re Tr e^{iεX}`.

#### Compactness and Topology on the Lattice

The link variable is a group element, not the potential `A_μ` itself. For U(1) this means the angle `θ` and `θ + 2π` are the same link: the theory is **compact U(1)**. The Wilson action `β(1 − cos θ_p)` is periodic in each plaquette angle, and the path integral is over the compact group with its Haar measure, `∫Π_links dθ/(2π)`, a finite integral even before gauge fixing. Compactness has two consequences that no continuum perturbation theory sees. One is the existence of configurations with large plaquette angles, `θ_p ≈ π`, that are lattice artefacts with action `2β`; in four-dimensional compact U(1) they are magnetic monopoles, which confine at strong coupling. The other is topology.

In Chapter 11 the topological charge `Q` of a two-dimensional U(1) field was defined on a lattice as

    Q = (1/2π) Σ_p arg e^{iθ_p},

with `arg` taking values in `(−π, π]`. On a torus `Q` is exactly an integer for *any* configuration, smooth or random, as Lüscher (1982) showed in general: every link appears in two plaquettes with opposite signs, so the unwrapped angles `θ_p` sum to zero, and replacing each by its principal value changes it by a multiple of `2π`. `qfd.u1_topological_charge(theta)` computes `Q`, and `qfd.u1_charge_q_field(L, q)` builds the smoothest field of charge `q`, with the same flux `2πq/L²` through every plaquette: a two-dimensional "instanton" spread evenly over the torus.

**Example 12.6** (a field of topological charge q). The Wilson action of the uniform-flux field is `βV(1 − cos(2πq/V))`, `V = L²`; for large `V` it approaches `2π²βq²/V`:

{{12.6}}

The continuum value has a simple meaning. Since `θ_p = a²gF₁₂`, a total charge `q` means a total flux `g∫F₁₂ d²x = 2πq`; spread evenly over the area `A`, it gives `F₁₂ = 2πq/(gA)`, and the action `½∫F₁₂² d²x` is `(2πq)²/(2g²A) = 2π²q²β/V`, with `β = 1/(g²a²)` and `V = A/a²`. It falls as the volume grows: in two dimensions, unlike four, topology costs almost nothing in a large box. Spreading flux out is cheap, the way a fixed amount of paint covers a larger wall in a thinner coat. The 200 random fields at the end show that the integer property needs no smoothness: `Q` ranges from −6 to +9 and is an integer to rounding.

#### Exercises

**Exercise 12.4.** For two-dimensional U(1) with `U_μ(x) = e^{iagA_μ(x)}`, expand `θ_p` to second order in `a` around the centre of the plaquette and show that `1 − cos θ_p = ½a⁴g²F₁₂² + O(a⁶)`.

<details><summary>Answer</summary>

`θ_p = ag[A₁(x) + A₂(x + a1̂) − A₁(x + a2̂) − A₂(x)]`. Expand each `A_μ` about the centre `c = x + a(1̂ + 2̂)/2` of the plaquette. The values at `c` cancel between opposite sides, the first derivatives give `a²g(∂₁A₂ − ∂₂A₁)(c) = a²gF₁₂(c)`, and the second-derivative terms cancel by the symmetry of the square about its centre, so `θ_p = a²gF₁₂(c) + O(a⁴)`. Then `1 − cos θ_p = θ_p²/2 − θ_p⁴/24 + … = ½a⁴g²F₁₂² + O(a⁶)`.

</details>

**Exercise 12.5.** For SU(N), show that the choice `β = 2N/g²` gives the continuum normalization `¼∫F^aF^a`, and find the corresponding `β` for SU(3) at `g = 1`.

<details><summary>Answer</summary>

As in the text: `1 − (1/N) Re Tr e^{iX} = Tr X²/(2N) + O(X⁴)` with `X = a²gF`, and `Tr F² = ½ Σ_a (F^a)²`, so `β × (a⁴g²/2N) × ½(F^a)² = a⁴(F^a)²/2` per plaquette when `β = 2N/g²`; summing over `μ < ν` gives `¼Σ_{μν}`. For SU(3) at `g = 1`, `β = 6`, the region where most quenched SU(3) simulations are done.

</details>

**Exercise 12.6.** Compute the action of the charge-1 field on the 8×8 torus at `β = 4` and compare with `2π²β/V`. What is the ratio of the Boltzmann weights `e^{−S}` of the smooth `Q = 1` field and of the empty field?

<details><summary>Answer</summary>

`S = βV(1 − cos(2π/64)) = 256 × 0.0048153 = 1.232710`, against `2π²·4/64 = 1.233701`. The weight ratio is `e^{−1.23} ≈ 0.29`: a smooth unit of topology is cheap on this lattice. The program prints both actions.

</details>

</content>
</invoke>
