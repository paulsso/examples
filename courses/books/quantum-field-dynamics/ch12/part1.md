# Chapter 12 — Lattice Field Theory

Every chapter so far has computed a quantum field theory by expanding in a small coupling. None of this says what happens when the coupling is large. The proton mass, the confinement of quarks and the topological structure of the vacuum live at couplings where every series diverges or never starts. The tool that reaches them is the subject of this last chapter: put Euclidean spacetime on a finite grid of points, turn the path integral into an ordinary integral over finitely many variables, and evaluate that integral by Monte Carlo.

The idea is Wilson's (1974), and it has a simple picture. A lattice is a crystal of spacetime. Matter fields live on the atoms of the crystal, at the sites; gauge fields live on the bonds between them, as the phases a charged particle picks up when it hops from one site to the next. The spacing `a` is the shortest length the theory can resolve, so `π/a` is an ultraviolet cutoff, and unlike the cutoffs of [Chapter 4](04-loops-regularization.md) it is imposed before any expansion and preserves gauge invariance exactly. The Euclidean path integral of [Chapter 2](02-euclidean-lattice.md) becomes the partition function of a statistical-mechanics system, and the methods that simulate magnets simulate quantum fields. The computational-physics book's Chapter 10 built those methods for the Ising model; this chapter uses them and adds what a field theorist needs on top.

After this chapter you can write lattice actions for scalars and gauge fields and see why gauge invariance survives; solve two-dimensional compact U(1) gauge theory exactly; simulate it with `qfd.u1_metropolis` and attach honest error bars by autocorrelation analysis and binning; recognise the topological charge as the slowest mode of the simulation; take a continuum limit and measure its `O(a²)` corrections; and explain why fermions double on a lattice and how Wilson's term and the Ginsparg–Wilson relation answer it. Lattice quantities are in lattice units, `a = 1`, unless a formula shows `a`, and the signature is Euclidean throughout. The table lists the main reunions with earlier chapters.

| Idea in this chapter | Where it appeared before | What changes here |
|---|---|---|
| lattice action and propagator `1/(p̂² + m²)` | the Euclidean lattice, [Chapter 2](02-euclidean-lattice.md) | the lattice is the definition of the theory, not a tool to evaluate it |
| a cutoff `π/a` and power divergences | regularization, [Chapter 4](04-loops-regularization.md) | the cutoff respects gauge invariance and needs no expansion |
| `aΛ = exp(−4π²β/(Nβ₀))` | dimensional transmutation, [Chapter 10](10-asymptotic-freedom.md) | it tells us how to send `a → 0` |
| integer topological charge `Q` | instantons and topology, [Chapter 11](11-anomalies-instantons.md) | it becomes the slowest mode of the Markov chain |
| fermion species and the axial anomaly | anomalies, [Chapter 11](11-anomalies-instantons.md) | the lattice cannot have one chiral fermion |

All numbers come from `book/examples/ch12.py`; the notebook `notebooks/ch12-lattice-field-theory.ipynb` draws the plots described here in words.

## 12.1 The Lattice as a Regulator

We put fields on a grid: first a scalar, whose discretization is close to the finite differences of numerical analysis, then a gauge field, whose discretization is not, because it must keep gauge invariance exact.

### 12.1.1 Scalar Fields on a Hypercubic Lattice

The simplest lattice field theory is the `φ⁴` theory of the earlier chapters with derivatives replaced by differences. It has an action of finitely many variables, a momentum in a bounded zone, and a cutoff built into the geometry.

#### Discretizing the Euclidean Action

The continuum Euclidean action of a real scalar with the `λφ⁴/4!` interaction is

    S = ∫ d^dx [ ½ (∂_μφ)² + ½ m² φ² + (λ/4!) φ⁴ ].

Replace the continuum by a **hypercubic lattice**: the points `x = an`, `n ∈ ℤ^d`, with `L` sites along each axis and periodic boundaries, a `d`-dimensional torus of `V = L^d` sites. With `μ̂` the unit vector in direction `μ`, the integral becomes a sum, `∫d^dx → a^d Σ_x`, and the derivative a forward difference, `(φ(x + aμ̂) − φ(x))/a`:

    S = Σ_x a^d [ ½ Σ_μ ((φ(x+aμ̂) − φ(x))/a)² + ½ m² φ(x)² + (λ/24) φ(x)⁴ ].

Measured in units of `a` (the field as `a^{(d−2)/2}φ`, the mass as `am`, the coupling as `a^{4−d}λ`), this is, with `a = 1`,

    S = Σ_x [ ½ Σ_μ (φ(x+μ̂) − φ(x))² + ½ m² φ(x)² + (λ/24) φ(x)⁴ ],

which is exactly what `qfd.phi4_lattice_action(phi, m2, lam)` computes for an array `phi` with one axis per dimension:

```python
kin = sum(np.sum((np.roll(phi, -1, axis=ax) - phi) ** 2) for ax in range(phi.ndim))
return float(0.5 * kin + np.sum(0.5 * m2 * phi**2 + lam / 24 * phi**4))
```

The `np.roll` by `−1` fetches the neighbour `φ(x + μ̂)`, wrap-around included. The path integral is now an ordinary integral over `V` real numbers, `Z = ∫Π_x dφ(x) e^{−S[φ]}`: the partition function of a spin system whose "spins" are real numbers with the weight `e^{−m²φ²/2 − λφ⁴/24}` at each site, coupled ferromagnetically to their `2d` neighbours. The bridge of [Chapter 2](02-euclidean-lattice.md#23-the-free-field-on-a-lattice) is now literal: the correlation length in lattice units, `ξ/a`, is the inverse of the lowest mass in lattice units.

**Example 12.1** (the `φ⁴` action of a constant field). For a constant field the gradient term vanishes and `S = V(m²φ²/2 + λφ⁴/24)`. On a `4⁴` lattice with `m² = 0.3`, `λ = 2` and `φ = 0.7` the potential per site is `0.0735 + 0.0200083 = 0.0935083`. A random field tests the differences against an explicit neighbour index:

{{12.1}}

#### Lattice Momentum and the Free Propagator

Fourier analysis on a periodic lattice uses plane waves `e^{ip·x}` with `p_μ = 2πk_μ/L`. Momenta that differ by `2π` give the same wave on the sites, so the distinct momenta fill the **Brillouin zone** `−π < p_μ ≤ π` (`|p_μ| ≤ π/a` in physical units): a wave shorter than two spacings is aliased onto a longer one, as in a sampled signal. On a plane wave the forward difference multiplies by `e^{ip_μ} − 1`, whose squared modulus is

    |e^{ip_μ} − 1|² = 2 − 2 cos p_μ = 4 sin²(p_μ/2) ≡ p̂_μ²,

which defines the **lattice momentum** `p̂_μ = 2 sin(p_μ/2)`. The quadratic action is diagonal in momentum space, and inverting it gives the free propagator

    G(p) = 1/(p̂² + m²),    p̂² = Σ_μ 4 sin²(p_μ/2).

For small `p`, `p̂ = p − p³/24 + …`, and the continuum `1/(p² + m²)` returns with relative corrections of order `p²a²`. At the zone edge `p̂` saturates at 2 instead of growing to `π`, the way a chain of masses and springs has a maximum frequency where a string has none. `qfd.lattice_propagator_fourier(shape, mass)` evaluates `G(x)` with a fast Fourier transform.

**Example 12.2** (lattice momentum of a plane wave). The wave `cos(kn)` on a ring of 16 sites, `k = 2π·3/16`, has kinetic action `(L/4)p̂²` (the average of `sin²` over whole periods is ½), where the continuum gives `(L/4)k²`. The program also tabulates `p̂/p` and checks the propagator against the inverse of `qfd.free_field_kernel`:

{{12.2}}

At a twentieth of the zone `p̂` is within 0.1% of `p`; at the edge it is 36% short, `p̂/p = 2/π`. Quantities dominated by small momenta approximate the continuum well, those dominated by momenta near `π/a` do not: the art of the continuum limit in one table.

#### The Lattice Cutoff Compared with Chapter 4

In [Chapter 4](04-loops-regularization.md#42-regulating-the-one-loop-bubble) ultraviolet divergences were tamed by a regulator. The lattice is one more, and the simplest divergent integral shows how it compares. The **tadpole**, the one-loop mass correction of `φ⁴` theory, is proportional to `G(x = 0)`, quadratically divergent in the continuum but finite on the lattice:

    G(0) = ∫_{−π}^{π} d⁴p/(2π)⁴ 1/(p̂² + m²)    (in units of 1/a²).

To evaluate it, write `1/A = ∫_0^∞ e^{−tA} dt` with `A = m² + 8 − 2Σ_μ cos p_μ`; each momentum integral factorizes, and `(1/2π)∫e^{2t cos p}dp = I₀(2t)`, so

    G(0) = ∫_0^∞ dt e^{−m²t} [e^{−2t} I₀(2t)]⁴,

a single integral, convergent even at `m = 0` because `e^{−2t}I₀(2t) → 1/√(4πt)`.

**Example 12.3** (the lattice tadpole: a cutoff without perturbation theory). The Bessel integral, checked at `m = 0.5` against the momentum sum on a `32⁴` lattice, and its dependence on a small mass:

{{12.3}}

Three lessons sit here. The massless `G(0) = 0.15493339/a²` diverges like `1/a²`: the quadratic divergence reappears as a power of the inverse spacing. Its coefficient is the lattice's own; a sphere `|p| < π/a` gives `1/(16a²)`, two and a half times less. Power divergences are regulator dependent and are absorbed into the bare mass, as the counterterms of [§5.1.2](05-phi4-renormalization.md#512-one-loop-the-tadpole-and-the-mass) recalibrate an instrument. The logarithm, `G(m) − G(0) ≈ (m²/16π²) ln m² + cm²`, has the coefficient `1/(16π²)` to five digits, as with any continuum regulator: logarithms come from `m ≪ p ≪ 1/a`, where lattice and continuum agree, and are universal; the constant `c` is not.

#### Exercises

**Exercise 12.1.** Derive the free propagator `1/(p̂² + m²)` by writing the quadratic lattice action as `½ φᵀAφ` and showing that the plane waves are eigenvectors of `A`. What is the largest eigenvalue of `A` in `d` dimensions?

<details><summary>Answer</summary>

`A = −Δ_lat + m²`, where `(Δ_lat φ)(x) = Σ_μ [φ(x+μ̂) + φ(x−μ̂) − 2φ(x)]`, because each bond `(φ(x+μ̂) − φ(x))²` contributes `φ(x)²` to two sites and `−2φ(x)φ(x+μ̂)` to the cross term. On `e^{ip·x}`, `Δ_lat` gives `Σ_μ (e^{ip_μ} + e^{−ip_μ} − 2) = −Σ_μ 4 sin²(p_μ/2) = −p̂²`, so `A e^{ip·x} = (p̂² + m²) e^{ip·x}`, and the inverse of a diagonal operator is `1/(p̂² + m²)`. The largest eigenvalue is at the corner `p = (π, …, π)`: `4d + m²`.

</details>

**Exercise 12.2.** A free scalar of mass `m` on a lattice with continuous Euclidean time decays like `e^{−E t}`; with discrete time it decays like `e^{−Ê n}`, where `Ê` solves `p̂₀² = −(m² + p̂²_spatial)` at `p₀ = iÊ`. Show that `cosh Ê = 1 + (m² + p̂²)/2` and evaluate `Ê` at zero spatial momentum for `m = 0.5`. Compare with the lattice mass of [Chapter 2](02-euclidean-lattice.md).

<details><summary>Answer</summary>

The time-momentum propagator `1/(4 sin²(p₀/2) + M²)`, `M² = m² + p̂²`, has its pole where `4 sin²(p₀/2) = −M²`. At `p₀ = iÊ`, `sin(iÊ/2) = i sinh(Ê/2)`, so `4 sinh²(Ê/2) = M²`, i.e. `2 cosh Ê − 2 = M²`. At `p = 0`: `Ê = 2 arcsinh(m/2) = 0.494933` for `m = 0.5`, a little below `m`. This is `qfd.lattice_mass(0.5, 1.0)`, the lattice mass `m̂` of [§2.3.3](02-euclidean-lattice.md#233-where-it-fails-the-lattice-mass-is-not-the-bare-mass): the decay rate of a lattice correlator is not the parameter in the action.

</details>

### 12.1.2 Gauge Fields on Links

A difference `ψ(x + μ̂) − ψ(x)` of a charged field compares values that transform with different phases. Wilson's solution puts the gauge field on the links between sites.

#### Parallel Transporters and Exact Gauge Invariance

As in [§9.1](09-gauge-theories.md#91-non-abelian-gauge-invariance), comparing a charged field at two points under `ψ(x) → Ω(x)ψ(x)` needs a connection. On a lattice it is the **link variable** or **parallel transporter**

    U_μ(x) = e^{i a g A_μ(x)},

a group element on the link from `x` to `x + μ̂` (for SU(N), `A_μ = A_μ^aT^a`, `Tr T^aT^b = ½δ^{ab}`), transforming as

    U_μ(x) → Ω(x) U_μ(x) Ω†(x + μ̂),

so that `ψ̄(x)U_μ(x)ψ(x + μ̂)` is invariant. A charged particle hopping along a link picks up its phase, like a traveller whose currency is converted at every border. The **plaquette** is the product of links around an elementary square:

    U_p = U_μ(x) U_ν(x + μ̂) U_μ†(x + ν̂) U_ν†(x).

The `Ω`s cancel at the corners, so `Tr U_p` is gauge invariant. For U(1), `U = e^{iθ}`, the plaquette angle is

    θ_p(x, y) = θ₁(x, y) + θ₂(x+1, y) − θ₁(x, y+1) − θ₂(x, y),

computed by `qfd.u1_plaquette_angles(theta)` for a field of shape `(2, L, L)`. A gauge transformation `e^{iα(x)}` shifts each link angle by `α(x) − α(x + μ̂)`, and the shifts cancel around the square, as the curl of a gradient vanishes.

**Example 12.4** (gauge invariance of the plaquette). A random 8×8 field and a random gauge transformation:

{{12.4}}

Links change by up to π; plaquettes and the Wilson action change by rounding only; the non-invariant sum of link cosines changes completely. The momentum cutoffs of [§4.4](04-loops-regularization.md#44-where-a-cutoff-fails-gauge-invariance) broke gauge invariance; the lattice keeps it configuration by configuration, at any spacing.

#### The Plaquette and Wilson's Action

For a smooth field, combining the four exponents with the Baker–Campbell–Hausdorff formula gives

    U_p = exp(i a² g F_μν(x) + O(a³)),    F_μν = ∂_μA_ν − ∂_νA_μ − ig[A_μ, A_ν]:

the parallel transport around a small loop is the flux of `F` through it. Wilson's (1974) action sums a gauge-invariant function of each plaquette that vanishes at `U_p = 1`:

    S_W = β Σ_p (1 − (1/N) Re Tr U_p),    β = 2N/g²    (SU(N), d = 4);
    S_W = β Σ_p (1 − cos θ_p),            β = 1/(g² a^{4−d})    (U(1)).

With `X = a²gF_μν`, `1 − (1/N) Re Tr e^{iX} = (1/2N) Tr X² + O(X⁴)`; times `β = 2N/g²` this is `a⁴ Tr F_μν² = ½a⁴Σ_a(F^a_μν)²` per plaquette, and summing over sites and pairs `μ < ν` gives

    S_W → ∫ d⁴x ½ Σ_{μ<ν} Σ_a (F^a_μν)² = ∫ d⁴x ¼ Σ_{μ,ν} F^a_μν F^a_μν,

the Yang–Mills action of [Chapter 9](09-gauge-theories.md). For U(1), `1 − cos θ_p ≈ ½a⁴g²F_μν²`. In two dimensions `g` has mass dimension one and `β = 1/(g²a²)`: small `a` means large `β`. Other functions of `U_p` with the same expansion differ by `O(a²)` terms and share the continuum limit, the lattice face of universality; "improved" actions exploit this freedom.

**Example 12.5** (Wilson's action for small plaquettes, U(1), SU(2) and SU(3)). With `U_p = e^{iεX}`, `X = 1` for U(1) and a random traceless Hermitian `X` with `Tr X² = ½` (from `qfd.sun_generators`):

{{12.5}}

The ratio approaches 1 with the `O(ε²)` correction `−ε²Tr X⁴/(12 Tr X²)`, which is `−ε²/12` for U(1) and `−ε²/48` for both SU(2) and SU(3), because traceless Hermitian 2×2 and 3×3 matrices obey `Tr X⁴ = ½(Tr X²)²` (Cayley–Hamilton).

#### Compactness and Topology on the Lattice

The link variable is a group element: `θ` and `θ + 2π` are the same link, and the theory is **compact U(1)**, integrated with the Haar measure `Π dθ/2π`. Compactness allows plaquettes near `θ_p = π`, lattice artefacts that are monopoles in four dimensions, and it allows topology. The charge of [§11.4.3](11-anomalies-instantons.md#1143-topological-charge-on-a-lattice),

    Q = (1/2π) Σ_p arg e^{iθ_p},

with `arg ∈ (−π, π]`, is an integer on a torus for *any* configuration (Lüscher 1982): each link enters two plaquettes with opposite signs, so the unwrapped `θ_p` sum to zero, and taking principal values changes the sum by multiples of `2π`. `qfd.u1_topological_charge` computes `Q`; `qfd.u1_charge_q_field(L, q)` builds a field of uniform flux `2πq/L²`, a two-dimensional "instanton" spread over the torus.

**Example 12.6** (a field of topological charge q). Its action `βV(1 − cos(2πq/V))` approaches `2π²βq²/V`:

{{12.6}}

In the continuum, a flux `g∫F₁₂ = 2πq` spread over area `A` gives action `½∫F₁₂² = 2π²q²/(g²A) = 2π²q²β/V`. It falls with the volume: in two dimensions topology is cheap in a large box, like a fixed amount of paint on a larger wall. The random fields show that `Q` is an integer without any smoothness.

#### Exercises

**Exercise 12.3.** For two-dimensional U(1) with `U_μ(x) = e^{iagA_μ(x)}`, expand `θ_p` to second order in `a` around the centre of the plaquette and show that `1 − cos θ_p = ½a⁴g²F₁₂² + O(a⁶)`.

<details><summary>Answer</summary>

`θ_p = ag[A₁(x) + A₂(x + a1̂) − A₁(x + a2̂) − A₂(x)]`. Expand each `A_μ` about the centre `c = x + a(1̂ + 2̂)/2` of the plaquette. The values at `c` cancel between opposite sides, the first derivatives give `a²g(∂₁A₂ − ∂₂A₁)(c) = a²gF₁₂(c)`, and the second-derivative terms cancel by the symmetry of the square about its centre, so `θ_p = a²gF₁₂(c) + O(a⁴)`. Then `1 − cos θ_p = θ_p²/2 − θ_p⁴/24 + … = ½a⁴g²F₁₂² + O(a⁶)`.

</details>

**Exercise 12.4.** Compute the action of the charge-1 field on the 8×8 torus at `β = 4` and compare with `2π²β/V`. What is the ratio of the Boltzmann weights `e^{−S}` of the smooth `Q = 1` field and of the empty field?

<details><summary>Answer</summary>

`S = βV(1 − cos(2π/64)) = 256 × 0.0048153 = 1.232710`, against `2π²·4/64 = 1.233701`. The weight ratio is `e^{−1.23} ≈ 0.29`: a smooth unit of topology is cheap on this lattice. The program prints both actions.

</details>
