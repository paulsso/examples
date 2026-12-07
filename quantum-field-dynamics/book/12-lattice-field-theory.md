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

```text
--- Example 12.1: the phi^4 action of a constant field
4^4 lattice, m^2 = 0.3, lambda = 2, phi = 0.7 everywhere:
  S = 23.938133;  V (m^2 phi^2/2 + lambda phi^4/24) = 256 x 0.09350833 = 23.938133
  random field (seed 12): S = 1032.128031, by an explicit neighbour loop 1032.128031
```

#### Lattice Momentum and the Free Propagator

Fourier analysis on a periodic lattice uses plane waves `e^{ip·x}` with `p_μ = 2πk_μ/L`. Momenta that differ by `2π` give the same wave on the sites, so the distinct momenta fill the **Brillouin zone** `−π < p_μ ≤ π` (`|p_μ| ≤ π/a` in physical units): a wave shorter than two spacings is aliased onto a longer one, as in a sampled signal. On a plane wave the forward difference multiplies by `e^{ip_μ} − 1`, whose squared modulus is

    |e^{ip_μ} − 1|² = 2 − 2 cos p_μ = 4 sin²(p_μ/2) ≡ p̂_μ²,

which defines the **lattice momentum** `p̂_μ = 2 sin(p_μ/2)`. The quadratic action is diagonal in momentum space, and inverting it gives the free propagator

    G(p) = 1/(p̂² + m²),    p̂² = Σ_μ 4 sin²(p_μ/2).

For small `p`, `p̂ = p − p³/24 + …`, and the continuum `1/(p² + m²)` returns with relative corrections of order `p²a²`. At the zone edge `p̂` saturates at 2 instead of growing to `π`, the way a chain of masses and springs has a maximum frequency where a string has none. `qfd.lattice_propagator_fourier(shape, mass)` evaluates `G(x)` with a fast Fourier transform.

**Example 12.2** (lattice momentum of a plane wave). The wave `cos(kn)` on a ring of 16 sites, `k = 2π·3/16`, has kinetic action `(L/4)p̂²` (the average of `sin²` over whole periods is ½), where the continuum gives `(L/4)k²`. The program also tabulates `p̂/p` and checks the propagator against the inverse of `qfd.free_field_kernel`:

```text
--- Example 12.2: lattice momentum of a plane wave
L = 16, k = 2 pi 3/16 = 1.1780972: S_kin = 4.9385325, (L/4) phat^2 = 4.9385325, (L/4) k^2 = 5.5516525
   p/pi    p        phat = 2 sin(p/2)   phat/p
   0.05  0.15708   0.15692             0.99897
   0.25  0.78540   0.76537             0.97450
   0.50  1.57080   1.41421             0.90032
   0.75  2.35619   1.84776             0.78421
   1.00  3.14159   2.00000             0.63662
8x8, m = 0.5: G(0) from 1/(phat^2 + m^2) = 0.38550119, from inverting the action's matrix = 0.38550119
```

At a twentieth of the zone `p̂` is within 0.1% of `p`; at the edge it is 36% short, `p̂/p = 2/π`. Quantities dominated by small momenta approximate the continuum well, those dominated by momenta near `π/a` do not: the art of the continuum limit in one table.

#### The Lattice Cutoff Compared with Chapter 4

In [Chapter 4](04-loops-regularization.md#42-regulating-the-one-loop-bubble) ultraviolet divergences were tamed by a regulator. The lattice is one more, and the simplest divergent integral shows how it compares. The **tadpole**, the one-loop mass correction of `φ⁴` theory, is proportional to `G(x = 0)`, quadratically divergent in the continuum but finite on the lattice:

    G(0) = ∫_{−π}^{π} d⁴p/(2π)⁴ 1/(p̂² + m²)    (in units of 1/a²).

To evaluate it, write `1/A = ∫_0^∞ e^{−tA} dt` with `A = m² + 8 − 2Σ_μ cos p_μ`; each momentum integral factorizes, and `(1/2π)∫e^{2t cos p}dp = I₀(2t)`, so

    G(0) = ∫_0^∞ dt e^{−m²t} [e^{−2t} I₀(2t)]⁴,

a single integral, convergent even at `m = 0` because `e^{−2t}I₀(2t) → 1/√(4πt)`.

**Example 12.3** (the lattice tadpole: a cutoff without perturbation theory). The Bessel integral, checked at `m = 0.5` against the momentum sum on a `32⁴` lattice, and its dependence on a small mass:

```text
--- Example 12.3: the lattice tadpole: a cutoff without perturbation theory
G(0) = int_BZ d^4p/(2pi)^4 1/phat^2 = 0.15493339 / a^2   (sphere |p| < pi/a: 1/16 = 0.0625)
m = 0.5: Bessel integral 0.1453879986, momentum sum on 32^4 0.1453879987
[G(m) - G(0)]/m^2: m = 1e-3: -0.117833, m = 1e-4: -0.146996
  slope in ln m^2 = 0.0063326;  continuum 1/(16 pi^2) = 0.0063326
```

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

    U_μ(x) = e^{−i a g A_μ(x)},

a group element on the link from `x` to `x + μ̂` (for SU(N), `A_μ = A_μ^aT^a`, `Tr T^aT^b = ½δ^{ab}`), transforming as

    U_μ(x) → Ω(x) U_μ(x) Ω†(x + μ̂),

so that `ψ̄(x)U_μ(x)ψ(x + μ̂)` is invariant. A charged particle hopping along a link picks up its phase, like a traveller whose currency is converted at every border. The **plaquette** is the product of links around an elementary square:

    U_p = U_μ(x) U_ν(x + μ̂) U_μ†(x + ν̂) U_ν†(x).

The `Ω`s cancel at the corners, so `Tr U_p` is gauge invariant. For U(1), `U = e^{iθ}`, the plaquette angle is

    θ_p(x, y) = θ₁(x, y) + θ₂(x+1, y) − θ₁(x, y+1) − θ₂(x, y),

computed by `qfd.u1_plaquette_angles(theta)` for a field of shape `(2, L, L)`. A gauge transformation `e^{iα(x)}` shifts each link angle by `α(x) − α(x + μ̂)`, and the shifts cancel around the square, as the curl of a gradient vanishes.

**Example 12.4** (gauge invariance of the plaquette). A random 8×8 field and a random gauge transformation:

```text
--- Example 12.4: gauge invariance of the plaquette
random 8x8 field and random gauge transformation (seed 4):
  largest change of a link angle  3.1186
  largest change of a plaquette   1.8e-15
  Wilson action at beta = 2: 118.31470981 -> 118.31470981
  sum of cos(link angle): 13.4036 -> 6.4248  (not invariant)
```

Links change by up to π; plaquettes and the Wilson action change by rounding only; the non-invariant sum of link cosines changes completely. The momentum cutoffs of [§4.4](04-loops-regularization.md#44-where-a-cutoff-fails-gauge-invariance) broke gauge invariance; the lattice keeps it configuration by configuration, at any spacing.

#### The Plaquette and Wilson's Action

For a smooth field, combining the four exponents with the Baker–Campbell–Hausdorff formula gives

    U_p = exp(−i a² g F_μν(x) + O(a³)),    F_μν = ∂_μA_ν − ∂_νA_μ − ig[A_μ, A_ν]:

the parallel transport around a small loop is the flux of `F` through it. Wilson's (1974) action sums a gauge-invariant function of each plaquette that vanishes at `U_p = 1`:

    S_W = β Σ_p (1 − (1/N) Re Tr U_p),    β = 2N/g²    (SU(N), d = 4);
    S_W = β Σ_p (1 − cos θ_p),            β = 1/(g² a^{4−d})    (U(1)).

With `X = −a²gF_μν`, `1 − (1/N) Re Tr e^{iX} = (1/2N) Tr X² + O(X⁴)`; times `β = 2N/g²` this is `a⁴ Tr F_μν² = ½a⁴Σ_a(F^a_μν)²` per plaquette, and summing over sites and pairs `μ < ν` gives

    S_W → ∫ d⁴x ½ Σ_{μ<ν} Σ_a (F^a_μν)² = ∫ d⁴x ¼ Σ_{μ,ν} F^a_μν F^a_μν,

the Yang–Mills action of [Chapter 9](09-gauge-theories.md). For U(1), `1 − cos θ_p ≈ ½a⁴g²F_μν²`. In two dimensions `g` has mass dimension one and `β = 1/(g²a²)`: small `a` means large `β`. Other functions of `U_p` with the same expansion differ by `O(a²)` terms and share the continuum limit, the lattice face of universality; "improved" actions exploit this freedom.

**Example 12.5** (Wilson's action for small plaquettes, U(1), SU(2) and SU(3)). With `U_p = e^{iεX}`, `X = 1` for U(1) and a random traceless Hermitian `X` with `Tr X² = ½` (from `qfd.sun_generators`):

```text
--- Example 12.5: Wilson's action for small plaquettes, U(1), SU(2) and SU(3)
  group   eps     1 - Re Tr U_p / N   eps^2 Tr X^2 / (2N)   ratio
  U(1)    0.1     4.9958347220e-03    5.0000000000e-03      0.99916694
  U(1)    0.01    4.9999583335e-05    5.0000000000e-05      0.99999167
  SU(2)   0.1     1.2497396050e-03    1.2500000000e-03      0.99979168
  SU(2)   0.01    1.2499973958e-05    1.2500000000e-05      0.99999792
  SU(3)   0.1     8.3315973669e-04    8.3333333333e-04      0.99979168
  SU(3)   0.01    8.3333159723e-06    8.3333333333e-06      0.99999792
```

The ratio approaches 1 with the `O(ε²)` correction `−ε²Tr X⁴/(12 Tr X²)`, which is `−ε²/12` for U(1) and `−ε²/48` for both SU(2) and SU(3), because traceless Hermitian 2×2 and 3×3 matrices obey `Tr X⁴ = ½(Tr X²)²` (Cayley–Hamilton).

#### Compactness and Topology on the Lattice

The link variable is a group element: `θ` and `θ + 2π` are the same link, and the theory is **compact U(1)**, integrated with the Haar measure `Π dθ/2π`. Compactness allows plaquettes near `θ_p = π`, lattice artefacts that are monopoles in four dimensions, and it allows topology. The charge of [§11.4.3](11-anomalies-instantons.md#1143-topological-charge-on-a-lattice),

    Q = (1/2π) Σ_p arg e^{iθ_p},

with `arg ∈ (−π, π]`, is an integer on a torus for *any* configuration: each link enters two plaquettes with opposite signs, so the unwrapped `θ_p` sum to zero, and taking principal values changes the sum by multiples of `2π`. `qfd.u1_topological_charge` computes `Q`; `qfd.u1_charge_q_field(L, q)` builds a field of uniform flux `2πq/L²`, a two-dimensional "instanton" spread over the torus.

**Example 12.6** (a field of topological charge q). Its action `βV(1 − cos(2πq/V))` approaches `2π²βq²/V`:

```text
--- Example 12.6: a field of topological charge q
  L    q   Q measured   S/beta = V(1 - cos(2 pi q/V))   2 pi^2 q^2/V
   8   1   +1.000000    0.30817749                     0.30842514
   8   2   +2.000000    1.22974205                     1.23370055
  16   1   +1.000000    0.07710241                     0.07710628
  32   1   +1.000000    0.01927651                     0.01927657
200 random fields: Q from -6 to +9, largest distance from an integer 1.8e-15
```

In the continuum, a flux `g∫F₁₂ = −2πq` spread over area `A` gives action `½∫F₁₂² = 2π²q²/(g²A) = 2π²q²β/V`. It falls with the volume: in two dimensions topology is cheap in a large box, like a fixed amount of paint on a larger wall. The random fields show that `Q` is an integer without any smoothness.

#### Exercises

**Exercise 12.3.** For two-dimensional U(1) with `U_μ(x) = e^{−iagA_μ(x)}`, expand `θ_p` to second order in `a` around the centre of the plaquette and show that `1 − cos θ_p = ½a⁴g²F₁₂² + O(a⁶)`.

<details><summary>Answer</summary>

`θ_p = −ag[A₁(x) + A₂(x + a1̂) − A₁(x + a2̂) − A₂(x)]`. Expand each `A_μ` about the centre `c = x + a(1̂ + 2̂)/2` of the plaquette. The values at `c` cancel between opposite sides, the first derivatives give `−a²g(∂₁A₂ − ∂₂A₁)(c) = −a²gF₁₂(c)`, and the second-derivative terms cancel by the symmetry of the square about its centre, so `θ_p = −a²gF₁₂(c) + O(a⁴)`. Then `1 − cos θ_p = θ_p²/2 − θ_p⁴/24 + … = ½a⁴g²F₁₂² + O(a⁶)`.

</details>

**Exercise 12.4.** Compute the action of the charge-1 field on the 8×8 torus at `β = 4` and compare with `2π²β/V`. What is the ratio of the Boltzmann weights `e^{−S}` of the smooth `Q = 1` field and of the empty field?

<details><summary>Answer</summary>

`S = βV(1 − cos(2π/64)) = 256 × 0.0048153 = 1.232710`, against `2π²·4/64 = 1.233701`. The weight ratio is `e^{−1.23} ≈ 0.29`: a smooth unit of topology is cheap on this lattice. The program prints both actions.

</details>

## 12.2 Two-Dimensional Compact U(1): an Exact Solution

Before trusting a Monte Carlo program we want a theory we can solve exactly, as the 4×4 Ising model served the computational-physics book. Two-dimensional compact U(1) is one: its plaquettes are independent random variables, and everything follows from a Bessel-function ratio.

### 12.2.1 Axial Gauge and Independent Plaquettes

Every site carries a gauge transformation that changes links but nothing measurable. In two dimensions removing that redundancy leaves one variable per plaquette.

#### Fixing a Maximal Tree

On the lattice gauge fixing is optional: the group is compact, its normalized Haar measure gives each gauge orbit the volume 1, and gauge-invariant averages are the same with or without fixing, unlike the continuum of [§9.2](09-gauge-theories.md#92-quantizing-gauge-fields-faddeevpopov) where Faddeev and Popov had to divide out an infinite orbit volume. When it helps, it can be done completely, with no Gribov copies ([§9.4.2](09-gauge-theories.md#942-gribov-copies-in-gauge-theories)).

Take a **maximal tree**, a set of links that connects every site and contains no loop. Starting from a root site, choose each site's `Ω` to set the tree link leading to it to 1: a tree on `n` sites has `n − 1` links and uses up the `n − 1` non-trivial gauge transformations. On an open `L×L` block of plaquettes, the comb "all 2-links plus the 1-links of the bottom row" is **axial gauge**; the remaining 1-links are one per plaquette.

Ordered row by row from the bottom, each plaquette contains its top remaining link with coefficient `−1` plus links already accounted for, so the map from links to plaquette angles is triangular with Jacobian ±1. The Haar measure becomes `Π_p dθ_p/2π`, the action is a sum of independent terms, and each plaquette angle is an independent random variable with density

    P(θ_p) = e^{β cos θ_p} / (2π I₀(β)),    I₀(β) = (1/2π) ∫_{−π}^{π} e^{β cos θ} dθ.

**Example 12.7** (counting variables in axial gauge). Counts for open lattices and tori, and the Jacobian on the open 4×4 block from its incidence matrix:

```text
--- Example 12.7: counting variables in axial gauge
  lattice            sites  links  tree links  remaining  plaquettes
  4x4 open             25     40       24          16         16
  8x8 open             81    144       80          64         64
  4x4 torus            16     32       15          17         16  (V - 1 + 2 holonomies)
  8x8 torus            64    128       63          65         64  (V - 1 + 2 holonomies)
open 4x4: Jacobian of (16 remaining x-links) -> (16 plaquette angles) = +1.0
```

On a torus there are two more variables than independent plaquettes: the plaquette angles obey one constraint (their product is 1, each link appearing twice with opposite orientations), and two **holonomies**, the Polyakov loops around the torus, are invisible to the action and integrate to a constant. [§12.2.2](#1222-wilson-loops-and-the-character-expansion) handles the constraint.

#### The Plaquette Expectation Value

With independent plaquettes `Z = I₀(β)^V` up to factors of `2π`, and the average plaquette is the logarithmic derivative

    ⟨cos θ_p⟩ = (1/V) ∂ ln Z/∂β = I₀′(β)/I₀(β) = I₁(β)/I₀(β),

using `I₀′ = I₁` (differentiate `(1/2π)∫e^{β cos θ}dθ` under the integral). The ratio rises from 0 at `β = 0`, uniform angles, to 1 at `β = ∞`; `qfd.u1_plaquette_exact(beta)` computes it with the scaled Bessel functions `scipy.special.ive`. Each plaquette is a pendulum whose average height is `⟨cos θ_p⟩`: at small `β` it spins freely, at large `β` it oscillates near the bottom, and unlike a harmonic oscillator it knows that its angle is periodic.

**Example 12.8** (the plaquette from Bessel functions). The module's ratio against the ratio of the two `θ` integrals by quadrature:

```text
--- Example 12.8: the plaquette from Bessel functions
  beta   I1/I0 (module)   ratio of theta integrals   difference
    1    0.4463899659     0.4463899659               2e-16
    2    0.6977746580     0.6977746580               3e-16
    4    0.8635226110     0.8635226110               1e-16
```

The values 0.446390, 0.697775 and 0.863523 are the targets of the Monte Carlo of [§12.3](#123-monte-carlo-and-honest-error-bars).

#### Strong and Weak Coupling

The exact result interpolates between two expansions. At **strong coupling**, small `β`, `I₀ = 1 + β²/4 + …` and `I₁ = β/2 + β³/16 + …`, so

    ⟨cos θ_p⟩ = β/2 − β³/16 + β⁵/96 − …    (strong coupling).

Each power of `β` is a plaquette "tile"; in four dimensions tiles build the area law of Wilson loops, Wilson's original argument for confinement. At **weak coupling** the asymptotic series `I_ν(β) ≈ e^β/√(2πβ)[1 − (4ν² − 1)/(8β) + …]` gives

    1 − ⟨cos θ_p⟩ = 1/(2β) + 1/(8β²) + 1/(8β³) + …    (weak coupling).

The leading term is the Gaussian value: near `θ = 0` the weight is `e^{−βθ²/2}`, of variance `1/β`, so `1 − ⟨cos θ⟩ ≈ ⟨θ²⟩/2 = 1/(2β)`, the free photon; the corrections come from the compact, non-Gaussian weight.

**Example 12.9** (strong and weak coupling). The truncated series against the exact ratio:

```text
--- Example 12.9: strong and weak coupling
   beta    exact I1/I0    strong b/2 - b^3/16   weak 1 - 1/2b - 1/8b^2
    0.1   0.04993760     +0.04993750           -16.50000000
    0.5   0.24249961     +0.24218750           -0.50000000
    1.0   0.44638997     +0.43750000           +0.37500000
    2.0   0.69777466     +0.50000000           +0.71875000
    4.0   0.86352261     -2.00000000           +0.86718750
    8.0   0.93523549     -28.00000000           +0.93554688
   16.0   0.96822776     -248.00000000           +0.96826172
   32.0   0.98424892     -2032.00000000           +0.98425293
```

The strong series is good to `10⁻⁷` at `β = 0.1`, with remainder `β⁵/96`; the weak one to `4×10⁻⁶` at `β = 32`, with remainder `−1/(8β³)`. Around `β = 2` neither is good to 2%. That crossover is where a non-perturbative method is needed, and in four-dimensional gauge theories it is where the interesting physics lives. Two-dimensional U(1) is smooth throughout; four-dimensional compact U(1) has a phase transition between a confining and a Coulomb phase.

#### Exercises

**Exercise 12.5.** Expand `I₁(β)/I₀(β)` at small `β` to order `β³` and evaluate the result at `β = 0.01`.

<details><summary>Answer</summary>

`I₁/I₀ = (β/2)(1 + β²/8)/(1 + β²/4) + … = (β/2)(1 + β²/8 − β²/4) = β/2 − β³/16`. At `β = 0.01` this is `0.005 − 6.25×10⁻⁸ = 0.0049999375`, and the program finds `I₁/I₀ = 0.0049999375` to ten digits.

</details>

**Exercise 12.6.** Expand `1 − ⟨cos θ_p⟩` at large `β` to order `1/β²`, and relate the leading term to the free-field (Gaussian) value. Show also that `⟨θ_p²⟩ = 1/β + 1/(2β²) + …`, and reconcile the two.

<details><summary>Answer</summary>

With the asymptotic series, `I₀ ∝ 1 + 1/(8β) + 9/(128β²)` and `I₁ ∝ 1 − 3/(8β) − 15/(128β²)`, so `I₁/I₀ = 1 − 1/(2β) − 1/(8β²) + O(β⁻³)`. The leading `1/(2β)` is `⟨θ²⟩/2` for a Gaussian of variance `1/β`, the equipartition value of one plaquette mode. Treating `βθ⁴/24` to first order, `⟨θ²⟩ = 1/β + (β/24)(⟨θ⁶⟩ − ⟨θ²⟩⟨θ⁴⟩)₀ = 1/β + (β/24)(15 − 3)/β³ = 1/β + 1/(2β²)`. Then `1 − ⟨cos θ⟩ = ⟨θ²⟩/2 − ⟨θ⁴⟩/24 = 1/(2β) + 1/(4β²) − 3/(24β²) = 1/(2β) + 1/(8β²)`. At `β = 100` the program finds `1 − ⟨cos θ_p⟩ = 5.01262699×10⁻³` against `5.01250000×10⁻³`.

</details>

**Exercise 12.7.** A Wilson loop of charge `q` carries `U^q` on its links. Show that its string tension is `σ_q a² = −ln(I_q(β)/I₀(β))`, evaluate the ratio `σ₂/σ₁` at `β = 2` and `β = 64`, and explain the large-`β` limit.

<details><summary>Answer</summary>

Each enclosed plaquette contributes `⟨e^{iqθ_p}⟩ = ⟨cos qθ_p⟩ = I_q/I₀`, since `(1/2π)∫cos(qθ)e^{β cos θ}dθ = I_q(β)`. At `β = 2`: `σ₁a² = 0.359859`, `σ₂a² = 1.196582`, ratio 3.3251; at `β = 64` the ratio is 3.9997. In the continuum the energy density between charges `±qg` is `(qg)²/2`, so `σ_q ∝ q²`, and the ratio tends to 4: Casimir scaling in its simplest form. At strong coupling the ratio is not 4, because a lattice string of charge 2 is not twice as "thick" as one of charge 1.

</details>

### 12.2.2 Wilson Loops and the Character Expansion

Confinement is a statement about large loops, finite volume one about the whole torus; both have exact answers here.

#### The Area Law and Confinement

A **Wilson loop** `W(C) = Π_{ℓ∈C}U_ℓ` is the product of links around a closed curve. For an `R×T` rectangle it is the amplitude for a static charge pair at distance `R` held for Euclidean time `T`: `⟨W⟩ ∝ e^{−V(R)T}`, with `V(R)` the **static potential**. On an open two-dimensional lattice the loop is the product of the enclosed plaquettes (interior links cancel, a lattice Stokes theorem), which are independent with `⟨e^{iθ_p}⟩ = ⟨cos θ_p⟩`, so

    ⟨W(R×T)⟩ = (I₁(β)/I₀(β))^{RT},    σa² = −ln(I₁(β)/I₀(β)).

`−ln⟨W⟩` is proportional to the *area*: the **area law**, a linear potential `V(R) = σR`, confinement at every `β`. A theory whose potential saturates gives instead a **perimeter law**, `−ln⟨W⟩ ∝ R + T`. `qfd.u1_string_tension(beta)` returns `σa²`.

In two dimensions confinement is no surprise: field lines on a line cannot spread, so the energy between `±g` grows linearly ([§12.4.1](#1241-approaching-the-continuum)). What carries over to four dimensions is the strong-coupling argument: a large loop's leading contribution tiles the surface it bounds, one factor proportional to `β` per tile, again an area law.

**Example 12.10** (the area law). String tension and loops at three couplings, and the static potential at `β = 2` from loops of time extent 6:

```text
--- Example 12.10: the area law
  beta   sigma a^2 = -ln(I1/I0)   <W(1x1)>    <W(2x2)>    <W(3x3)>    <W(2x4)>
    1    0.806562                 0.446390    0.039706    7.038e-04   1.577e-03
    2    0.359859                 0.697775    0.237061    3.921e-02   5.620e-02
    4    0.146735                 0.863523    0.556026    2.670e-01   3.092e-01
beta = 2, static potential V(R) = -ln<W(R x 6)>/6 for R = 1..4: 0.359859, 0.719718, 1.079577, 1.439436
```

The potential rises by exactly `σa² = 0.359859` per spacing, perfectly linear. At `β = 1` the 3×3 loop is already below `10⁻³`; such exponentially small signals are the main difficulty of string-tension measurements in four dimensions, where no exact answer exists.

#### The Character Expansion on a Torus

On a torus the plaquette angles must add up to a multiple of `2π`. The constraint is handled by the **character expansion**, the Fourier series of one plaquette's weight,

    e^{β cos θ} = Σ_{n=−∞}^{∞} I_n(β) e^{inθ},

the generating function of the Bessel functions. The `e^{inθ}` are the characters of the representations of U(1): the expansion decomposes each plaquette's weight into representations, like a chord into notes. Integrating each link, which appears in two plaquettes with opposite orientations, forces their `n` to be equal, so on a connected lattice all `n_p` share one `n`:

    Z = Σ_n I_n(β)^V,    ⟨cos θ_p⟩ = Σ_n I_n(β)^{V−1} I_n′(β) / Σ_n I_n(β)^V,

with `I_n′ = ½(I_{n−1} + I_{n+1})`. The `n = 0` term is `I₁/I₀`; the `n = ±1` terms are suppressed by `(I₁/I₀)^V = e^{−σa²V}`, the weight of a unit of electric flux wrapped around the torus for its whole time extent. `qfd.u1_plaquette_exact(beta, volume=V)` sums `n` from −40 to 40.

**Example 12.11** (finite volume and the character expansion). The plaquette at `β = 2` on tori of `V` plaquettes. For `V = 2` the constraint forces `θ₂ = −θ₁`, giving `I₁(2β)/I₀(2β)`; for `V = 3` the program integrates numerically with `θ₃ = −θ₁ − θ₂`:

```text
--- Example 12.11: finite volume and the character expansion
  V (plaquettes)   <cos theta_p> at beta = 2   minus the infinite-volume value
    2              0.8635226110               +1.657e-01
    3              0.8102969558               +1.125e-01
    4              0.7795609227               +8.179e-02
   16              0.6992519268               +1.477e-03
   64              0.6977746580               +4.683e-11
  inf              0.6977746580
checks: V = 2 is I1(2 beta)/I0(2 beta) = 0.8635226110; V = 3 by a double integral = 0.8102969558
```

On tiny tori the constraint matters: with `V = 2` the locked plaquettes feel twice the coupling. On the 8×8 torus the correction is `5×10⁻¹¹` at `β = 2` and `7×10⁻⁶` at `β = 4` (0.863530 against 0.863523), far below the statistical errors we will reach.

#### Exercises

**Exercise 12.8.** Compute the 2×2 Wilson loop at `β = 2` and read off `σa²`.

<details><summary>Answer</summary>

`⟨W(2×2)⟩ = (I₁/I₀)⁴ = 0.697775⁴ = 0.237061`, and `σa² = −ln⟨W⟩/4 = 0.359859`. The program checks the loop against the fourth power of the ratio of `θ` integrals.

</details>

**Exercise 12.9.** Show from the character expansion that the `V = 2` torus gives `⟨cos θ_p⟩ = I₁(2β)/I₀(2β)`, and deduce the identity `Σ_n I_n(β)² = I₀(2β)`.

<details><summary>Answer</summary>

Normalize `Z = ∫Π_p (dθ_p/2π) 2π δ_{2π}(Σ_p θ_p) e^{β Σ_p cos θ_p}`, with `2π δ_{2π}(x) = Σ_n e^{inx}` the periodic delta function. Doing the `n` sum last gives `Σ_n Π_p I_n(β) = Σ_n I_n(β)^V`, the character expansion. Doing the delta function first for `V = 2` sets `θ₂ = −θ₁` and leaves `∫dθ/2π e^{2β cos θ} = I₀(2β)`; differentiating, `⟨cos θ_p⟩ = ½ ∂_β ln Z = I₁(2β)/I₀(2β)`. Equating the two gives Neumann's addition formula `Σ_n I_n(β)² = I₀(2β)`.

</details>

## 12.3 Monte Carlo and Honest Error Bars

A `16⁴` lattice of SU(3) links is an integral over more than two million real variables; only importance sampling by a Markov chain reaches it. This sub chapter builds the chain for links, estimates the errors of its averages, and runs it on the solvable theory of [§12.2](#122-two-dimensional-compact-u1-an-exact-solution).

### 12.3.1 Metropolis for Link Variables

The computational-physics book proved (its §10.2.1) that a chain obeying detailed balance with respect to `e^{−S}/Z` samples it, and that the Metropolis rule does. We adapt the rule to angles and make it fast.

#### Importance Sampling of Link Angles

`⟨O⟩ = ∫DU O e^{−S}/Z` is estimated by averaging `O` over the chain's configurations. The **Metropolis update** of a U(1) link proposes `θ′ = θ + d`, `d` uniform in `[−s, s]`, and accepts with probability `min(1, e^{−ΔS})`; a rejected proposal counts the old configuration again. The proposal is symmetric and preserves the Haar measure, so detailed balance holds; for SU(N) one multiplies by a random element near the identity, `X` and `X⁻¹` equally likely.

A link enters only `2(d − 1)` plaquettes, two in two dimensions, so

    ΔS = −β [cos(θ_p + s_μ d) − cos θ_p + cos(θ_{p′} − s_μ d) − cos θ_{p′}],

where `p` is the plaquette at `x`, `p′` the one behind it, and `s_μ = +1` for 1-links, `−1` for 2-links. (The product of the other three links of a plaquette is called a **staple**; a link update needs only its staples.) `qfd.u1_metropolis` computes exactly this:

```python
sign, back_axis = (1.0, -1) if mu == 0 else (-1.0, -2)
for parity in (0, 1):
    sel = (rows == parity)[None, :] if mu == 0 else (rows == parity)[:, None]
    p = u1_plaquette_angles(theta)
    p_back = np.roll(p, 1, axis=back_axis)
    d = rng.uniform(-step, step, (nb, L, L))
    ds = -beta * (np.cos(p + sign * d) - np.cos(p)
                  + np.cos(p_back - sign * d) - np.cos(p_back))
    accept = sel & (rng.random((nb, L, L)) < np.exp(-np.maximum(ds, 0)))
    theta[:, mu] += np.where(accept, d, 0.0)
```

The comparison is the Metropolis rule's biased coin: always downhill, uphill with probability `e^{−ΔS}`.

**Example 12.12** (the action change of one link). Three links of a random 8×8 field at `β = 2`, the two-plaquette formula against the full action difference:

```text
--- Example 12.12: the action change of one link
  link        d        Delta S (two plaquettes)   Delta S (whole lattice)
  mu=0 (3,5)  +0.7     +1.1566083044              +1.1566083044
  mu=1 (6,0)  -1.2     +3.5918866830              +3.5918866830
  mu=0 (0,0)  +1.5     -4.8999689142              -4.8999689142
```

Four cosines replace 128, and a sweep costs time proportional to the number of links.

#### Updating Many Links at Once

A **sweep** gives every link one update; times are counted in sweeps. Links that share no plaquette can be updated simultaneously, since neither enters the other's acceptance. In two dimensions they fall into four **sublattices**: 1-links on even and on odd rows, 2-links on even and on odd columns. The module updates a sublattice at a time with whole-array operations, three chains (one per `β`) side by side. For the Ising model the analogue is the **checkerboard**.

**Example 12.13** (four sublattices that share no plaquette). How often each sublattice touches each plaquette of the 8×8 torus:

```text
--- Example 12.13: four sublattices that share no plaquette
  x-links, y even: 32 links touch 64 plaquettes, each at most 1 time(s)
  x-links, y odd : 32 links touch 64 plaquettes, each at most 1 time(s)
  y-links, x even: 32 links touch 64 plaquettes, each at most 1 time(s)
  y-links, x odd : 32 links touch 64 plaquettes, each at most 1 time(s)
  L = 7, x-links on even y: a plaquette is touched up to 2 times
```

Each sublattice touches every plaquette exactly once. On an odd lattice two links of a class meet in a plaquette, so the module requires `L` even. The sweep, a product of sublattice updates, keeps `e^{−S}` stationary without being reversible, like the sequential sweep of the computational-physics book's §10.2.2.

#### The Proposal Step and the Acceptance Rate

Tiny steps are accepted but move little; large ones are rejected. In two-dimensional U(1) the **acceptance rate** can be predicted: a link's two plaquettes are (up to exponentially small finite-volume effects) independent with density `e^{β cos θ}/(2πI₀)`, so the acceptance is a three-dimensional integral over the two angles and the proposal, which the program evaluates on a grid.

**Example 12.14** (predicting the acceptance rate). Prediction against the seeded 3000-sweep run at the default step `s = 1.5`:

```text
--- Example 12.14: predicting the acceptance rate
  beta   predicted (independent plaquettes)   measured (8x8, step 1.5)
   1     0.7334                               0.7330
   2     0.5577                               0.5577
   4     0.3941                               0.3934
```

They agree to better than `10⁻³`, a sharp test: a sign error in `ΔS` would show at once. Acceptance falls with `β` because plaquettes sit deep in their wells. In production the step is tuned by the autocorrelation time of the next section, which is what costs computer time, not by the acceptance.

#### Exercises

**Exercise 12.10.** Show that the Metropolis update with a uniform proposal `d ∈ [−s, s]` satisfies detailed balance with respect to `e^{−S}dθ` on the circle, even when `s > π` so that `θ + d` wraps around.

<details><summary>Answer</summary>

The proposal density from `θ` to `θ′` is `g(θ′ − θ)`, with `g` the uniform density on `[−s, s]` wrapped onto the circle: `g(x) = Σ_k u(x + 2πk)`. Since `u(x) = u(−x)`, `g(θ′ − θ) = g(θ − θ′)`: the proposal is symmetric, wrapping included. The acceptance ratio `min(1, e^{−ΔS})/min(1, e^{+ΔS}) = e^{−ΔS} = π(θ′)/π(θ)`, so `π(θ)g(θ′ − θ)a(θ → θ′) = π(θ′)g(θ − θ′)a(θ′ → θ)`.

</details>

**Exercise 12.11.** Predict the acceptance at `β = 2` for steps `s = 0.5` and `s = π`. Which would you choose?

<details><summary>Answer</summary>

The program's integral gives 0.8326 for `s = 0.5` and 0.3249 for `s = π`, and a short run at `s = 0.5` confirms the first. Neither number decides the choice: a small step is accepted often but moves little, a large step moves far but rarely. The right criterion is the autocorrelation time per unit of computer time, which is usually smallest at intermediate acceptance; the notebook's "Try this" cell lets you measure it.

</details>

### 12.3.2 Autocorrelation and Binning

Successive configurations are correlated, so `N` sweeps hold fewer than `N` independent measurements. The computational-physics book derived the consequences in its §10.4.1; here we state them as the course's functions use them, and test the functions.

#### The Integrated Autocorrelation Time

For a series with variance `σ²` and autocorrelation `ρ(t)`, the variance of the mean of `N` values is

    Var(Ā) ≈ (σ²/N) · 2τ_int,    τ_int = ½ + Σ_{t≥1} ρ(t),

so the true error is `σ√(2τ_int/N)`, not `σ/√N`: the series is worth `N/(2τ_int)` independent samples, as asking one witness twice does not double the evidence.

The estimated `ρ(t)` has noise `~1/√N` at every `t`, and summing it to the end adds noise and nothing else. One sums up to a **window** `W`, trading a small bias for less noise; Madras and Sokal (1988) take the smallest `W ≥ c·τ_int(W)`, `c ≈ 4`–`10`, and the error of the estimate is about `τ_int√(2(2W + 1)/N)`. `qfd.integrated_autocorrelation_time(series, window=6.0)` does this, averaging `ρ` over chains for `(chains, n)` input:

```python
tau = 0.5
for t in range(1, n):
    tau += rho[t]
    if t >= window * tau:
        break
```

The **AR(1)** process `x_{t+1} = φx_t + ξ_t`, Gaussian `ξ`, has `ρ(t) = φ^t` exactly, so `τ_int = (1 + φ)/(2(1 − φ))`: the standard test.

**Example 12.15** (`τ_int` of an AR(1) series and the window). With `φ = 0.8`, `τ_int = 4.5`; fixed windows against the exactly truncated sum, then the automatic window:

```text
--- Example 12.15: tau_int of an AR(1) series and the window
AR(1), phi = 0.8, 1e5 samples (seed 15): exact tau_int = (1 + phi)/(2(1 - phi)) = 4.5000
   W     tau_int(W) measured   truncated exact 1/2 + sum_{t<=W} phi^t
     2   1.9351                1.9400
     5   3.1632                3.1893
    10   4.0123                4.0705
    27   4.4128                4.4903
   100   4.6466                4.5000
  1000   2.9274                4.5000
automatic window (c = 6): tau_int = 4.4128
```

Small windows are biased low by the tail `φ^{W+1}/(1 − φ)`; at `W = 1000` a thousand noisy terms have dragged the estimate to 2.93. The automatic window stops at `W = 27 ≥ 6 × 4.41`, with bias 0.010 and error `4.5√(110/10⁵) ≈ 0.15`, and 4.41 is within it. Like a camera aperture, opened too far the picture washes out, closed too far it is dark.

#### Binning

**Binning** estimates the true error without `ρ` (Flyvbjerg and Petersen 1989). Average in blocks of `b = 2^k` values and take the naive error of the block means. Once `b ≫ τ_int` the means are independent and the result stops changing; quantitatively

    error_b² = (σ²/N) [1 + 2 Σ_{t=1}^{b−1} (1 − t/b) ρ(t)],

which rises to a **plateau** `(σ²/N)·2τ_int`, `√(2τ_int)` times the naive error, while the estimate grows noisier with fewer blocks. `qfd.binning_errors(series)` stops while at least 64 blocks remain and never lets a block straddle two chains; each pass averages neighbouring pairs:

```python
for _ in range(levels):
    errs.append(np.std(x, ddof=1) / np.sqrt(x.size))
    m = x.shape[1] // 2 * 2
    x = 0.5 * (x[:, :m:2] + x[:, 1:m:2])
```

It is a coarse-graining of time, the one-dimensional cousin of Wilson's blocking in [§6.3](06-renormalization-group.md#63-wilsons-renormalization-group).

**Example 12.16** (binning an AR(1) series). The same series; its exact error is `σ√(2τ_int/N)` with `σ² = 1/(1 − φ²)`:

```text
--- Example 12.16: binning an AR(1) series
  block 2^k:        1        2        4        8       16       32       64      128      256      512     1024
  error:      0.00524  0.00703  0.00920  0.01147  0.01334  0.01447  0.01476  0.01520  0.01510  0.01549  0.01463
naive 0.00524 (sigma/sqrt(N) = 0.00527); exact sigma sqrt(2 tau/N) = 0.01581; plateau/naive = 2.791, sqrt(2 tau) = 3.000
```

The error levels off near the exact 0.0158 once blocks are several `τ_int` long; beyond `b = 64` it scatters between 0.0146 and 0.0155, the noise of fewer blocks (97 at `b = 1024`, 7%). Honest error bars are themselves uncertain at the 10% level.

#### The Ising Model at the Critical Point as a Test Bench

The test bench is the two-dimensional Ising model at `T_c = 2/ln(1 + √2) = 2.269185` on a 4×4 torus, whose 65536 states can be summed, sampled by the checkerboard Metropolis of `qfd.ising_metropolis` with 16 chains side by side.

**Example 12.17** (the 4x4 Ising model at `T_c`, exactly). `qfd.ising_exact_enumeration` against the 16×16 row-to-row transfer matrix, `Z = Tr T⁴` (the construction of [§2.4.1](02-euclidean-lattice.md#241-the-transfer-matrix-of-the-free-field) and of the advanced quantum mechanics book, §8.3.2), differentiated numerically:

```text
--- Example 12.17: the 4x4 Ising model at T_c, exactly
T_c = 2.269185: enumeration of 65536 states: <E>/N = -1.565624, <|M|>/N = 0.843860, C/N = 0.783267
16x16 transfer matrix: <E>/N = -1.565624, C/N = 0.783266
```

They agree to `10⁻⁶`, the accuracy of the numerical second derivative used for `C`.

**Example 12.18** (Metropolis and binning for the 4x4 Ising model). Sixteen chains of 2000 sweeps, seed 3:

```text
--- Example 12.18: Metropolis and binning for the 4x4 Ising model
16 checkerboard chains x 2000 sweeps (seed 3): <E>/N = -1.56546 +- 0.00424
  error vs block length 1, 2, 4, 8, 16: 0.00280, 0.00342, 0.00387, 0.00414, 0.00424
  tau_int = 1.201 sweeps; binned/naive = 1.512, sqrt(2 tau_int) = 1.550; deviation from exact = +0.04 binned errors
```

The energy is 0.04 binned errors from exact, and binned/naive = 1.512 matches `√(2τ_int) = 1.550` within 3%: the two error estimates agree.

#### Exercises

**Exercise 12.12.** Derive `τ_int = (1 + φ)/(2(1 − φ))` for the AR(1) process, and show that the error of the mean is `√(2τ_int)` times the naive one.

<details><summary>Answer</summary>

Multiplying `x_{t+1} = φx_t + ξ_t` by `x_s` (`s ≤ t`) and averaging, `⟨x_{t+1}x_s⟩ = φ⟨x_t x_s⟩`, so `ρ(t) = φ^t`. Then `τ_int = ½ + Σ_{t≥1} φ^t = ½ + φ/(1 − φ) = (1 + φ)/(2(1 − φ))`. For the mean, `Var(x̄) = (σ²/N)[1 + 2Σ_{t=1}^{N−1}(1 − t/N)ρ(t)] → (σ²/N) 2τ_int` for `N ≫ τ_int`, so the error is `σ√(2τ_int/N) = √(2τ_int) × σ/√N`. For `φ = 0.8`, `√(2 × 4.5) = 3`.

</details>

**Exercise 12.13.** How many samples does the 4×4 Ising energy at `T_c` need for an error of `10⁻⁴`?

<details><summary>Answer</summary>

The standard deviation of one sample of `E/N` is `σ = 0.5012` (the naive error times `√32000`). With `τ_int = 1.2`, `N = 2τ_int σ²/ε² = 6.0×10⁷` samples, about `3.8×10⁶` sweeps of the 16 chains. The error falls only like `1/√N`: one more digit costs a hundred times more computer time.

</details>

### 12.3.3 Compact U(1) by Monte Carlo

The run is the course's worked example: 8×8 torus, three couplings side by side, 3000 sweeps after 200 from the cold start `θ = 0`, seed 7.

#### The Simulation against the Exact Plaquette

**Example 12.19** (compact U(1) on an 8x8 torus). The plaquette with its binned error, against the exact torus and infinite-volume values:

```text
--- Example 12.19: compact U(1) on an 8x8 torus
3000 sweeps after 200 of thermalization, seed 7, step 1.5
  beta   <cos theta_p> MC      exact (V = 64)   I1/I0 (V = inf)
   1     0.44615 +- 0.00200   0.446390         0.446390
   2     0.69759 +- 0.00156   0.697775         0.697775
   4     0.86453 +- 0.00079   0.863530         0.863523
```

All three agree: a tenth of an error bar at `β = 1` and 2, 1.3 at `β = 4`, unremarkable for one of three runs. Finite volume, `7×10⁻⁶` at `β = 4`, is invisible.

#### Reading the Error Bars

**Example 12.20** (reading the error bars). Naive and binned errors, `τ_int` of the plaquette, and the deviation in binned errors:

```text
--- Example 12.20: reading the error bars
  beta   naive err   binned err   binned/naive   tau_int   sqrt(2 tau_int)   (MC - exact)/binned err
   1     0.00136     0.00200      1.469          1.14      1.511             -0.12
   2     0.00094     0.00156      1.661          1.66      1.822             -0.12
   4     0.00045     0.00079      1.771          1.66      1.822             +1.27
  blocks of beta = 4: 0.00045, 0.00054, 0.00066, 0.00072, 0.00075, 0.00079
```

The binned errors exceed the naive ones by 1.5 to 1.8, following `√(2τ_int)` within about 10%. At `β = 4` the blocks still creep up at the last level, so the true error is slightly larger. With naive errors the `β = 4` result would sit 2.2 "standard errors" off and invite a hunt for a bug that does not exist: an error bar without its autocorrelation time is not an error bar.

#### The Exact Distribution of the Topological Charge

The plaquette is local and decorrelates fast. The topological charge is global; to test whether it is sampled correctly we need its exact distribution.

The principal-value angles `θ_p ∈ (−π, π]` are independent with density `∝ e^{β cos θ_p}` except that their sum is `2πQ`. So

    P(Q) ∝ ∫ Π_p dθ_p e^{β Σ_p cos θ_p} δ(Σ_p θ_p − 2πQ) ∝ ∫ dk e^{2πikQ} F(k)^V,

with `F(k) = ∫_{−π}^{π}e^{β cos θ − ikθ}dθ`; at integer `k` this is the character expansion again. A second route differentiates `⟨e^{iφQ}⟩ = Σ_n F(n + φ/2π)^V / Σ_n F(n)^V` twice at `φ = 0`. At large `β`, `Q` is a sum of `V` angles of variance `≈ 1/β` divided by `2π`, so `⟨Q²⟩ ≈ V/(4π²β)`, i.e. `P(Q) ∝ e^{−2π²βQ²/V}`, the weight of the smooth field of Example 12.6.

**Example 12.21** (the exact distribution of the topological charge). The 8×8 torus by both methods, with the Gaussian estimate:

```text
--- Example 12.21: the exact distribution of the topological charge
  beta   P(0)      P(+-1)    P(+-2)    P(+-3)     <Q^2> (k integral)  <Q^2> (series)  V/(4 pi^2 beta)
   1     0.24731   0.20409   0.11470   4.39e-02   2.600719            2.600719        1.621139
   2     0.35899   0.23922   0.07112   9.56e-03   1.239299            1.239299        0.810569
   4     0.57442   0.20348   0.00925   5.78e-05   0.482016            0.482016        0.405285
```

The two methods agree. At `β = 4`, `Q = 0` more than half the time and `|Q| ≥ 2` 2% of the time; `⟨Q²⟩ = 0.482`, a **topological susceptibility** `χ_t = ⟨Q²⟩/V = 0.0075` per plaquette. The Gaussian estimate is 16% low there, worse at `β = 1`.

#### Topological Freezing

**Example 12.22** (topology in the short and the long run). The charge in the 3000-sweep run, then a 15000-sweep run at `β = 4`:

```text
--- Example 12.22: topology in the short and the long run
3000-sweep run (seed 7):
  beta   changes of Q   tau_int(Q^2)   tau_int(plaquette)   <Q^2> MC   <Q^2> exact
   1      2340            0.8          1.14                2.648      2.601
   2      1416            2.6          1.66                1.256      1.239
   4        53           33.3          1.66                0.221      0.482
  Q visited at beta = 4: -2..1
15000-sweep run at beta = 4 (seed 7): 286 changes of Q, tau_int(Q^2) = 34.9, <Q^2> = 0.476 +- 0.042 (exact 0.482)
```

At `β = 4` the charge changed 53 times, its autocorrelation time is twenty times the plaquette's, and `⟨Q²⟩ = 0.221` is less than half the exact 0.482: the run spent too long at `Q = 0`. The plaquette of the same run passed its test. A simulation can be right about one observable and badly wrong about another, with no warning. The long run, with 286 changes, gives `0.476 ± 0.042`, within 0.2 errors; its `τ_int` of 35 is close to the short run's 33, but the short run, with only 53 changes of `Q`, could not have established that value: its own statistical error is about half its size.

`Q` changes only when a plaquette angle passes through `±π`, whose weight is `e^{−2β}` relative to `θ = 0`. From `β = 2` to 4 that falls by `e^{−4} ≈ 1/55`, and the changes fall from 1416 to 53: a ball shaken over a ridge that rises with `β`. In four-dimensional QCD an instanton must shrink through the lattice spacing, at a cost of about `8π²/g²`, which grows without bound as `g → 0`. Near the continuum, simulations can stay in one sector for their whole length: **topological freezing**. The first defence is the one used here: measure the autocorrelation of the slowest observable, not the most convenient.

#### Exercises

**Exercise 12.14.** The Gaussian estimate `⟨Q²⟩ ≈ V/(4π²β)` gives 0.4053 at `β = 4`. Replace `1/β` by the exact `⟨θ_p²⟩` of the weight `e^{β cos θ}` and compare with the exact 0.4820.

<details><summary>Answer</summary>

The exact `⟨θ²⟩ = ∫θ²e^{4cos θ}dθ/∫e^{4cos θ}dθ = 0.2982`, larger than `1/β = 0.25` by the `1/(2β²)` of Exercise 12.6 and higher terms. Then `V⟨θ²⟩/(4π²) = 0.4835`, within 0.3% of the exact 0.4820. The small remaining difference is the non-Gaussian shape of `P(Q)` at integer `Q`: the sum of 64 angles is nearly Gaussian, but it is sampled only at multiples of `2π`.

</details>

**Exercise 12.15.** How many sweeps does a 5% measurement of `⟨Q²⟩` at `β = 4` need on the 8×8 torus?

<details><summary>Answer</summary>

From the long run, `Var(Q²) = 0.381` and `τ_int(Q²) = 34.9`, so `N = 2τ Var(Q²)/(0.05 × 0.482)² ≈ 4.6×10⁴` sweeps, fifteen times the course's run. The plaquette reaches 0.1% in 3000 sweeps; the topology needs fifteen times more for 5%.

</details>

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

```text
--- Example 12.23: the string tension towards the continuum
   beta   sigma a^2        sigma/g^2 = beta sigma a^2   beta (sigma/g^2 - 1/2)
      1   8.065623e-01     0.806562                     0.30656
      4   1.467352e-01     0.586941                     0.34776
     16   3.228793e-02     0.516607                     0.26571
     64   7.874429e-03     0.503963                     0.25366
    256   1.956953e-03     0.500980                     0.25090
```

`σ/g²` approaches ½: 61% off at `β = 1`, 3% at `β = 16`, 0.2% at `β = 256`. The last column tends to ¼, so the deviation is `g²a²/4`, an `O(a²)` correction. Every lattice computation follows this pattern: a dimensionless ratio approaching its continuum value along a power series in `a²` whose coefficients can be measured.

#### The O(a²) Correction and Extrapolation

One more order of the Bessel asymptotics, `I₁/I₀ = 1 − x/2 − x²/8 − x³/8 + …` with `x = 1/β`, gives

    σa² = −ln(1 − u),  u = x/2 + x²/8 + x³/8,
    σa² = u + u²/2 + u³/3 + … = x/2 + x²/4 + 11x³/48 + …,

so

    σ/g² = ½ + g²a²/4 + 11 g⁴a⁴/48 + O(a⁶).

Only even powers of `a` appear, as Symanzik's analysis predicts for an action whose leading irrelevant operators have dimension six. Knowing the form removes the leading term: with `a²` in the ratio 4 : 1 (`β = 64`, 256), `f₀ ≈ (4f(256) − f(64))/3`, the Richardson extrapolation the computational-physics book applied to finite differences.

**Example 12.24** (the `O(a²)` correction and extrapolation). The series against the exact ratio, and the extrapolation:

```text
--- Example 12.24: the O(a^2) correction and extrapolation
   beta   sigma/g^2 exact   1/2 + 1/(4 beta) + 11/(48 beta^2)   difference
     16   0.516606958       0.516520182                       +8.68e-05
     64   0.503963427       0.503962199                       +1.23e-06
    256   0.500980078       0.500980059                       +1.88e-08
Richardson from beta = 64 and 256 (error ~ 1/beta): 0.499986; from beta = 256 alone: 0.500980
```

The remainder falls by 65 when `β` grows by 4, the next term's `1/β³`. The extrapolation, 0.499986, is about seventy times closer to ½ than the finer lattice; what remains, `−(11/48)/16384 = −1.4×10⁻⁵`, is the `1/β²` term. With statistical errors the gain is smaller, since extrapolation amplifies errors (by `√17/3 ≈ 1.4` here), but a continuum result is always a fit whose form comes from theory.

#### Asymptotic Freedom Sets the Lattice Spacing

In four-dimensional SU(N) the scale comes from dimensional transmutation ([§10.4](10-asymptotic-freedom.md#104-dimensional-transmutation-and-the-limits-of-perturbation-theory)): `Λ = μ exp(−8π²/(β₀g²(μ)))`, `β₀ = 11N/3 − 2n_f/3` (`qfd.qcd_beta0`). With `μ = 1/a` and `g² = 2N/β`,

    aΛ = exp(−8π²/(β₀ g²)) = exp(−4π²β/(Nβ₀)).

The continuum limit sits at `β = ∞`, zero bare coupling. This is the zoom lens of the renormalization group read backwards: turning up `β` magnifies the picture, so a proton of size `~1/Λ` covers ever more sites. `φ⁴` theory in four dimensions has no such fixed point at weak coupling, and its continuum limit is free, the triviality met in Chapters [5](05-phi4-renormalization.md) and [6](06-renormalization-group.md).

**Example 12.25** (the lattice spacing of SU(3) from asymptotic freedom). Pure SU(3), `β₀ = 11`, in the range of quenched simulations:

```text
--- Example 12.25: the lattice spacing of SU(3) from asymptotic freedom
pure SU(3): beta_0 = 11, beta = 6/g^2, a Lambda = exp(-4 pi^2 beta/(3 beta_0)) (one loop)
   beta   g^2      a Lambda
   5.7   1.0526   1.0928e-03
   6.0   1.0000   7.6327e-04
   6.3   0.9524   5.3311e-04
halving a needs Delta beta = 3 beta_0 ln 2/(4 pi^2) = 0.5794
cost of halving a at fixed physical volume in d = 4 with z = 2: 2^4 x 2^2 = 64
```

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

```text
--- Example 12.26: counting naive fermion doublers
zeros of sum_mu sin^2 p_mu in the Brillouin zone, d = 1..4: [2, 4, 8, 16]
   p/pi    sin p      p        (1D naive dispersion against the continuum)
   0.00   +0.00000   0.00000
   0.25   +0.70711   0.78540
   0.50   +1.00000   1.57080
   0.75   +0.70711   2.35619
   1.00   +0.00000   3.14159
```

`sin p` follows `p` near 0 and returns to zero at the edge, where a second particle lives. With 16 points per axis the count is the same: the doublers belong to the operator, not the grid.

#### Wilson Fermions

Wilson's (1974) remedy adds a second-derivative term that vanishes in the continuum but gives doublers a mass at the cutoff,

    S_W = S_naive − (r/2) a^{d+1} Σ_x ψ̄(x) Σ_μ (ψ(x + μ̂) + ψ(x − μ̂) − 2ψ(x))/a²,

the **Wilson term** `(r/2)aψ̄(−□)ψ`. In momentum space it adds `(r/a)Σ_μ(1 − cos p_μa)`: `(r/2)ap² → 0` near `p = 0`, and `2rn_π/a` at a corner with `n_π` components at `π/a`. The species masses are

    m + 2r n_π/a,    with multiplicity C(d, n_π),

and all but one decouple as `a → 0`. `qfd.wilson_doubler_masses(d, r, m)` enumerates them.

**Example 12.27** (Wilson fermion masses). Four dimensions for `r = 1` and `½`, and the one-dimensional operator at the zone edge:

```text
--- Example 12.27: Wilson fermion masses
d = 4, r = 1: mass (1/a) -> multiplicity: 0: 1, 2: 4, 4: 6, 6: 4, 8: 1
d = 4, r = 0.5: mass (1/a) -> multiplicity: 0: 1, 1: 4, 2: 6, 3: 4, 4: 1
1D, r = 1: |D(p)| at p = pi: naive 1.2e-16, Wilson 2.000000; zeros of the Wilson |D| on the grid: 1
```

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

```text
--- Example 12.28: chiralities of the doublers and the overlap operator
d = 1: chiralities (-1)^n_pi summed over the 2 corners = 0
d = 2: chiralities (-1)^n_pi summed over the 4 corners = 0
d = 3: chiralities (-1)^n_pi summed over the 8 corners = 0
d = 4: chiralities (-1)^n_pi summed over the 16 corners = 0
2D free overlap operator D = 1 + X (X^+ X)^(-1/2), X = D_Wilson - 1, at 500 random momenta (seed 28):
  max |g5 D + D g5 - D g5 D| = 4.5e-16;  eigenvalues on the circle |lambda - 1| = 1 to 1.4e-15
  Wilson operator: max |g5 D_W + D_W g5| = 7.979 (chiral symmetry broken)
  p = (0, 0) pi: overlap eigenvalues 0.000000, 0.000000
  p = (1, 0) pi: overlap eigenvalues 2.000000, 2.000000
  p = (0, 1) pi: overlap eigenvalues 2.000000, 2.000000
  p = (1, 1) pi: overlap eigenvalues 2.000000, 2.000000
  p = (0.01, 0): eigenvalues 0.000050+0.010000j, 0.000050-0.010000j  (continuum +-i p)
```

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
- M. Lüscher, *Exact chiral symmetry on the lattice and the Ginsparg–Wilson relation*, Physics Letters B, 1998.
- N. Madras and A. D. Sokal, *The pivot algorithm: a highly efficient Monte Carlo method for the self-avoiding walk*, Journal of Statistical Physics, 1988.
- H. Flyvbjerg and H. G. Petersen, *Error estimates on averages of correlated data*, Journal of Chemical Physics, 1989.
- U. Wolff, *Monte Carlo errors with less errors*, Computer Physics Communications, 2004.
