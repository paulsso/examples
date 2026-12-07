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

```text
--- Example 12.1: the phi^4 action of a constant field
4^4 lattice, m^2 = 0.3, lambda = 2, phi = 0.7 everywhere:
  S = 23.938133;  V (m^2 phi^2/2 + lambda phi^4/24) = 256 x 0.09350833 = 23.938133
  random field (seed 12): S = 1032.128031, by an explicit neighbour loop 1032.128031
```

The constant field tests the potential; the random field tests the difference operator in all four directions, including the wrap-around.

#### Lattice Momentum and the Free Propagator

Fourier analysis on a periodic lattice uses the plane waves `e^{ip·x}` with `p_μ = 2πk_μ/L`, `k_μ = 0, …, L − 1`. Momenta that differ by `2π` give the same wave on the sites, so the distinct momenta fill the **Brillouin zone** `−π < p_μ ≤ π` (in physical units, `|p_μ| ≤ π/a`), a name borrowed from the electrons of a crystal. A wave shorter than two lattice spacings cannot be represented: it is indistinguishable from a longer one, the aliasing of a sampled signal.

On a plane wave the forward difference acts as multiplication: `φ(x + μ̂) − φ(x) = (e^{ip_μ} − 1) φ(x)`. Its squared modulus is

    |e^{ip_μ} − 1|² = 2 − 2 cos p_μ = 4 sin²(p_μ/2) ≡ p̂_μ²,

which defines the **lattice momentum** `p̂_μ = 2 sin(p_μ/2)` (`(2/a) sin(ap_μ/2)` in physical units). The quadratic part of the action is diagonal in momentum space, `S₀ = (1/2V) Σ_p |φ̃(p)|² (p̂² + m²)`, and inverting it gives the free propagator

    G(p) = 1/(p̂² + m²),    p̂² = Σ_μ 4 sin²(p_μ/2).

For small `p`, `p̂ = p − p³/24 + …`, so the continuum `1/(p² + m²)` is recovered with corrections of relative order `p²a²`. At the edge of the zone the lattice momentum saturates at `p̂ = 2` instead of growing to `π`: the lattice is "softer" than the continuum at short wavelengths, the way a chain of masses and springs has a maximum frequency where a string has none. The function `qfd.lattice_propagator_fourier(shape, mass)` evaluates `G(x) = (1/V)Σ_p e^{ip·x}/(p̂² + m²)` with a fast Fourier transform.

**Example 12.2** (lattice momentum of a plane wave). The wave `cos(kn)` on a ring of `L = 16` sites with `k = 2π·3/16` has kinetic action `½ Σ_n (cos(k(n+1)) − cos(kn))²`. Since the average of `sin²` over a full number of periods is ½, this is `(L/4) p̂²`; the continuum would give `(L/4) k²`. The program checks this, tabulates `p̂/p` across the zone, and confirms on an 8×8 lattice that the momentum-space propagator is the inverse of the action's matrix `qfd.free_field_kernel`:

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

At a fifth of the zone, `p̂` is within 3% of `p`; at the zone edge it is 36% short, `p̂/p = 2/π`. Any lattice quantity dominated by momenta near `π/a` is therefore not a good approximation to its continuum counterpart, and quantities that are dominated by small momenta are. That is the whole art of the continuum limit, in one table.

#### The Lattice Cutoff Compared with Chapter 4

In Chapter 4 the ultraviolet divergences of loop integrals were tamed by a regulator: a hard momentum cutoff `|k| < Λ`, Pauli–Villars subtractions, or dimensional regularization. The lattice is one more regulator, and the simplest divergent integral shows how it compares. The **tadpole**, the one-loop mass correction of `φ⁴` theory, is proportional to `G(x = 0) = ∫ d⁴p/(2π)⁴ 1/(p² + m²)`, quadratically divergent in the continuum. On the lattice the integral runs over the Brillouin zone, and it is finite:

    G(0) = ∫_{−π}^{π} d⁴p/(2π)⁴ 1/(p̂² + m²)    (in units of 1/a²).

A neat trick evaluates it. Write `1/A = ∫_0^∞ e^{−tA} dt` with `A = p̂² + m² = m² + 8 − 2Σ_μ cos p_μ`; each momentum integral then factorizes, and `(1/2π)∫ e^{2t cos p} dp = I₀(2t)`, the modified Bessel function. So

    G(0) = ∫_0^∞ dt e^{−m²t} [e^{−2t} I₀(2t)]⁴,

a single integral. At large `t`, `e^{−2t}I₀(2t) → 1/√(4πt)`, the integrand falls like `1/(16π²t²)`, and the integral converges even at `m = 0`.

**Example 12.3** (the lattice tadpole: a cutoff without perturbation theory). The program evaluates the Bessel integral, compares it at `m = 0.5` with the direct momentum sum on a `32⁴` lattice, and then examines how `G(0)` depends on a small mass:

```text
--- Example 12.3: the lattice tadpole: a cutoff without perturbation theory
G(0) = int_BZ d^4p/(2pi)^4 1/phat^2 = 0.15493339 / a^2   (sphere |p| < pi/a: 1/16 = 0.0625)
m = 0.5: Bessel integral 0.1453879986, momentum sum on 32^4 0.1453879987
[G(m) - G(0)]/m^2: m = 1e-3: -0.117833, m = 1e-4: -0.146996
  slope in ln m^2 = 0.0063326;  continuum 1/(16 pi^2) = 0.0063326
```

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

```text
--- Example 12.4: gauge invariance of the plaquette
random 8x8 field and random gauge transformation (seed 4):
  largest change of a link angle  3.1186
  largest change of a plaquette   1.8e-15
  Wilson action at beta = 2: 118.31470981 -> 118.31470981
  sum of cos(link angle): 13.4036 -> 6.4248  (not invariant)
```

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

The ratio approaches 1 with a correction of relative order `ε²`, which is the `O(a²)` lattice artefact. The next term of the series is `1 − ε² Tr X⁴/(12 Tr X²)`; for U(1) it is `1 − ε²/12`, and for SU(2) and SU(3) it is `1 − ε²/48`, the same for both, because every traceless Hermitian 2×2 or 3×3 matrix obeys `Tr X⁴ = ½(Tr X²)²` (a consequence of the Cayley–Hamilton theorem). The program also checks each number against the Taylor series of `Re Tr e^{iεX}`.

#### Compactness and Topology on the Lattice

The link variable is a group element, not the potential `A_μ` itself. For U(1) this means the angle `θ` and `θ + 2π` are the same link: the theory is **compact U(1)**. The Wilson action `β(1 − cos θ_p)` is periodic in each plaquette angle, and the path integral is over the compact group with its Haar measure, `∫Π_links dθ/(2π)`, a finite integral even before gauge fixing. Compactness has two consequences that no continuum perturbation theory sees. One is the existence of configurations with large plaquette angles, `θ_p ≈ π`, that are lattice artefacts with action `2β`; in four-dimensional compact U(1) they are magnetic monopoles, which confine at strong coupling. The other is topology.

In Chapter 11 the topological charge `Q` of a two-dimensional U(1) field was defined on a lattice as

    Q = (1/2π) Σ_p arg e^{iθ_p},

with `arg` taking values in `(−π, π]`. On a torus `Q` is exactly an integer for *any* configuration, smooth or random, as Lüscher (1982) showed in general: every link appears in two plaquettes with opposite signs, so the unwrapped angles `θ_p` sum to zero, and replacing each by its principal value changes it by a multiple of `2π`. `qfd.u1_topological_charge(theta)` computes `Q`, and `qfd.u1_charge_q_field(L, q)` builds the smoothest field of charge `q`, with the same flux `2πq/L²` through every plaquette: a two-dimensional "instanton" spread evenly over the torus.

**Example 12.6** (a field of topological charge q). The Wilson action of the uniform-flux field is `βV(1 − cos(2πq/V))`, `V = L²`; for large `V` it approaches `2π²βq²/V`:

```text
--- Example 12.6: a field of topological charge q
  L    q   Q measured   S/beta = V(1 - cos(2 pi q/V))   2 pi^2 q^2/V
   8   1   +1.000000    0.30817749                     0.30842514
   8   2   +2.000000    1.22974205                     1.23370055
  16   1   +1.000000    0.07710241                     0.07710628
  32   1   +1.000000    0.01927651                     0.01927657
200 random fields: Q from -6 to +9, largest distance from an integer 1.8e-15
```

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

## 12.2 Two-Dimensional Compact U(1): an Exact Solution

Before trusting a Monte Carlo program we want a theory we can solve exactly, as the 4×4 Ising model served the computational-physics book. Two-dimensional compact U(1) with the Wilson action is such a theory: its plaquettes turn out to be independent random variables, and everything follows from one Bessel-function ratio.

### 12.2.1 Axial Gauge and Independent Plaquettes

A lattice gauge theory has more variables than physical degrees of freedom: every site carries a gauge transformation that changes the links but nothing measurable. In two dimensions removing that redundancy leaves exactly one variable per plaquette.

#### Fixing a Maximal Tree

On the lattice, gauge fixing is optional. The group is compact and its Haar measure is normalized, so integrating over a gauge orbit gives a factor 1, and the expectation value of a gauge-invariant observable is the same with or without fixing. This is unlike the continuum path integral of Chapter 9, where the orbit volume is infinite and Faddeev and Popov had to divide it out. But fixing a gauge can make a calculation easier, and on a lattice it can be done completely, with no Gribov copies.

The construction uses a **maximal tree**, a set of links that connects every site and contains no closed loop. Pick a root site and set its `Ω` to 1. Every other site is reached from the root along a unique path in the tree, and choosing the `Ω` at each new site to cancel the link that leads to it sets every tree link to the identity, one site at a time. A tree on `n` sites has `n − 1` links, and it uses up exactly the `n − 1` non-trivial gauge transformations (a global `Ω` leaves every link alone). On an open `L×L` block of plaquettes the comb-shaped tree "all links in the 2-direction, plus the 1-links of the bottom row" is **axial gauge**. The remaining links are the 1-links above the bottom row, one for every plaquette.

The change of variables from the remaining links to the plaquette angles is triangular. Order the plaquettes row by row from the bottom: the plaquette in row `y` contains the remaining link on its top edge with coefficient `−1`, plus links already fixed or already expressed by lower rows. So the Jacobian is ±1, the Haar measure of the links becomes the flat measure `Π_p dθ_p/2π`, and the action `β Σ_p (1 − cos θ_p)` is a sum of independent terms. The plaquettes of two-dimensional U(1) on an open lattice are **independent random variables**, each with the density

    P(θ_p) = e^{β cos θ_p} / (2π I₀(β)),    I₀(β) = (1/2π) ∫_{−π}^{π} e^{β cos θ} dθ.

A dictionary helps here. Translating a sentence word by word changes nothing about what it says, but choosing a good dictionary can turn a tangled sentence into a list of independent statements. The gauge-fixed plaquette angles are such a list.

**Example 12.7** (counting variables in axial gauge). The program counts sites, links, tree links and plaquettes for open lattices and tori, and computes the Jacobian of the map from the remaining links to the plaquette angles on the open 4×4 block by building its 16×16 incidence matrix:

```text
--- Example 12.7: counting variables in axial gauge
  lattice            sites  links  tree links  remaining  plaquettes
  4x4 open             25     40       24          16         16
  8x8 open             81    144       80          64         64
  4x4 torus            16     32       15          17         16  (V - 1 + 2 holonomies)
  8x8 torus            64    128       63          65         64  (V - 1 + 2 holonomies)
open 4x4: Jacobian of (16 remaining x-links) -> (16 plaquette angles) = +1.0
```

On an open lattice the remaining links match the plaquettes one for one, with unit Jacobian. On a torus there are two more variables than independent plaquettes: the plaquette angles obey one constraint (the product of all plaquettes is 1, since every link appears twice with opposite orientations), and two **holonomies**, the Polyakov loops around the two cycles of the torus, are gauge invariant but invisible to any plaquette. They do not enter the Wilson action, so they integrate out to a constant factor, and the constraint is what makes the torus differ from the open lattice. Section 12.2.2 deals with it.

#### The Plaquette Expectation Value

With independent plaquettes the partition function is a product, `Z = I₀(β)^V` (up to factors of `2π`), and every plaquette average is a one-dimensional integral. The average plaquette is the logarithmic derivative,

    ⟨cos θ_p⟩ = (1/V) ∂ ln Z/∂β = I₀′(β)/I₀(β) = I₁(β)/I₀(β),

using `I₀′ = I₁`, which follows from differentiating `(1/2π)∫e^{β cos θ}dθ` under the integral sign: `I₁(β) = (1/2π)∫cos θ e^{β cos θ}dθ`. The ratio `I₁/I₀` rises from 0 at `β = 0`, where the plaquette angle is uniformly distributed, to 1 at `β = ∞`, where every plaquette is the identity. This is `qfd.u1_plaquette_exact(beta)`, computed with the exponentially scaled Bessel functions `scipy.special.ive` so that large `β` does not overflow.

The result is the lattice version of the equipartition theorem with a twist. Each plaquette is a pendulum: `θ_p` is its angle, `−β cos θ_p` its potential energy in units of the temperature, and `⟨cos θ_p⟩` its average height. At high temperature (small `β`) the pendulum spins freely around the circle; at low temperature it oscillates near the bottom. Unlike a harmonic oscillator, the pendulum knows that `θ_p` is an angle, which is compactness again.

**Example 12.8** (the plaquette from Bessel functions). The program compares the module's Bessel ratio with the ratio of the two `θ` integrals done by adaptive quadrature:

```text
--- Example 12.8: the plaquette from Bessel functions
  beta   I1/I0 (module)   ratio of theta integrals   difference
    1    0.4463899659     0.4463899659               2e-16
    2    0.6977746580     0.6977746580               3e-16
    4    0.8635226110     0.8635226110               1e-16
```

The two agree to rounding. These three values, 0.446390, 0.697775 and 0.863523, are the targets of the Monte Carlo of Section 12.3.

#### Strong and Weak Coupling

The exact result interpolates between two expansions that a lattice theorist uses constantly. At **strong coupling**, small `β`, expand the exponential: `I₀(β) = 1 + β²/4 + …` and `I₁(β) = β/2 + β³/16 + …`, so

    ⟨cos θ_p⟩ = β/2 − β³/16 + β⁵/96 − …    (strong coupling).

Each power of `β` is a plaquette "tile" in the expansion of `e^{β cos θ_p}`; in four dimensions the same expansion in tiles builds the area law of Wilson loops, Wilson's original argument for confinement. At **weak coupling**, large `β`, the weight `e^{β cos θ}` is sharply peaked at `θ = 0`, and the asymptotic series of the Bessel functions, `I_ν(β) ≈ e^β/√(2πβ) [1 − (4ν² − 1)/(8β) + …]`, gives

    1 − ⟨cos θ_p⟩ = 1/(2β) + 1/(8β²) + 1/(8β³) + …    (weak coupling).

The leading term is the Gaussian value: near `θ = 0`, `e^{β cos θ} ≈ e^{β} e^{−βθ²/2}`, a Gaussian of variance `1/β`, so `1 − ⟨cos θ⟩ ≈ ⟨θ²⟩/2 = 1/(2β)`. This is the perturbative regime, the lattice version of the free photon, and the corrections are the effects of the compact, non-Gaussian weight: the first is the interaction `βθ⁴/24` of the expansion of `cos θ`, treated to first order.

**Example 12.9** (strong and weak coupling). The two truncated series against the exact ratio:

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

At `β = 0.1` the strong-coupling series is good to `10⁻⁷`, and the remainder is the next term `β⁵/96`; at `β = 32` the weak-coupling series is good to `4×10⁻⁶`, and the remainder is `−1/(8β³)`. In between, around `β = 2`, neither series is good to 2%: the strong-coupling one is off by 0.2, the weak-coupling one by 0.02. A non-perturbative method is needed exactly there, and in four-dimensional gauge theories this crossover region is where the interesting physics lives. In two-dimensional U(1) the function is smooth all the way, with no phase transition between the regimes; in four-dimensional compact U(1) there is one, a transition between a confining and a Coulomb phase.

#### Exercises

**Exercise 12.7.** Expand `I₁(β)/I₀(β)` at small `β` to order `β³` and evaluate the result at `β = 0.01`.

<details><summary>Answer</summary>

`I₁/I₀ = (β/2)(1 + β²/8)/(1 + β²/4) + … = (β/2)(1 + β²/8 − β²/4) = β/2 − β³/16`. At `β = 0.01` this is `0.005 − 6.25×10⁻⁸ = 0.0049999375`, and the program finds `I₁/I₀ = 0.0049999375` to ten digits.

</details>

**Exercise 12.8.** Expand `1 − ⟨cos θ_p⟩` at large `β` to order `1/β²`, and relate the leading term to the free-field (Gaussian) value. Show also that `⟨θ_p²⟩ = 1/β + 1/(2β²) + …`, and reconcile the two.

<details><summary>Answer</summary>

With the asymptotic series, `I₀ ∝ 1 + 1/(8β) + 9/(128β²)` and `I₁ ∝ 1 − 3/(8β) − 15/(128β²)`, so `I₁/I₀ = 1 − 1/(2β) − 1/(8β²) + O(β⁻³)`. The leading `1/(2β)` is `⟨θ²⟩/2` for a Gaussian of variance `1/β`, the equipartition value of one plaquette mode. Treating `βθ⁴/24` to first order, `⟨θ²⟩ = 1/β + (β/24)(⟨θ⁶⟩ − ⟨θ²⟩⟨θ⁴⟩)₀ = 1/β + (β/24)(15 − 3)/β³ = 1/β + 1/(2β²)`. Then `1 − ⟨cos θ⟩ = ⟨θ²⟩/2 − ⟨θ⁴⟩/24 = 1/(2β) + 1/(4β²) − 3/(24β²) = 1/(2β) + 1/(8β²)`. At `β = 100` the program finds `1 − ⟨cos θ_p⟩ = 5.01262699×10⁻³` against `5.01250000×10⁻³`.

</details>

**Exercise 12.9.** A Wilson loop of charge `q` carries `U^q` on its links. Show that its string tension is `σ_q a² = −ln(I_q(β)/I₀(β))`, evaluate the ratio `σ₂/σ₁` at `β = 2` and `β = 64`, and explain the large-`β` limit.

<details><summary>Answer</summary>

Each enclosed plaquette contributes `⟨e^{iqθ_p}⟩ = ⟨cos qθ_p⟩ = I_q/I₀`, since `(1/2π)∫cos(qθ)e^{β cos θ}dθ = I_q(β)`. At `β = 2`: `σ₁a² = 0.359859`, `σ₂a² = 1.196582`, ratio 3.3251; at `β = 64` the ratio is 3.9997. In the continuum the energy density between charges `±qg` is `(qg)²/2`, so `σ_q ∝ q²`, and the ratio tends to 4: Casimir scaling in its simplest form. At strong coupling the ratio is not 4, because a lattice string of charge 2 is not twice as "thick" as one of charge 1.

</details>

### 12.2.2 Wilson Loops and the Character Expansion

The plaquette is a local observable. Confinement is a statement about large loops, and finite volume is a statement about the whole torus; both have exact answers here.

#### The Area Law and Confinement

A **Wilson loop** `W(C) = Π_{ℓ∈C} U_ℓ` is the product of the links around a closed lattice curve `C`, a gauge-invariant phase. Physically, `⟨W⟩` for an `R×T` rectangle is the amplitude for a static charge and anticharge created at distance `R`, held for Euclidean time `T`, and annihilated: for large `T`, `⟨W(R×T)⟩ ∝ e^{−V(R)T}`, where `V(R)` is the energy of the pair, the **static potential**. It is the lattice's way of asking how hard it is to pull two charges apart.

In two dimensions, on an open lattice, the loop is the product of the plaquettes it encloses (a lattice Stokes theorem: the interior links appear twice, with opposite orientations, and cancel). In axial gauge those plaquettes are independent, and `⟨e^{iθ_p}⟩ = ⟨cos θ_p⟩` because `⟨sin θ_p⟩ = 0` by symmetry. So

    ⟨W(R×T)⟩ = (I₁(β)/I₀(β))^{RT},    σa² = −ln(I₁(β)/I₀(β)).

The logarithm of the loop is proportional to its *area*, `−ln⟨W⟩ = σ A`: the **area law**. The potential is linear, `V(R) = σR`, and the charges are confined at every `β`, with string tension `σ`. The contrast is a **perimeter law**, `−ln⟨W⟩ ∝ 2(R + T)`, which is what a theory with a potential that saturates at large distance gives. `qfd.u1_string_tension(beta)` returns `σa²`.

In two dimensions confinement is no surprise: the electric field of a point charge on a line does not spread out, so the field between `+g` and `−g` is constant, and the energy grows linearly with separation (Section 12.4.1 makes this precise). What carries over to four dimensions is the strong-coupling argument: there, the leading strong-coupling contribution to a large loop comes from tiling the flat surface it bounds with plaquettes, one factor proportional to `β` per tile, which is again an area law. Wilson's 1974 paper was built on that observation.

**Example 12.10** (the area law). The string tension and a few Wilson loops at three couplings, and the static potential at `β = 2` from loops of time extent 6:

```text
--- Example 12.10: the area law
  beta   sigma a^2 = -ln(I1/I0)   <W(1x1)>    <W(2x2)>    <W(3x3)>    <W(2x4)>
    1    0.806562                 0.446390    0.039706    7.038e-04   1.577e-03
    2    0.359859                 0.697775    0.237061    3.921e-02   5.620e-02
    4    0.146735                 0.863523    0.556026    2.670e-01   3.092e-01
beta = 2, static potential V(R) = -ln<W(R x 6)>/6 for R = 1..4: 0.359859, 0.719718, 1.079577, 1.439436
```

The 2×2 loop at `β = 2` is `0.697775⁴ = 0.237061`. The potential rises by exactly `σa² = 0.359859` per lattice spacing: perfectly linear, with no Coulomb term and no constant. At `β = 1` the 3×3 loop is already below `10⁻³`. Large loops are exponentially small signals, and measuring them against statistical noise is the main difficulty of string-tension measurements in four-dimensional simulations, where no exact answer is available.

#### The Character Expansion on a Torus

On a torus the plaquettes are not quite independent: their angles must add up to a multiple of `2π`. The cleanest way to handle the constraint is the **character expansion**, the Fourier series of the Boltzmann weight of one plaquette,

    e^{β cos θ} = Σ_{n=−∞}^{∞} I_n(β) e^{inθ},

which is the generating function of the modified Bessel functions (`I_{−n} = I_n`). The functions `e^{inθ}` are the characters of the irreducible representations of U(1), so the expansion decomposes the weight of each plaquette into representations, like decomposing a chord into notes.

Insert the expansion for every plaquette and integrate over the links. Each link appears in exactly two plaquettes, with opposite orientations, so it carries `e^{i(n_p − n_{p′})θ_ℓ}`, and `∫dθ_ℓ/2π` sets `n_p = n_{p′}`. On a connected lattice every plaquette is linked to every other, so all `n_p` are equal to a common `n`, and

    Z = Σ_n I_n(β)^V,    ⟨cos θ_p⟩ = Σ_n I_n(β)^{V−1} I_n′(β) / Σ_n I_n(β)^V,

with `I_n′ = ½(I_{n−1} + I_{n+1})`. The `n = 0` term is the infinite-volume answer `I₁/I₀`; the terms `n = ±1` are suppressed by `(I₁/I₀)^V = e^{−σa²V}`. That factor has a physical reading: it is the Wilson loop of the whole torus, a unit of electric flux wrapped around one cycle for the whole extent of the other, a "string" of length `L` living for time `L`. Finite-volume effects are exponentially small in the area, and in two-dimensional U(1) the module evaluates them exactly with `qfd.u1_plaquette_exact(beta, volume=V)`, summing `n` from −40 to 40.

**Example 12.11** (finite volume and the character expansion). The plaquette at `β = 2` for tori of `V` plaquettes, with two independent checks. For `V = 2` the constraint forces `θ₂ = −θ₁`, so `⟨cos θ₁⟩ = ∫cos θ e^{2β cos θ}/∫e^{2β cos θ} = I₁(2β)/I₀(2β)`; for `V = 3` the program integrates over `θ₁` and `θ₂` with `θ₃ = −θ₁ − θ₂` numerically:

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

On tiny tori the constraint matters a great deal: with `V = 2` the plaquette at `β = 2` behaves like an infinite-volume plaquette at `β = 4`, because the two plaquettes are locked together and each feels twice the coupling. At `V = 64`, the 8×8 torus of the simulations, the correction is `5×10⁻¹¹`, far below any statistical error we will reach. At `β = 4` it is `7×10⁻⁶` (0.863530 against 0.863523), because `I₁/I₀` is closer to 1 and the wrapped string is cheaper.

#### Exercises

**Exercise 12.10.** Compute the 2×2 Wilson loop at `β = 2` and read off `σa²`.

<details><summary>Answer</summary>

`⟨W(2×2)⟩ = (I₁/I₀)⁴ = 0.697775⁴ = 0.237061`, and `σa² = −ln⟨W⟩/4 = 0.359859`. The program checks the loop against the fourth power of the ratio of `θ` integrals.

</details>

**Exercise 12.11.** Show from the character expansion that the `V = 2` torus gives `⟨cos θ_p⟩ = I₁(2β)/I₀(2β)`, and deduce the identity `Σ_n I_n(β)² = I₀(2β)`.

<details><summary>Answer</summary>

Normalize `Z = ∫Π_p (dθ_p/2π) 2π δ_{2π}(Σ_p θ_p) e^{β Σ_p cos θ_p}`, with `2π δ_{2π}(x) = Σ_n e^{inx}` the periodic delta function. Doing the `n` sum last gives `Σ_n Π_p I_n(β) = Σ_n I_n(β)^V`, the character expansion. Doing the delta function first for `V = 2` sets `θ₂ = −θ₁` and leaves `∫dθ/2π e^{2β cos θ} = I₀(2β)`; differentiating, `⟨cos θ_p⟩ = ½ ∂_β ln Z = I₁(2β)/I₀(2β)`. Equating the two gives Neumann's addition formula `Σ_n I_n(β)² = I₀(2β)`.

</details>

**Exercise 12.12.** A Wilson loop in a theory with a Coulomb potential `V(R) = −e²/(4πR)` in four dimensions behaves for large loops as `⟨W⟩ ≈ e^{−c(R + T)}`. Explain why, and why a perimeter law means "not confined".

<details><summary>Answer</summary>

`⟨W⟩ ∝ e^{−V(R)T}` with `V(R) = V₀ − e²/(4πR)`, where the constant `V₀ ∝ 1/a` is the self-energy of the two lattice charges. For large `R` the potential tends to `V₀`, so `−ln⟨W⟩ ≈ V₀T`, plus a similar contribution from the short sides: a cost proportional to the perimeter, the self-energy of the charges' world lines. Separating the charges further costs nothing more, so they are free. An area law, `−ln⟨W⟩ ∝ RT`, means `V(R) ∝ R`: the energy grows without bound and the charges cannot be separated.

</details>
</content>
</invoke>

## 12.3 Monte Carlo and Honest Error Bars

A four-dimensional lattice of `16⁴` sites with an SU(3) matrix on each of its four links per site is an integral over more than two million real variables. No quadrature rule reaches it, and the only general method is importance sampling by a Markov chain. This sub chapter builds the chain for link variables, explains how to estimate the error of its averages, and runs it on the exactly solvable theory of Section 12.2.

### 12.3.1 Metropolis for Link Variables

The computational-physics book proved, in its §10.2.1, that a Markov chain whose transition probabilities satisfy detailed balance with respect to `π(U) = e^{−S[U]}/Z` has `π` as its stationary distribution, and that the Metropolis rule satisfies detailed balance. Here we only need to adapt the rule to angles and to make it fast.

#### Importance Sampling of Link Angles

The expectation value `⟨O⟩ = ∫DU O e^{−S}/Z` is estimated by the average of `O` over configurations `U⁽¹⁾, U⁽²⁾, …` produced by a Markov chain whose stationary distribution is `e^{−S}/Z`. For a U(1) link the **Metropolis update** proposes a new angle `θ′ = θ + d` with `d` drawn uniformly from `[−s, s]`, computes the change `ΔS` of the action, and accepts with probability `min(1, e^{−ΔS})`; on rejection the link keeps its old angle, and the old configuration is counted again. The proposal is symmetric (`d` and `−d` are equally likely) and preserves the Haar measure `dθ` of the circle, so the ratio of forward and backward transition probabilities is `e^{−ΔS}`, which is detailed balance. For SU(N) the proposal multiplies the link by a random group element near the identity, drawn with `X` and `X⁻¹` equally likely, for the same reason.

The point that makes the method efficient is locality. A link appears in only `2(d − 1)` plaquettes, two in two dimensions. The change of the action when `θ_μ(x)` moves by `d` involves only those two:

    ΔS = −β [cos(θ_p + s_μ d) − cos θ_p + cos(θ_{p′} − s_μ d) − cos θ_{p′}],

where `p` is the plaquette at `x` and `p′` the one behind it in the other direction, and `s_μ = +1` for the 1-links and `−1` for the 2-links (from the signs in the definition of `θ_p`). In the literature the product of the other three links of a plaquette is called a **staple**, after its shape, and the update of a link needs only the sum of its staples. `qfd.u1_metropolis` computes exactly this:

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

The comparison `rng.random() < exp(−max(ΔS, 0))` is the biased coin of the Metropolis rule: always accept downhill, accept uphill with probability `e^{−ΔS}`.

**Example 12.12** (the action change of one link). For a random 8×8 field at `β = 2`, three links are moved, and the two-plaquette formula is compared with the difference of the full Wilson actions before and after:

```text
--- Example 12.12: the action change of one link
  link        d        Delta S (two plaquettes)   Delta S (whole lattice)
  mu=0 (3,5)  +0.7     +1.1566083044              +1.1566083044
  mu=1 (6,0)  -1.2     +3.5918866830              +3.5918866830
  mu=0 (0,0)  +1.5     -4.8999689142              -4.8999689142
```

They agree to all printed digits. The local formula costs two cosines instead of 128, a saving that grows with the lattice and makes a sweep cost proportional to the number of links.

#### Updating Many Links at Once

A **sweep** gives every link one update attempt; times in a simulation are counted in sweeps. Updating the links one after another in a Python loop would be slow. But two links that share no plaquette can be updated simultaneously: the change of one does not enter the acceptance of the other, so doing them together is the same as doing them in sequence. In two dimensions the links fall into four such classes, the **sublattices**: 1-links on even rows, 1-links on odd rows, 2-links on even columns, 2-links on odd columns. The module updates one sublattice at a time with whole-array operations, which is why it runs on `numpy` at a few thousand sweeps per second, with three independent chains (one per `β`) side by side in a leading batch axis. For the Ising model the corresponding construction is the **checkerboard**: colour the sites like a chessboard, and the black sites, whose neighbours are all white, can be flipped together.

**Example 12.13** (four sublattices that share no plaquette). The program counts, for each sublattice of the 8×8 torus, how many times each plaquette is touched:

```text
--- Example 12.13: four sublattices that share no plaquette
  x-links, y even: 32 links touch 64 plaquettes, each at most 1 time(s)
  x-links, y odd : 32 links touch 64 plaquettes, each at most 1 time(s)
  y-links, x even: 32 links touch 64 plaquettes, each at most 1 time(s)
  y-links, x odd : 32 links touch 64 plaquettes, each at most 1 time(s)
  L = 7, x-links on even y: a plaquette is touched up to 2 times
```

Each sublattice of 32 links touches each of the 64 plaquettes exactly once, so its updates are independent of each other. On an odd lattice the parity classes wrap around and two links of the same class meet in a plaquette: the module requires `L` even. Each sublattice update satisfies detailed balance on its own, and the sweep is their product, which keeps `e^{−S}` stationary but is not itself reversible, as for the sequential sweep of the computational-physics book's §10.2.2.

#### The Proposal Step and the Acceptance Rate

The step `s` is a free parameter. Tiny steps are almost always accepted but move the link very little; large steps move it far when accepted but are mostly rejected. The **acceptance rate** measures where a simulation sits between the two failures, and in two-dimensional U(1) it can even be predicted, because the two plaquettes of a link are (up to the exponentially small finite-volume effects of Section 12.2.2) independent, each with density `e^{β cos θ}/(2πI₀)`. The predicted acceptance is the average of `min(1, e^{−ΔS})` over the two plaquette angles and the proposal, a three-dimensional integral that the program evaluates on a grid.

**Example 12.14** (predicting the acceptance rate). Prediction against the measured acceptance of the seeded 3000-sweep run, all at the module's default step `s = 1.5`:

```text
--- Example 12.14: predicting the acceptance rate
  beta   predicted (independent plaquettes)   measured (8x8, step 1.5)
   1     0.7334                               0.7330
   2     0.5577                               0.5577
   4     0.3941                               0.3934
```

They agree to better than `10⁻³`. The acceptance falls with `β`, because at large `β` the plaquettes sit near the bottom of their wells and almost any move of size 1.5 climbs uphill. A common rule of thumb aims at acceptances between 0.3 and 0.7; for the long runs of a production code one tunes `s` per `β` by measuring the autocorrelation time of the next section, not the acceptance, because the autocorrelation time is what costs computer time. The exact prediction is a luxury of the solvable model, and a powerful test: a sign error in `ΔS` would change the acceptance at once.

#### Exercises

**Exercise 12.13.** Show that the Metropolis update with a uniform proposal `d ∈ [−s, s]` satisfies detailed balance with respect to `e^{−S}dθ` on the circle, even when `s > π` so that `θ + d` wraps around.

<details><summary>Answer</summary>

The proposal density from `θ` to `θ′` is `g(θ′ − θ)`, with `g` the uniform density on `[−s, s]` wrapped onto the circle: `g(x) = Σ_k u(x + 2πk)`. Since `u(x) = u(−x)`, `g(θ′ − θ) = g(θ − θ′)`: the proposal is symmetric, wrapping included. The acceptance ratio `min(1, e^{−ΔS})/min(1, e^{+ΔS}) = e^{−ΔS} = π(θ′)/π(θ)`, so `π(θ)g(θ′ − θ)a(θ → θ′) = π(θ′)g(θ − θ′)a(θ′ → θ)`.

</details>

**Exercise 12.14.** Why do the four sublattices of Example 12.13 need `L` even, and what is the smallest number of independent classes on a three-dimensional lattice?

<details><summary>Answer</summary>

A 1-link at `(x, y)` shares a plaquette with the 1-links at `(x, y ± 1)`. Colouring rows by parity separates neighbours only if the colouring is consistent around the cycle of length `L`, which needs `L` even; for `L = 7` rows 6 and 0 are both "even" and adjacent, as the program shows. In three dimensions a μ-link shares plaquettes with μ-links displaced in either of the two other directions, so colouring the transverse plane like a checkerboard works: two classes per direction, six in all.

</details>

**Exercise 12.15.** Predict the acceptance at `β = 2` for steps `s = 0.5` and `s = π`. Which would you choose?

<details><summary>Answer</summary>

The program's integral gives 0.8326 for `s = 0.5` and 0.3249 for `s = π`, and a short run at `s = 0.5` confirms the first. Neither number decides the choice: a small step is accepted often but moves little, a large step moves far but rarely. The right criterion is the autocorrelation time per unit of computer time, which is usually smallest at intermediate acceptance; the notebook's "Try this" cell lets you measure it.

</details>

### 12.3.2 Autocorrelation and Binning

A Markov chain remembers. Each configuration is made from the last, so successive measurements are correlated, and `N` sweeps contain fewer than `N` independent pieces of information. The computational-physics book derived the consequences in its §10.4.1; here we state them in the form the course's functions use, and test the functions where the answer is known.

#### The Integrated Autocorrelation Time

For a stationary series `A_t` with variance `σ²` and autocorrelation function `ρ(t) = ⟨(A_s − ⟨A⟩)(A_{s+t} − ⟨A⟩)⟩/σ²`, the variance of the mean of `N` successive values is

    Var(Ā) ≈ (σ²/N) · 2τ_int,    τ_int = ½ + Σ_{t≥1} ρ(t),

so the true error of the mean is `σ√(2τ_int/N)`, not the naive `σ/√N`. The **integrated autocorrelation time** `τ_int` counts, in sweeps, how long the chain takes to produce an effectively new measurement: the series is worth `N/(2τ_int)` independent samples. Asking the same witness twice in a minute does not double the evidence.

Estimating `τ_int` from data has a trap. The estimated `ρ(t)` has noise of order `1/√N` at every `t`, and at large `t`, where the true `ρ` has decayed, the sum adds up noise and nothing else. Summing to the end of the series gives an estimate whose variance does not shrink with `N`. The cure is to sum only up to a **window** `W`, accepting a small bias (the neglected tail) to remove most of the noise. Madras and Sokal (1988) proposed choosing `W` self-consistently as the smallest window with `W ≥ c·τ_int(W)`; with `c ≈ 4`–`10` the bias is a few times `e^{−c}` for an exponential decay, and the statistical error of the estimate is about `τ_int √(2(2W + 1)/N)`. `qfd.integrated_autocorrelation_time(series, window=6.0)` does this, with `ρ(t)` from a fast Fourier transform:

```python
tau = 0.5
for t in range(1, n):
    tau += rho[t]
    if t >= window * tau:
        break
```

For a `(chains, n)` input it averages `ρ(t)` over the chains first, which treats independent chains as independent.

The process `x_{t+1} = φx_t + ξ_t`, with Gaussian noise `ξ` (an **AR(1)** process), is the standard test, because its autocorrelation is `ρ(t) = φ^t` exactly, so `τ_int = ½ + φ/(1 − φ) = (1 + φ)/(2(1 − φ))`.

**Example 12.15** (`τ_int` of an AR(1) series and the window). With `φ = 0.8`, `τ_int = 4.5`. The program sums the measured `ρ(t)` over fixed windows `W`, next to the exactly truncated sum, and then applies the automatic window:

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

Small windows are biased low, by exactly the neglected tail `φ^{W+1}/(1 − φ)`. Large windows are unbiased but noisy: at `W = 1000` the estimate has drifted to 2.93, because a thousand noisy terms of size `1/√N ≈ 0.003` each have been added. The automatic window stops at `W = 27 ≥ 6 × 4.41`, where the bias is `0.8²⁸/0.2 = 0.010` and the statistical error `4.5 √(110/10⁵) ≈ 0.15`; the estimate 4.41 lies within that error of 4.5. A window is a compromise like the aperture of a camera: open it too far and the picture is washed out by stray light, close it too far and it is too dark.

#### Binning

**Binning** (or **blocking**) estimates the true error without computing `ρ` at all (Flyvbjerg and Petersen 1989). Average the series in blocks of `b = 2^k` successive values and compute the naive error of the block means, `σ_b/√(N/b)`. For `b = 1` it is the naive error. As `b` grows the block means absorb the correlations inside each block, and once `b ≫ τ_int` they are independent: the block error then stops changing and equals the true error. Quantitatively,

    error_b² = (σ²/N) [1 + 2 Σ_{t=1}^{b−1} (1 − t/b) ρ(t)],

which rises with `b` toward `(σ²/N)·2τ_int`: a **plateau** whose height, divided by the naive error, is `√(2τ_int)`. The block error is the error of an average of block means, a population that gets smaller as `b` grows; with fewer blocks the estimate of the plateau becomes noisier, about `1/√(2N/b)` relative. `qfd.binning_errors(series)` returns the error for `b = 1, 2, 4, …`, stopping while at least 64 blocks remain, and never lets a block straddle two chains:

```python
for _ in range(levels):
    errs.append(np.std(x, ddof=1) / np.sqrt(x.size))
    m = x.shape[1] // 2 * 2
    x = 0.5 * (x[:, :m:2] + x[:, 1:m:2])
```

Each pass averages neighbouring pairs, so the block length doubles. The method is a coarse-graining of time, the one-dimensional cousin of Wilson's renormalization-group blocking of Chapter 6: average away the short scales until what remains is uncorrelated.

**Example 12.16** (binning an AR(1) series). The same series, with its exact error `σ√(2τ_int/N)`, where `σ² = 1/(1 − φ²)` for unit noise:

```text
--- Example 12.16: binning an AR(1) series
  block 2^k:        1        2        4        8       16       32       64      128      256      512     1024
  error:      0.00524  0.00703  0.00920  0.01147  0.01334  0.01447  0.01476  0.01520  0.01510  0.01549  0.01463
naive 0.00524 (sigma/sqrt(N) = 0.00527); exact sigma sqrt(2 tau/N) = 0.01581; plateau/naive = 2.791, sqrt(2 tau) = 3.000
```

The error rises until the blocks are several times `τ_int` long and levels off near the exact 0.0158; from `b = 64` on the estimates scatter between 0.0146 and 0.0155, the noise of an error estimated from fewer and fewer blocks (97 at `b = 1024`, an uncertainty of 7%). The plateau-to-naive ratio, 2.79 with the last level, against `√(2τ_int) = 3`, shows the usual slight underestimate of a finite run: honest error bars are themselves uncertain at the 10% level, and a statement like "2.3σ" should not be read to two digits.

#### The Ising Model at the Critical Point as a Test Bench

Before trusting the error analysis on a gauge theory we test it on a model with known answers, the two-dimensional Ising model at Onsager's critical temperature `T_c = 2/ln(1 + √2) = 2.269185`, on a 4×4 torus whose `2¹⁶ = 65536` states can be summed exactly. The computational-physics book did the same at `T = 2.5` with sequential sweeps; here the sampler is the checkerboard Metropolis of `qfd.ising_metropolis`, with 16 chains side by side, and the observable is the energy at the critical point, where correlations are strongest.

**Example 12.17** (the 4x4 Ising model at `T_c`, exactly). `qfd.ising_exact_enumeration` sums all states; the program checks the energy and specific heat against the 16×16 **row-to-row transfer matrix** `T`, with `Z = Tr T⁴` (the construction of Chapter 2 and of the advanced quantum mechanics book, §8.3.2, with a row of four spins as the "time slice"), differentiating `ln Z` numerically:

```text
--- Example 12.17: the 4x4 Ising model at T_c, exactly
T_c = 2.269185: enumeration of 65536 states: <E>/N = -1.565624, <|M|>/N = 0.843860, C/N = 0.783267
16x16 transfer matrix: <E>/N = -1.565624, C/N = 0.783266
```

The two methods agree to `10⁻⁶`, the accuracy of the finite-difference second derivative used for `C`.

**Example 12.18** (Metropolis and binning for the 4x4 Ising model). Sixteen chains of 2000 sweeps after 200 of thermalization, seed 3:

```text
--- Example 12.18: Metropolis and binning for the 4x4 Ising model
16 checkerboard chains x 2000 sweeps (seed 3): <E>/N = -1.56546 +- 0.00424
  error vs block length 1, 2, 4, 8, 16: 0.00280, 0.00342, 0.00387, 0.00414, 0.00424
  tau_int = 1.201 sweeps; binned/naive = 1.512, sqrt(2 tau_int) = 1.550; deviation from exact = +0.04 binned errors
```

The Monte Carlo energy lies 0.04 binned errors from the exact value. The binned error rises from 0.00280 to a plateau near 0.0042, and the ratio 1.512 matches `√(2τ_int) = 1.550` within 3%: the two independent estimates of the true error, one from `ρ(t)` and one from blocks, agree. With `τ_int = 1.2` sweeps the Ising energy decorrelates quickly on so small a lattice; the computational-physics book's §10.4.2 showed how the time grows like `L^z`, `z ≈ 2`, on larger ones.

#### Exercises

**Exercise 12.16.** Derive `τ_int = (1 + φ)/(2(1 − φ))` for the AR(1) process, and show that the error of the mean is `√(2τ_int)` times the naive one.

<details><summary>Answer</summary>

Multiplying `x_{t+1} = φx_t + ξ_t` by `x_s` (`s ≤ t`) and averaging, `⟨x_{t+1}x_s⟩ = φ⟨x_t x_s⟩`, so `ρ(t) = φ^t`. Then `τ_int = ½ + Σ_{t≥1} φ^t = ½ + φ/(1 − φ) = (1 + φ)/(2(1 − φ))`. For the mean, `Var(x̄) = (σ²/N)[1 + 2Σ_{t=1}^{N−1}(1 − t/N)ρ(t)] → (σ²/N) 2τ_int` for `N ≫ τ_int`, so the error is `σ√(2τ_int/N) = √(2τ_int) × σ/√N`. For `φ = 0.8`, `√(2 × 4.5) = 3`.

</details>

**Exercise 12.17.** How many samples does the 4×4 Ising energy at `T_c` need for an error of `10⁻⁴`?

<details><summary>Answer</summary>

The standard deviation of one sample of `E/N` is `σ = 0.5012` (the naive error times `√32000`). With `τ_int = 1.2`, `N = 2τ_int σ²/ε² = 6.0×10⁷` samples, about `3.8×10⁶` sweeps of the 16 chains. The error falls only like `1/√N`: one more digit costs a hundred times more computer time.

</details>

**Exercise 12.18.** Why does `qfd.binning_errors` stop while 64 or more blocks remain, rather than going on to a single block?

<details><summary>Answer</summary>

The error estimated from `n_b` block means has a relative uncertainty of about `1/√(2(n_b − 1))`. With 64 blocks that is about 9%; with 4 blocks it would be 41%, and with one block the standard deviation is undefined. The last levels trade bias for noise exactly as the window of `τ_int` does, and a plateau must be judged over several levels, not read from the last one.

</details>

### 12.3.3 Compact U(1) by Monte Carlo

Everything is now in place to simulate the gauge theory and compare with the exact answers. The run is the course's worked example: an 8×8 torus, three couplings side by side, 3000 sweeps after 200 of thermalization from the cold start `θ = 0`, seed 7.

#### The Simulation against the Exact Plaquette

**Example 12.19** (compact U(1) on an 8x8 torus). The plaquette, averaged over the 64 plaquettes after each sweep and then over the run, with its binned error, against the exact torus value from the character expansion and the infinite-volume `I₁/I₀`:

```text
--- Example 12.19: compact U(1) on an 8x8 torus
3000 sweeps after 200 of thermalization, seed 7, step 1.5
  beta   <cos theta_p> MC      exact (V = 64)   I1/I0 (V = inf)
   1     0.44615 +- 0.00200   0.446390         0.446390
   2     0.69759 +- 0.00156   0.697775         0.697775
   4     0.86453 +- 0.00079   0.863530         0.863523
```

All three agree with the exact values. At `β = 1` and 2 the Monte Carlo is a tenth of an error bar away; at `β = 4` it is 1.3 error bars away, an unremarkable fluctuation for one of three independent runs. The exact torus value and the infinite-volume one differ by `7×10⁻⁶` at `β = 4`, a hundred times less than the statistical error: on this lattice, finite volume is invisible in the plaquette.

#### Reading the Error Bars

**Example 12.20** (reading the error bars). The same runs, with the naive error, the plateau of the binning, the ratio of the two, `τ_int` of the plaquette and the deviation in units of the binned error:

```text
--- Example 12.20: reading the error bars
  beta   naive err   binned err   binned/naive   tau_int   sqrt(2 tau_int)   (MC - exact)/binned err
   1     0.00136     0.00200      1.469          1.14      1.511             -0.12
   2     0.00094     0.00156      1.661          1.66      1.822             -0.12
   4     0.00045     0.00079      1.771          1.66      1.822             +1.27
  blocks of beta = 4: 0.00045, 0.00054, 0.00066, 0.00072, 0.00075, 0.00079
```

The binned errors exceed the naive ones by 1.5 to 1.8, and the ratios follow `√(2τ_int)` within about 10%. At `β = 4` the blocks of the last line are still rising slowly at the last level, 0.00075 to 0.00079: the plateau is not quite reached in 3000 sweeps, and the true error is slightly larger than quoted, which makes the 1.27 deviation even less remarkable. The plaquette autocorrelation time grows from 1.1 to 1.7 sweeps between `β = 1` and 4, while the acceptance falls from 0.73 to 0.39: at weak coupling the chain moves less per sweep.

An error bar without its autocorrelation time is not an error bar. Had we quoted the naive errors, the `β = 4` result would be 2.2 "standard errors" from the exact value and would invite a hunt for a bug that does not exist.

#### The Exact Distribution of the Topological Charge

The plaquette is a local observable, and local observables decorrelate fast. The topological charge `Q` is global: it can change only when the field as a whole is rearranged. To test whether the simulation samples it correctly we need its exact distribution, which the gauge-fixed picture also provides.

On the torus, the principal-value plaquette angles `θ_p ∈ (−π, π]` are independent with density `∝ e^{β cos θ_p}`, except for the constraint that their sum is `2π` times an integer, and that integer is `Q`. So

    P(Q) ∝ ∫ Π_p dθ_p e^{β Σ_p cos θ_p} δ(Σ_p θ_p − 2πQ) ∝ ∫ dk e^{2πikQ} F(k)^V,

with `F(k) = ∫_{−π}^{π} e^{β cos θ − ikθ} dθ`, by the Fourier representation of the delta function. At integer `k`, `F(k) = 2πI_k(β)`, the character expansion again; at non-integer `k` the integral reaches the shape of the distribution inside each unit of charge. A second, independent route uses the characteristic function: differentiating `⟨e^{iφQ}⟩ = Σ_n F(n + φ/2π)^V / Σ_n F(n)^V` twice at `φ = 0` gives `⟨Q²⟩` as a sum of one-dimensional integrals. At large `β` both reduce to a Gaussian: `Q` is a sum of `V` nearly independent angles of variance `⟨θ²⟩ ≈ 1/β`, divided by `2π`, so `⟨Q²⟩ ≈ V/(4π²β)`, equivalently `P(Q) ∝ e^{−2π²βQ²/V}`, the Boltzmann factor of the smooth charge-`Q` field of Example 12.6.

**Example 12.21** (the exact distribution of the topological charge). For the 8×8 torus, by the Fourier integral and by the derivative series, with the Gaussian estimate for comparison:

```text
--- Example 12.21: the exact distribution of the topological charge
  beta   P(0)      P(+-1)    P(+-2)    P(+-3)     <Q^2> (k integral)  <Q^2> (series)  V/(4 pi^2 beta)
   1     0.24731   0.20409   0.11470   4.39e-02   2.600719            2.600719        1.621139
   2     0.35899   0.23922   0.07112   9.56e-03   1.239299            1.239299        0.810569
   4     0.57442   0.20348   0.00925   5.78e-05   0.482016            0.482016        0.405285
```

The two exact methods agree to all printed digits. At `β = 4` the charge is 0 more than half the time and `|Q| ≥ 2` only 2% of the time; `⟨Q²⟩ = 0.482`, a **topological susceptibility** `χ_t = ⟨Q²⟩/V = 0.0075` per plaquette. The Gaussian estimate `V/(4π²β)` is 16% low at `β = 4` and much worse at `β = 1`, because the compact weight is wider than its Gaussian approximation (Exercise 12.20).

#### Topological Freezing

**Example 12.22** (topology in the short and the long run). The charge series of the 3000-sweep run, with the number of sweeps in which `Q` changed, its autocorrelation time, the plaquette's for comparison, and `⟨Q²⟩` against the exact value; then a separate run of 15000 sweeps at `β = 4`:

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

At `β = 1` the charge changes in most sweeps and its autocorrelation time is below one sweep. At `β = 4` it changed 53 times in 3000 sweeps, its autocorrelation time is 33 sweeps, twenty times the plaquette's, and the short run's `⟨Q²⟩ = 0.221` is less than half the exact 0.482: the run visited `Q = −2 … 1` but spent too long at `Q = 0`. The plaquette of the same run passed its test (Example 12.19). A simulation can be perfectly right about one observable and badly wrong about another, and nothing in the first warns about the second. The long run, with 286 changes of `Q`, gets `⟨Q²⟩ = 0.476 ± 0.042`, within 0.2 errors of the exact value; its autocorrelation time, 35 sweeps, also shows that the short run's estimate of 33 was itself uncertain.

The reason is geometric. `Q` can change only when some plaquette angle passes through `±π`, where its principal value jumps by `2π`; the Boltzmann weight of a plaquette at `θ = π` is `e^{−2β}` times the weight at `θ = 0`. From `β = 2` to `β = 4` that factor falls by `e^{−4} ≈ 1/55`, and the number of changes falls from 1416 to 53. A local algorithm must push a plaquette over this barrier, like a ball that must be shaken over a ridge to move from one valley to the next, and the ridge rises with `β`. In two dimensions the barrier is a single plaquette. In four-dimensional QCD the charge changes when an instanton shrinks to the size of the lattice spacing and falls through it, at a cost of roughly its action `8π²/g²`, which grows without bound as `g → 0` in the continuum limit. There the autocorrelation time of `Q` grows so fast toward the continuum that simulations at small lattice spacings can stay in one topological sector for their whole length, the problem of **topological freezing**. Remedies change the boundary conditions so that topology can flow in and out, or change the algorithm, but the first defence is the one used here: measure the autocorrelation of the slowest observable you can think of, not of the most convenient.

#### Exercises

**Exercise 12.19.** In Example 12.20 the ratio binned/naive is 1.47 at `β = 1` against `√(2τ_int) = 1.51`. Use the block formula of Section 12.3.2 to explain why the last binning level can stay slightly below the plateau even when `b ≫ τ_int`.

<details><summary>Answer</summary>

`error_b² = (σ²/N)[1 + 2Σ_{t<b}(1 − t/b)ρ(t)] = (σ²/N)[2τ_int − 2Σ_{t<b}(t/b)ρ(t) − 2Σ_{t≥b}ρ(t)]`. For `b = 32` and `τ ≈ 1`, the middle term is about `2τ²/b`, a few per cent of `2τ`, so the block error lies a per cent or two below the plateau. The larger part of the difference is statistical: with 93 blocks the error estimate itself has a relative uncertainty of about 7%.

</details>

**Exercise 12.20.** The Gaussian estimate `⟨Q²⟩ ≈ V/(4π²β)` gives 0.4053 at `β = 4`. Replace `1/β` by the exact `⟨θ_p²⟩` of the weight `e^{β cos θ}` and compare with the exact 0.4820.

<details><summary>Answer</summary>

The exact `⟨θ²⟩ = ∫θ²e^{4cos θ}dθ/∫e^{4cos θ}dθ = 0.2982`, larger than `1/β = 0.25` by the `1/(2β²)` of Exercise 12.8 and higher terms. Then `V⟨θ²⟩/(4π²) = 0.4835`, within 0.3% of the exact 0.4820. The small remaining difference is the non-Gaussian shape of `P(Q)` at integer `Q`: the sum of 64 angles is nearly Gaussian, but it is sampled only at multiples of `2π`.

</details>

**Exercise 12.21.** How many sweeps does a 5% measurement of `⟨Q²⟩` at `β = 4` need on the 8×8 torus?

<details><summary>Answer</summary>

From the long run, `Var(Q²) = 0.381` and `τ_int(Q²) = 34.9`, so `N = 2τ Var(Q²)/(0.05 × 0.482)² ≈ 4.6×10⁴` sweeps, fifteen times the course's run. The plaquette reaches 0.1% in 3000 sweeps; the topology needs fifteen times more for 5%.

</details>
</content>
</invoke>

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

```text
--- Example 12.23: the string tension towards the continuum
   beta   sigma a^2        sigma/g^2 = beta sigma a^2   beta (sigma/g^2 - 1/2)
      1   8.065623e-01     0.806562                     0.30656
      4   1.467352e-01     0.586941                     0.34776
     16   3.228793e-02     0.516607                     0.26571
     64   7.874429e-03     0.503963                     0.25366
    256   1.956953e-03     0.500980                     0.25090
```

`σ/g²` falls from 0.81 at `β = 1` to 0.50098 at `β = 256`, approaching the Coulomb value ½. The last column multiplies the deviation by `β = 1/(g²a²)` and tends to ¼: the deviation is `g²a²/4`, a correction of order `a²`. This is the pattern of every lattice computation. A dimensionless physical ratio, computed at a sequence of spacings, approaches its continuum value along a curve that is a power series in `a²` (for the Wilson gauge action) whose first coefficient can itself be measured. At `β = 1` the lattice spacing is comparable to the physical length `1/g`, and the lattice result is 60% off; at `β = 16` it is 3% off; at `β = 256` it is 0.2% off.

#### The O(a²) Correction and Extrapolation

The asymptotic series of the Bessel functions gives more terms. With `x = 1/β` and the expansion `I₁/I₀ = 1 − x/2 − x²/8 − x³/8 + …` (Exercise 12.8 and one more order),

    σa² = −ln(1 − u),  u = x/2 + x²/8 + x³/8,
    σa² = u + u²/2 + u³/3 + … = x/2 + x²/4 + 11x³/48 + …,

so

    σ/g² = ½ + g²a²/4 + 11 g⁴a⁴/48 + O(a⁶).

Only even powers of `a` appear, as Symanzik's analysis of lattice artefacts predicts for an action whose leading irrelevant operators have dimension six. Knowing the form of the corrections lets us remove the leading one. If `f(a) = f₀ + c a² + …`, two spacings determine both `f₀` and `c`: with `a²` in the ratio 4 : 1 (`β = 64` and `256`), `f₀ ≈ (4f(256) − f(64))/3`. This is Richardson extrapolation, the same elimination of a known power that the computational-physics book applied to finite differences.

**Example 12.24** (the `O(a²)` correction and extrapolation). The three-term series against the exact ratio, and the extrapolation:

```text
--- Example 12.24: the O(a^2) correction and extrapolation
   beta   sigma/g^2 exact   1/2 + 1/(4 beta) + 11/(48 beta^2)   difference
     16   0.516606958       0.516520182                       +8.68e-05
     64   0.503963427       0.503962199                       +1.23e-06
    256   0.500980078       0.500980059                       +1.88e-08
Richardson from beta = 64 and 256 (error ~ 1/beta): 0.499986; from beta = 256 alone: 0.500980
```

The remainder after three terms falls by 65 when `β` grows by 4, the `1/β³` of the next term. The extrapolation from `β = 64` and 256 lands at 0.499986, about seventy times closer to ½ than the finer lattice alone; what remains, `−(11/48)/16384 = −1.4×10⁻⁵`, comes from the `1/β²` term, which a two-point extrapolation does not remove. In a real simulation each `f(a)` carries a statistical error, and an extrapolation amplifies errors (here by `√17/3 ≈ 1.4` for equal errors on the two inputs), so the gain is smaller, but the principle is the same: a continuum result is a fit, and the fit's form comes from theory.

#### Asymptotic Freedom Sets the Lattice Spacing

In four-dimensional SU(N), `g` is dimensionless and there is no scale in the classical theory. The scale comes from the running coupling, through the dimensional transmutation of Chapter 10: `Λ = μ exp(−8π²/(β₀g²(μ)))` at one loop, with `β₀ = 11N/3 − 2n_f/3` (`qfd.qcd_beta0`). On the lattice the natural scale is `μ = 1/a` and `g` is the bare coupling, so with `g² = 2N/β`,

    aΛ = exp(−8π²/(β₀ g²)) = exp(−4π²β/(Nβ₀)).

As `β → ∞` the spacing vanishes exponentially in units of `1/Λ`: the continuum limit of an asymptotically free theory sits at infinite `β`, zero bare coupling. This is the zoom lens of the renormalization group read backwards. The lens setting is `β`; turning it up magnifies the picture, so the same physical object (a proton, of size `~1/Λ`) covers more and more lattice sites. A theory without asymptotic freedom, like `φ⁴` in four dimensions, has no such fixed point at weak coupling, and its continuum limit is free, the triviality met in Chapters 5 and 6.

**Example 12.25** (the lattice spacing of SU(3) from asymptotic freedom). Pure SU(3) gauge theory, `n_f = 0`, `β₀ = 11`, at three couplings in the range where quenched simulations are run:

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

The naive dispersion `sin p` follows `p` near 0, reaches its maximum at `p = π/2`, and returns to zero at the zone edge, where a second massless particle lives. With 8 or 16 points per axis the count is the same, `2^d`: the doublers are a property of the operator, not of the grid.

#### Wilson Fermions

Wilson's (1974) remedy adds to the action a second-derivative term that vanishes in the continuum limit but gives the doublers a mass of order the cutoff:

    S_W = S_naive − (r/2) a^{d+1} Σ_x ψ̄(x) Σ_μ (ψ(x + μ̂) + ψ(x − μ̂) − 2ψ(x))/a²,

the **Wilson term** `(r/2)aψ̄(−□)ψ` with a parameter `r` (usually 1). In momentum space it adds `(r/a)Σ_μ(1 − cos(p_μa))` to the mass. Near `p = 0` this is `(r/2)ap² → 0`, harmless; at a corner with `n_π` components equal to `π/a` it is `2rn_π/a`. So the species at the corners get masses

    m + 2r n_π/a,    with multiplicity C(d, n_π),

and as `a → 0` all but one become infinitely heavy and decouple. The sum of multiplicities is `Σ_k C(d, k) = 2^d`: every doubler is accounted for. `qfd.wilson_doubler_masses(d, r, m)` enumerates the corners and returns the masses with their multiplicities.

**Example 12.27** (Wilson fermion masses). In four dimensions, for `r = 1` and `r = ½`, and in one dimension the modulus of the free operator at the zone edge:

```text
--- Example 12.27: Wilson fermion masses
d = 4, r = 1: mass (1/a) -> multiplicity: 0: 1, 2: 4, 4: 6, 6: 4, 8: 1
d = 4, r = 0.5: mass (1/a) -> multiplicity: 0: 1, 1: 4, 2: 6, 3: 4, 4: 1
1D, r = 1: |D(p)| at p = pi: naive 1.2e-16, Wilson 2.000000; zeros of the Wilson |D| on the grid: 1
```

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
