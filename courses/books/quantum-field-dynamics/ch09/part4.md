
## 9.4 Where It Fails: Gribov Copies

Everything so far assumed that `G(A^α) = 0` has one solution per orbit. Gribov (1978) showed that for the Coulomb and Landau gauges of a non-Abelian theory it does not: large fields have several gauge-equivalent *copies* satisfying the same condition. Perturbation theory, near `A = 0`, never notices; a non-perturbative definition does. This sub chapter sees the problem in the SO(2) model, then on a lattice ring, and ends with the theorem that no continuous gauge condition escapes it.

### 9.4.1 Gribov Copies in Two Variables

A straight gauge-fixing line through the origin crosses every circle of the SO(2) model twice: the simplest Gribov problem.

#### Two Crossings per Orbit

Fix `S = (|x|² − 1)²` with `G = x₂ = 0`. Rotating `(x₁, 0)` by `θ` gives `x₂ = x₁ sin θ`, so `∂G/∂θ = x₁` and the naive determinant is `Δ = |x₁|`. With the group volume restored,

    Z_naive = 2π ∫_{−∞}^{∞} dx₁ |x₁| e^{−S(|x₁|)} = 2 · 2π∫₀^∞ r e^{−S(r)} dr = 2Z.

The line meets the orbit of radius `r` at `x₁ = +r` and `x₁ = −r`, two *Gribov copies*, the factor 2 of Example 9.12.

**Example 9.23** (Two Gribov copies per orbit). `qfd.gauge_fixed_partition_function("naive")`:

<<OUT 9.23>>

Exactly twice the `Z` of Example 9.11: each orbit is counted from both sides of the origin.

#### Counting the Copies

The insertion of 1 must count every solution:

    ∫dθ δ(G(x^θ)) = Σ_i 1/|∂G/∂θ(θ_i)|,    so    1/Δ = Σ_copies 1/|∂G/∂θ|.

Both copies have `|∂G/∂θ| = r`, so `Δ = r/2 = |x₁|/2`, the module's `"copies"` mode. Alternatively keep only `x₁ > 0`, which contains one copy per orbit, a *fundamental modular region* (Exercise 9.25).

**Example 9.24** (Counting the copies restores Z). With `Δ = |x₁|/2`:

<<OUT 9.24>>

Here every orbit has exactly two copies, so the naive error is a constant factor that cancels in every normalized `⟨O⟩ = Z_O/Z`. The real problem is worse: the number of copies depends on the field, and the copies do not share the sign of the determinant. [§9.4.2](#942-gribov-copies-in-gauge-theories) shows both; the sign comes first.

#### The Signed Determinant

A Grassmann integral returns `det(δG/δα)` with its sign; it cannot take an absolute value. In perturbation theory the sign is fixed (the operator is near `−∂²`, positive in Euclidean signature). Over a whole orbit it is not: the module's `"signed"` mode uses `Δ = x₁`, what ghosts compute, and the copies `±r` cancel. This is not special to straight lines. On a closed orbit any smooth gauge function `G(θ)` is periodic, so its slope at successive simple zeros alternates in sign, and the signed count `Σ_i sign G′(θ_i) = ∫dθ G′δ(G)` vanishes however many copies there are. A road around a lake crosses the shore as often going in as coming out.

**Example 9.25** (The signed determinant cancels the copies). The signed integral, then four gauge functions on the unit circle, with the copies and signed count computed from the slopes at the zeros and by integrating `|G′|δ(G)` and `G′δ(G)` with a smeared δ:

<<OUT 9.25>>

With 2, 2, 6 and 4 copies, the signed count is always zero. This is Neuberger's theorem in miniature: a ghost integral over a compact orbit sums the copies with alternating signs, and on the lattice, where the gauge group is compact at every site, the BRST-gauge-fixed partition function and every expectation value become `0/0` (Neuberger 1987).

#### Exercises

**Exercise 9.25.** Restrict the slice to `x₁ > 0` and show that `Δ = |x₁|` gives `Z`.

<details><summary>Answer</summary>

`2π∫₀^∞ x₁ e^{−S(x₁)} dx₁` is the polar form of `Z` with `r = x₁`, `(π^{3/2}/2)(1 + erf 1) = 5.13038121`, as the program finds.

</details>

**Exercise 9.26.** For the slice `G = x₂ − c`, show that a circle has two copies with `|∂G/∂θ| = √(r² − c²)` if `r > |c|` and none if `r < |c|`, and compute `Z_slice` with `Δ = |x₁|/2` for `c = 0.5`.

<details><summary>Answer</summary>

`r sin θ = c` has two solutions for `r > |c|`, at `x₁ = ±√(r² − c²)`, and none otherwise; `∂x₂/∂θ = x₁`. With `x₁dx₁ = r dr` and `u = r²`, `Z_slice = π∫_{c²}^∞ e^{−(u−1)²}du = (π^{3/2}/2)(1 + erf(1 − c²)) = 4.76413791`, short of `Z` by `2π∫₀^{0.5} r e^{−S}dr = 0.36624330`, the weight of the orbits the slice misses.

</details>

**Exercise 9.27.** Show that `∫₀^{2π} G′(θ)δ(G(θ))dθ = 0` for smooth periodic `G` with simple zeros. What does `∫|G′|δ(G)dθ` count?

<details><summary>Answer</summary>

On each monotonic piece substitute `u = G(θ)`: each crossing of `u = 0` gives `+1` going up and `−1` going down, and a periodic function crosses equally often each way. With `|G′|` every crossing gives `+1`: it counts the copies.

</details>

### 9.4.2 Gribov Copies in Gauge Theories

In a field theory the copies are many, their number depends on the field, and their determinants have both signs. A ring of compact U(1) links shows all three.

#### Copies on a Lattice Ring

Each link `x → x + 1` of an `N`-site ring carries an angle `θ_x`, the lattice `aA(x)`, as in [§12.1.2](12-lattice-field-theory.md#1212-gauge-fields-on-links). A gauge transformation acts as `θ_x → θ_x + α_{x+1} − α_x`, and the only invariant is the *holonomy* `Φ = Σθ_x mod 2π`, the lattice `∮A dx`. *Lattice Landau gauge* maximizes

    F(α) = Σ_x cos θ_x^α.

Its stationary points satisfy `sin θ_y^α = sin θ_{y−1}^α`, the lattice `∂·A = 0`, so every angle is `β` or `π − β`, with `β` fixed by the holonomy. The Faddeev–Popov operator is minus the Hessian,

    M = Σ_x cos θ_x (e_{x+1} − e_x)(e_{x+1} − e_x)ᵀ,

a Laplacian with link weights `cos θ_x`. It depends on the field, like `∂·D`, because the links are compact. The equal-angle copies, `Nβ = Φ + 2πk` with `|β| < π/2`, are local maxima, the configurations a gauge-fixing algorithm finds; there is one for each `k` with `|Φ + 2πk| < Nπ/2`, about `N/2`. Copies with angles at `π − β` are saddles or minima. The chapter's program enumerates all of them with a helper, `ring_copies`, and cross-checks small rings by Newton's method from random gauges.

**Example 9.26** (Gribov copies of lattice Landau gauge on a ring). For `Φ = 0.5`:

<<OUT 9.26>>

The solutions of the gauge condition grow combinatorially, to 102 960 for 16 links, and the maxima linearly with the volume. Root finding confirms the 6 and 12 solutions for `N = 3, 4`. And the count depends on the field: `N = 3` has one maximum at `Φ = 0.5` and two at `Φ = 3.0`. No constant factor can divide that out.

#### Neuberger's Zero

`F` is a smooth function on the gauge transformations, a torus `T^{N−1}` once the global rotation is fixed by `α₀ = 0`. By Morse theory (the Poincaré–Hopf theorem), its stationary points counted with the sign of the Hessian determinant add up to the *Euler characteristic*, which is 0 for a torus: every peak on a doughnut is balanced by passes. Up to a fixed overall sign, that is the sign of the Faddeev–Popov determinant, so

    Σ_copies sign det′M = χ(T^{N−1}) = 0,

which is what the ghost integral computes. Neuberger (1987) made the argument for lattice gauge theory with any compact group: numerator and denominator of every expectation value vanish.

**Example 9.27** (Neuberger's zero: the signed sum over copies). `det′M`, the product of the nonzero eigenvalues, at every copy, checked with the matrix-tree theorem `det′M = N Σ_x Π_{y≠x} w_y`:

<<OUT 9.27>>

The absolute determinants are large, the signed sum is zero. For `N = 3`: one maximum (`+`), three saddles (`−`), two minima (`+`), `1 − 3 + 2 = 0`, the Euler characteristic of the two-torus. A ghost integral cannot tell a peak from a pass.

#### Horizons and Singer's Theorem

Gribov proposed restricting the integral to the *first Gribov region* `Ω`, the Landau-gauge configurations where `−∂·D` is positive; its boundary, where the lowest eigenvalue reaches zero, is the *Gribov horizon* of Example 9.16. Inside `Ω` the ghosts compute `|det|`, but `Ω` still contains copies, and the fundamental modular region inside it is not known explicitly. A cleverer gauge condition does not help: Singer (1978) proved that for a non-Abelian theory on the four-sphere `S⁴` (compactified spacetime) no continuous gauge condition selects exactly one representative per orbit. The space of orbits is twisted, as a Möbius strip cannot be combed into a cylinder, so a continuous slice crosses some orbits several times or misses some (Exercise 9.26 shows a slice missing orbits).

Where are the copies? Roughly where `g|A|` competes with the smallest momentum of the box, `k_min = 2π/L`. For a constant SU(2) field along one direction, Example 9.16's lowest eigenvalue `k_min² − gk_minA` vanishes at `gA = k_min`.

**Example 9.28** (The Gribov horizon comes closer in a larger box). Root finding for four box sizes, and the holonomy at the horizon:

<<OUT 9.28>>

The horizon distance falls like `1/L`: in infinite volume, fields arbitrarily close to `A = 0` reach it through the infrared modes. This field has zero field strength, and at the horizon its adjoint holonomy is the identity, so it is the gauge transform of `A = 0` by `U = exp(i(2πx/L)n̂·T)`, periodic on the adjoint fields of pure Yang–Mills theory though `−1` in the fundamental. The vacuum has a copy on the horizon. Large volumes and the infrared, where the recipe fails, are where QCD confines.

What survives? Perturbation theory near `A = 0` is unaffected: the Feynman rules of this chapter, the β function of [Chapter 10](10-asymptotic-freedom.md) and the precision tests of QCD stand. Non-perturbatively, one route restricts the integral to the Gribov region, the program of Gribov and Zwanziger, which changes the infrared gluon and ghost propagators. The other avoids gauge fixing: on a lattice the gauge group at each site is compact, its volume finite, and gauge-invariant quantities are computed with no gauge fixing at all, the subject of [Chapter 12](12-lattice-field-theory.md).

#### Exercises

**Exercise 9.28.** For `N = 32`, `Φ = 0.5`, how many local maxima are there? Compare `det′M` of the two with the smallest `|β|`.

<details><summary>Answer</summary>

`|0.5 + 2πk| < 16π` gives `k = −8, …, 7`: 16. With equal weights the matrix-tree theorem gives `det′M = N² cos^{N−1}β`: for `k = 0`, `β = 0.0156` and `cos^{31}β = 0.996`; for `k = −1`, `β = −0.181` and `cos^{31}β = 0.601`. The copies carry different weights, so even the maxima do not reduce to a constant factor.

</details>

**Exercise 9.29.** Where is the horizon of Example 9.28 for `L = 100`, and why is infinite volume the dangerous limit?

<details><summary>Answer</summary>

`gA = 2π/100 = 0.062832`. The smallest momentum `2π/L` goes to zero, so ever weaker fields bring the lowest eigenvalue to zero.

</details>

**Exercise 9.30.** Explain `1 − 3 + 2 = 0` for the `N = 3` ring with a function on a doughnut, and say why "take the global maximum" is not a BRST gauge fixing.

<details><summary>Answer</summary>

The height of a doughnut standing on its edge has a top, a bottom and two passes; deformations add maxima, minima and saddles in pairs that keep `max − saddles + min = 0`. Picking the global maximum is a non-local rule, not a condition `G = 0` with a local Faddeev–Popov operator; it cannot be written as `s(Ψ)`, though it is perfectly usable for gauge-fixed lattice measurements.

</details>

## Further reading

- C. N. Yang and R. L. Mills, *Conservation of isotopic spin and isotopic gauge invariance*, Physical Review, 1954.
- L. D. Faddeev and V. N. Popov, *Feynman diagrams for the Yang–Mills field*, Physics Letters B, 1967.
- C. Becchi, A. Rouet and R. Stora, *Renormalization of gauge theories*, Annals of Physics, 1976.
- T. Kugo and I. Ojima, *Local covariant operator formalism of non-Abelian gauge theories and quark confinement problem*, Progress of Theoretical Physics Supplement, 1979.
- V. N. Gribov, *Quantization of non-Abelian gauge theories*, Nuclear Physics B, 1978.
- I. M. Singer, *Some remarks on the Gribov ambiguity*, Communications in Mathematical Physics, 1978.
- H. Neuberger, *Nonperturbative BRS invariance and the Gribov problem*, Physics Letters B, 1987.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
