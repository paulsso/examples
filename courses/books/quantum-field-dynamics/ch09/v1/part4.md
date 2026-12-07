
## 9.4 Where It Fails: Gribov Copies

Every argument so far assumed that the gauge condition `G(A^α) = 0` has exactly one solution on each orbit. Gribov (1978) showed that for the Coulomb and Landau gauges of a non-Abelian theory it does not: large fields have several gauge-equivalent copies satisfying the same condition. Perturbation theory, which expands about `A = 0`, never notices. A non-perturbative definition of the gauge-fixed theory does. This sub chapter sees the problem first in the SO(2) model of §9.2.1, where it can be integrated exactly, then on a lattice of compact links, and ends with the topological theorem that says no continuous gauge condition escapes it.

### 9.4.1 Gribov Copies in Two Variables

The SO(2) model has closed orbits, circles, and a straight gauge-fixing line through the origin crosses every circle twice. That is the simplest possible Gribov problem.

#### Two Crossings per Orbit

Apply the Faddeev–Popov recipe to `S = (|x|² − 1)²` with the gauge condition `G(x) = x₂ = 0`. Rotating a point of the slice `(x₁, 0)` by `θ` gives `x₂ = x₁ sin θ`, so `∂G/∂θ = x₁` at `θ = 0` and the naive Faddeev–Popov determinant is `Δ = |x₁|`. With the group volume `2π` restored, the gauge-fixed integral is

    Z_naive = 2π ∫_{−∞}^{∞} dx₁ |x₁| e^{−S(|x₁|)} = 2 · 2π∫₀^∞ r e^{−S(r)} dr = 2Z.

The line meets the orbit of radius `r` at `x₁ = +r` and at `x₁ = −r`, and the recipe counts both. These two points are *Gribov copies*: distinct, gauge-equivalent configurations that satisfy the same gauge condition. In Example 9.14 they appeared as the factor 2 in `∫dθ δ(r sin θ) = 2/r`.

**Example 9.25** (Two Gribov copies per orbit). `qfd.gauge_fixed_partition_function("naive")` does the one-dimensional integral with `Δ = |x₁|`:

<<OUT 9.25>>

The naive result is exactly twice the true `Z` of Example 9.13. Every orbit is counted once from each side of the origin.

#### Counting the Copies

The insertion of 1 has to count all solutions. For an orbit with copies at `θ_i`,

    ∫dθ δ(G(x^θ)) = Σ_i 1/|∂G/∂θ(θ_i)|,    so    1/Δ = Σ_copies 1/|∂G/∂θ|.

In the model both copies have `|∂G/∂θ| = r`, so `1/Δ = 2/r` and the true determinant is `Δ = r/2 = |x₁|/2` on the slice. This is the module's `"copies"` mode. An alternative is to shrink the slice: keep only `x₁ > 0`, a region that contains exactly one copy of each orbit, called a *fundamental modular region*. Exercise 9.26 shows that it also gives `Z`.

**Example 9.26** (Counting the copies restores Z). With `Δ = |x₁|/2` the program recovers the closed form:

<<OUT 9.26>>

In this model every orbit has exactly two copies, so the naive answer is off by a constant factor, which cancels in every normalized expectation value `⟨O⟩ = Z_O/Z`. That is why the model is benign in this respect. The real Gribov problem is worse in two ways: the number of copies depends on the field, so no constant factor can fix it, and the copies do not all have the same sign of the determinant. §9.4.2 shows both, and the next topic shows why the sign matters.

#### The Signed Determinant

The ghost integral of §9.2.3 computes `det(δG/δα)`, not its absolute value. A Grassmann Gaussian has no way to take an absolute value: it returns the determinant with its sign. In perturbation theory the sign is fixed (the operator is close to `−∂²`, which is positive in Euclidean signature), so nothing is lost. Over a whole orbit it is lost: the module's `"signed"` mode uses `Δ = x₁`, what a ghost integral would give, and the two copies `x₁ = ±r` contribute with opposite signs.

The cancellation is not an accident of the straight line. On a closed orbit, any smooth gauge function `G(θ)` is periodic. Between two consecutive simple zeros it keeps one sign, so at successive zeros its slope alternates between up and down, and the number of up-crossings equals the number of down-crossings. The signed count `Σ_i sign G′(θ_i) = ∫dθ G′δ(G)` is therefore zero for every gauge condition, however many copies it has. A road around a lake crosses the shoreline as often going in as coming out.

**Example 9.27** (The signed determinant cancels the copies). The program evaluates the signed integral, then takes four gauge functions on the unit circle, finds their zeros, and computes the number of copies and the signed count in two ways: from the slopes at the zeros, and by integrating `|G′|δ(G)` and `G′δ(G)` with a smeared δ around each zero:

<<OUT 9.27>>

`Z` with the signed determinant is zero. The four gauge functions have 2, 2, 6 and 4 copies, and the signed count is zero for each. This is the finite-dimensional version of Neuberger's theorem: whatever gauge condition is used, a ghost integral over a compact orbit sums the copies with alternating signs and gets zero. On the lattice, where the gauge group is compact at every site, the BRST-gauge-fixed partition function, and with it every expectation value, becomes `0/0` (Neuberger 1987).

#### Exercises

**Exercise 9.26.** Restrict the gauge slice to `x₁ > 0` (one copy per orbit, a fundamental modular region) and show that `Δ = |x₁|` then gives `Z`.

<details><summary>Answer</summary>

`2π∫₀^∞ x₁ e^{−S(x₁)} dx₁` is the polar-coordinate form of `Z` with `r = x₁`: `2π∫₀^∞ r e^{−(r²−1)²} dr = (π^{3/2}/2)(1 + erf 1) = 5.13038121`. The program evaluates the integral and finds `5.13038121`.

</details>

**Exercise 9.27.** For the slice `G = x₂ − c`, show that a circle of radius `r` has two copies if `r > |c|` and none if `r < |c|`, with `|∂G/∂θ| = √(r² − c²)` at both copies.

<details><summary>Answer</summary>

On the circle `x₂ = r sin θ`, so `x₂ = c` has two solutions for `r > |c|` (at `x₁ = ±√(r² − c²)`) and none for `r < |c|`. Rotating changes `x₂` at the rate `∂x₂/∂θ = x₁`, so `|∂G/∂θ| = |x₁| = √(r² − c²)`. Example 9.30 integrates this slice.

</details>

**Exercise 9.28.** Show that `∫₀^{2π} G′(θ)δ(G(θ)) dθ = 0` for any smooth periodic `G` with simple zeros, by a substitution. What does the integral `∫|G′|δ(G)dθ` count?

<details><summary>Answer</summary>

Split the circle into intervals on which `G` is monotonic and substitute `u = G(θ)` on each: `∫G′δ(G)dθ = ∫δ(u)du` over the image of each interval, with the sign of the direction. Each crossing of `u = 0` contributes `+1` going up and `−1` going down, and a periodic function returns to its starting value, so the crossings cancel. With `|G′|` every crossing contributes `+1`: the integral counts the copies.

</details>

### 9.4.2 Gribov Copies in Gauge Theories

In a field theory the copies are not two per orbit but many, their number depends on the field, and their determinants have both signs. A one-dimensional lattice of compact U(1) links already shows all three features.

#### Copies on a Lattice Ring

Put a U(1) gauge field on a ring of `N` sites, as Chapter 12 does in four dimensions: each link `x → x + 1` carries an angle `θ_x`, the lattice version of `aA(x)`. A gauge transformation with angles `α_x` acts as `θ_x → θ_x + α_{x+1} − α_x`, and the only invariant is the *holonomy* `Φ = Σ_x θ_x mod 2π`, the lattice version of `∮A dx`. Two configurations with the same `Φ` lie on the same orbit. *Lattice Landau gauge* picks configurations that maximize

    F(α) = Σ_x cos θ_x^α

over the gauge transformations. Its stationary points satisfy `∂F/∂α_y = sin θ_y^α − sin θ_{y−1}^α = 0`, the lattice form of `∂·A = 0` with `sin θ` playing the role of `aA`. So all links have the same `sin θ_x`: each angle is either `β` or `π − β`, and the holonomy constraint fixes `β`. The Faddeev–Popov operator is minus the Hessian of `F`,

    M = Σ_x cos θ_x (e_{x+1} − e_x)(e_{x+1} − e_x)ᵀ,

a lattice Laplacian with link weights `cos θ_x`. It depends on the field, as `∂·D` does in Yang–Mills theory, because the lattice links are compact: the compact lattice U(1) behaves in this respect like a non-Abelian theory.

The copies with all angles equal have `Nβ = Φ + 2πk`, one for each integer `k` with `|β| < π/2`, and they are local maxima of `F`, the configurations a lattice gauge-fixing algorithm finds, with all weights `cos β > 0`. Their number is the number of `k` with `|Φ + 2πk| < Nπ/2`, about `N/2`. The copies with some angles at `π − β` have negative weights; they are saddles or minima. The chapter's program enumerates all of them with its own helper, `ring_copies`, and the program cross-checks the count by Newton's method from random gauges.

**Example 9.28** (Gribov copies of lattice Landau gauge on a ring). For `Φ = 0.5` and four ring sizes:

<<OUT 9.28>>

The number of solutions of the gauge condition grows combinatorially, 102 960 for 16 links, and the number of local maxima grows linearly with the volume. Brute-force root finding from 3000 random starts finds exactly the 6 and 12 enumerated solutions for `N = 3` and 4. And the number of maxima depends on the field: for `N = 3`, `Φ = 0.5` has one and `Φ = 3.0` has two. A field-dependent number of copies cannot be divided out by a constant, which is what makes the Gribov problem real.

#### Neuberger's Zero

Now sum the signs. `F` is a smooth function on the space of gauge transformations, which for the ring is a torus `T^{N−1}` (the angles `α_1 … α_{N−1}`, with `α_0 = 0` fixing the global rotation). A classical theorem of topology, Morse theory or the Poincaré–Hopf theorem, says that the stationary points of such a function, each counted with the sign of the determinant of its Hessian, add up to the *Euler characteristic* of the space. For a torus that is 0: every peak on a doughnut is balanced by passes. The sign of the Hessian is the sign of the Faddeev–Popov determinant (up to a fixed overall factor), and so

    Σ_copies sign det′M = χ(T^{N−1}) = 0.

That is exactly what the ghost integral computes. Neuberger (1987) gave the argument for lattice gauge theories with any compact group: the gauge group at each site is a compact manifold of Euler characteristic zero, and the BRST-gauge-fixed lattice partition function is a sum over copies weighted with signs that add to zero. Both the numerator and the denominator of every expectation value vanish: `0/0`.

**Example 9.29** (Neuberger's zero: the signed sum over copies). The program evaluates `det′M`, the product of the nonzero eigenvalues (the global zero mode removed), at every copy, checks it with the matrix-tree theorem `det′M = N Σ_x Π_{y≠x} w_y`, and adds the signs:

<<OUT 9.29>>

The absolute determinants add up to large positive numbers, but the signed sum is zero for every `N`. For `N = 3` the six copies are one maximum (`+`), three saddles (`−`) and two minima (`+`): `1 − 3 + 2 = 0`, the Euler characteristic of the two-torus. A ghost integral over the whole orbit cannot tell a peak from a pass, and the passes cancel the peaks.

#### Horizons, Missed Orbits and Singer's Theorem

Gribov proposed to restrict the integral to the *first Gribov region* `Ω`, the configurations in Landau gauge at which the Faddeev–Popov operator `−∂·D` is positive. Its boundary, where the lowest eigenvalue first reaches zero, is the *Gribov horizon*, seen in Example 9.18. Inside `Ω` the determinant is positive and the ghosts compute `|det|`. But `Ω` still contains copies; the region with exactly one copy per orbit, the fundamental modular region, is smaller and is not known explicitly. The obvious alternative, a cleverer gauge condition, runs into a theorem of Singer (1978): for a non-Abelian gauge theory on the four-sphere `S⁴` (compactified spacetime), no continuous gauge condition selects exactly one representative on every orbit. The space of orbits is topologically twisted, the way a Möbius strip cannot be combed into a cylinder, so any continuous slice either crosses some orbits several times or misses some altogether.

The SO(2) model cannot exhibit Singer's obstruction (its orbit space is a half-line, which has no twist), but it shows the second failure mode: a slice that misses orbits. With `G = x₂ − c` (Exercise 9.27) the circles with `r < |c|` never meet the slice, and the Faddeev–Popov integral loses them. Integrating over the slice with `Δ = |x₁|/2` gives, with `u = r²`, `π∫_{c²}^∞ e^{−(u−1)²}du = (π^{3/2}/2)(1 + erf(1 − c²))`.

**Example 9.30** (A slice that misses orbits). For `c = 0.5`:

<<OUT 9.30>>

The slice result is smaller than `Z` by exactly the weight of the missed orbits, `2π∫₀^{0.5} r e^{−S} dr = 0.36624330`. Copies overcount; missed orbits undercount; Singer's theorem says that a non-Abelian gauge condition on `S⁴` that is continuous must do one or the other somewhere.

Where are the copies? A rough estimate is that they appear when the field is large enough for `g|A|` to compete with the smallest momenta in the box, which is Example 9.18 with the lowest nonzero momentum `k_min = 2π/L` of a periodic box of side `L`. For a constant SU(2) field `A` along one direction, the lowest eigenvalue `k_min² − gk_min A` crosses zero at `gA = k_min`.

**Example 9.31** (The Gribov horizon comes closer in a larger box). The program finds the crossing by root finding for four box sizes, and evaluates the holonomy of the field at the horizon:

<<OUT 9.31>>

The horizon distance falls like `1/L`: in infinite volume, configurations arbitrarily close to `A = 0` in this direction reach the horizon, because the infrared modes have arbitrarily small `k²`. This particular field has zero field strength (only one component), and at the horizon its adjoint holonomy is the identity. It is therefore a gauge transformation of `A = 0` by `U = exp(i(2πx/L)n̂·T)`, which is periodic on the adjoint fields of pure Yang–Mills theory although it is `−1` in the fundamental. The vacuum has a Gribov copy at the horizon. Strong coupling, large volumes and the infrared are where the Faddeev–Popov recipe becomes ill-defined, and they are exactly where QCD confines.

What survives? Perturbation theory, which lives near `A = 0` and in which every copy is far away, is unaffected: the Feynman rules of this chapter, the β function of [Chapter 10](10-asymptotic-freedom.md) and the precision tests of QCD stand. Non-perturbatively there are two routes. One is to restrict the integral to the Gribov region, the program begun by Gribov and continued by Zwanziger, which modifies the infrared behaviour of the gluon and ghost propagators. The other is to avoid gauge fixing altogether. On a lattice the gauge group at each site is compact, its volume is finite, and the integral over gauge orbits is harmless: gauge-invariant quantities are computed with no gauge fixing at all, which is the lattice gauge theory of Chapter 12.

#### Exercises

**Exercise 9.29.** For `N = 32` links and `Φ = 0.5`, how many local maxima does lattice Landau gauge have? Compare the Faddeev–Popov determinants of the two maxima with the smallest `|β|`.

<details><summary>Answer</summary>

The `k` with `|0.5 + 2πk| < 16π` are `k = −8, …, 7`: 16 maxima, as the program confirms. With equal weights `w = cos β` the matrix-tree theorem gives `det′M = N² cos^{N−1}β`. For `k = 0`, `β = 0.5/32 = 0.0156`, and `cos^{31}β ≈ 0.996`; for `k = −1`, `β = (0.5 − 2π)/32 = −0.181`, and `cos^{31}β ≈ 0.601`. The copies carry different weights, so even restricting to maxima does not reduce to a constant factor.

</details>

**Exercise 9.30.** At which `A` does the horizon of Example 9.31 lie for `L = 100`? Explain in one sentence why the infinite-volume limit is the dangerous one.

<details><summary>Answer</summary>

`gA = 2π/100 = 0.062832`. The smallest nonzero momentum `2π/L` goes to zero with growing `L`, so ever weaker fields bring the lowest Faddeev–Popov eigenvalue to zero.

</details>

**Exercise 9.31.** The six copies of the `N = 3` ring are one maximum, three saddles and two minima. Explain the count `1 − 3 + 2 = 0` with a picture of a function on a doughnut, and say why the global maximum alone would not be a valid gauge fixing for a ghost-based (BRST) formulation.

<details><summary>Answer</summary>

A smooth function on a torus, such as the height of a doughnut standing on its edge, has a top, a bottom and two passes (one around each hole); a generic deformation adds maxima, minima and saddles in pairs that keep `max − saddles + min = 0`. Here `1 − 3 + 2 = 0`. Selecting only the global maximum is a non-local rule, not a condition `G = 0` with a local Faddeev–Popov operator. It cannot be written as `s(Ψ)`, so the BRST machinery of Sub chapter 9.3 does not apply to it, although it is perfectly usable for gauge-fixed lattice measurements.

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
