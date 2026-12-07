
## 5.2 Wick's Theorem

The Gell-Mann–Low formula reduces every correlator to vacuum expectation values like `⟨0|T φ_I(x₁)…φ_I(x_k)|0⟩`, with `k` growing by four at each order in `λ`. Wick's theorem evaluates them all with one rule: pair the fields up in every possible way, and replace each pair by a propagator. This sub chapter states the theorem, proves it, and counts the pairings. From here on all fields are interaction-picture fields, and the subscript `I` is dropped.

### 5.2.1 Normal Ordering and Contractions

The theorem compares two ways of ordering operators: by time, which is what the physics asks for, and by creation and annihilation parts, which is what makes vacuum expectation values trivial. This section defines the second ordering and computes the difference for two fields.

#### Creation and Annihilation Parts

Split the free field into the part that annihilates and the part that creates:

    φ(x) = φ⁺(x) + φ⁻(x),
    φ⁺(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} a_p e^{−ip·x},     φ⁻(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} a_p† e^{ip·x}.

The superscripts follow the frequencies: `φ⁺` carries the positive-frequency factor `e^{−iE_pt}`, and `φ⁻` the negative one. They satisfy `φ⁺|0⟩ = 0` and `⟨0|φ⁻ = 0`. A product of fields is *normal ordered*, written `N{…}` or `:…:`, when every `φ⁻` stands to the left of every `φ⁺`. For example

    N{φ(x)φ(y)} = φ⁺(x)φ⁺(y) + φ⁻(x)φ⁺(y) + φ⁻(y)φ⁺(x) + φ⁻(x)φ⁻(y).

The third term is the one that was rearranged: in the plain product it reads `φ⁺(x)φ⁻(y)`. Since the creation parts commute among themselves, as do the annihilation parts, the order within each group does not matter. The vacuum expectation value of any normal-ordered product is zero: every term has either a `φ⁺` on the far right, which kills `|0⟩`, or a `φ⁻` on the far left, which kills `⟨0|`. The only exception is the product of no fields, the number 1.

Normal ordering appeared in Chapter 3, where it removed the infinite zero-point energy from `H₀`. Here it plays the same role for any operator: it sets the zero of the scale. A bathroom scale reads zero with nobody on it because someone adjusted it so; `:𝒪:` is `𝒪` adjusted to read zero in the vacuum. What is subtracted is a c-number, and the difference is exactly what Wick's theorem computes.

**Example 5.7** (Normal ordering sets the zero). For one mode, `φ⁺ = a/√(2ω)` and `φ⁻ = a†/√(2ω)` at `t = 0`. The program builds `:x²:` and `:x⁴:` by writing every `a†` to the left of every `a` and checks the equal-time identity

    x⁴ = :x⁴: + 6 G(0) :x²: + 3 G(0)²,     G(0) = ⟨0|x²|0⟩ = 1/(2ω),

as matrices in 30 number states:

```text
--- Example 5.7: Normal ordering sets the zero
omega = 1: <0|x^2|0> = 0.5000   <0|:x^2:|0> = 0.0000
           <0|x^4|0> = 0.7500   <0|:x^4:|0> = 0.0000
x^4 = :x^4: + 6 G(0) :x^2: + 3 G(0)^2, G(0) = 1/(2 omega): max deviation 4.5e-13
```

The identity is the equal-time Wick theorem for four fields. The `6` counts the ways to choose one pair out of four fields, `(4 choose 2)`, and the `3` counts the ways to split four fields into two pairs. Its vacuum expectation value is `⟨0|x⁴|0⟩ = 3G(0)² = 3/(4ω²) = 0.75`, the first-order energy coefficient of the quantum mechanics book, §11.2.1. In a field theory, the same identity holds with `G(0)` replaced by `⟨0|φ(x)²|0⟩ = ∫d³p/((2π)³2E_p)`, which diverges quadratically at large momentum. That is why the interaction is often written normal ordered, `(λ/4!):φ⁴:`, which discards the self-contractions at a vertex; [§5.3.1](#531-from-contractions-to-pictures) shows what they are as diagrams.

#### The Contraction of Two Fields

Take `x⁰ > y⁰`. Then `T{φ(x)φ(y)} = φ(x)φ(y)`, and expanding both fields into their parts, three of the four terms are already normal ordered. The fourth, `φ⁺(x)φ⁻(y)`, is not; move it into order at the cost of a commutator:

    φ⁺(x)φ⁻(y) = φ⁻(y)φ⁺(x) + [φ⁺(x), φ⁻(y)].

The commutator is a c-number, because `[a_p, a_q†] = (2π)³δ³(p − q)`:

    [φ⁺(x), φ⁻(y)] = ∫ d³p/((2π)³ 2E_p) e^{−ip·(x−y)} = D(x − y),

the two-point function of Chapter 4. For `y⁰ > x⁰` the roles swap and the commutator is `D(y − x)`. So

    T{φ(x)φ(y)} = N{φ(x)φ(y)} + D_F(x − y),     D_F(x − y) = θ(x⁰ − y⁰)D(x − y) + θ(y⁰ − x⁰)D(y − x).

`D_F` is the Feynman propagator, which Chapter 4 showed equals

    D_F(x − y) = ∫ d⁴p/(2π)⁴ i e^{−ip·(x−y)} / (p² − m² + iε).

The c-number that time ordering adds to normal ordering is called the *contraction* of the two fields, and it is the Feynman propagator. Taking the vacuum expectation value kills the normal-ordered term and leaves `⟨0|T φ(x)φ(y)|0⟩ = D_F(x − y)`, the result of Chapter 4 obtained a second way.

**Example 5.8** (The contraction is the Feynman propagator). For one mode the Feynman propagator is `G_F(t) = e^{−iω|t|}/(2ω)`, the `k₀` integral of `i/(k₀² − ω² + iε)`. The program computes `⟨0|T x(t)x(0)|0⟩` with Fock-space matrices, compares it with the closed form, and evaluates the `k₀` integral numerically with the module's `mode_propagator_numeric` at `ε = 10⁻³`:

```text
--- Example 5.8: The contraction is the Feynman propagator
  t      <0|T x(t) x(0)|0> (matrices)   e^{-i|t|}/2              k0 integral, eps = 1e-3
  -2.5   -0.400572 -0.299236i   -0.400572 -0.299236i   -0.399922 -0.299062i
  -0.4   +0.460530 -0.194709i   +0.460530 -0.194709i   +0.460536 -0.194440i
  +0.0   +0.500000 +0.000000i   +0.500000 +0.000000i   +0.500000 +0.000250i
  +1.0   +0.270151 -0.420735i   +0.270151 -0.420735i   +0.270226 -0.420390i
  +3.0   -0.494996 -0.070560i   -0.494996 -0.070560i   -0.494219 -0.070701i
```

The time-ordered product of operators and the contour integral are the same function, for either sign of `t`. The numerical integral differs at the level of `10⁻³` because `ε` is finite: the poles sit at `±ω′` with `ω′ = √(ω² − iε)`, and the program checks that the numerical values agree with the finite-`ε` closed form `e^{−iω′|t|}/(2ω′)` of the module's `mode_propagator` to `10⁻⁹`. (The quadrature fails at `ε = 10⁻⁴` and below, where the integrand peaks too sharply at the poles; the matrices have no such limit.)

#### Exercises

**Exercise 5.10.** Write `:x²:` in terms of `a` and `a†`, and verify `x² = :x²: + G(0)` for one mode.

<details><summary>Answer</summary>

`x² = (a + a†)²/(2ω) = (a² + aa† + a†a + a†²)/(2ω)`. Normal ordering replaces `aa†` by `a†a`, so `:x²: = (a² + 2a†a + a†²)/(2ω)`, and `x² − :x²: = [a, a†]/(2ω) = 1/(2ω) = G(0)`.

</details>

**Exercise 5.11.** Wick's theorem for four fields writes `T{φ₁φ₂φ₃φ₄}` as `N{…}` of a sum of terms with zero, one and two contractions. How many terms are there of each kind?

<details><summary>Answer</summary>

One term with no contraction, `(4 choose 2) = 6` with one contraction (the two uncontracted fields stay normal ordered), and 3 with two contractions: 10 in all. Only the last 3 survive in the vacuum.

</details>

### 5.2.2 The Theorem and Its Proof

With two fields done, the general statement is a guess that turns out true: time ordering equals normal ordering plus every possible set of contractions. This section states it, checks it on four and six fields, and proves it by induction.

#### Four Fields by Hand

Wick's theorem (Wick 1950) states that

    T{φ(x₁)φ(x₂)…φ(x_k)} = N{φ(x₁)φ(x₂)…φ(x_k) + all ways of contracting pairs},

where "all ways" means every set of disjoint pairs, from none at all up to a complete pairing, each contracted pair replaced by its `D_F` and the remaining fields left inside `N{…}`. Take the vacuum expectation value: every term with a field left over vanishes, and only *full contractions* survive. For four fields, writing `D_ij = D_F(x_i − x_j)`,

    ⟨0|T φ₁φ₂φ₃φ₄|0⟩ = D₁₂D₃₄ + D₁₃D₂₄ + D₁₄D₂₃.

An odd number of fields has no full contraction, so its expectation value is zero, as `φ → −φ` symmetry of the free theory demands.

**Example 5.9** (Four fields: three pairings). The program computes `⟨0|T x(t₁)x(t₂)x(t₃)x(t₄)|0⟩` for one mode at four times by multiplying the matrices in time order, and compares it with the three pairings of one-mode propagators:

```text
--- Example 5.9: Four fields: three pairings
times [0.3, -1.1, 2.0, 0.7]
  <0|T x x x x|0> by matrices: -0.6942463791 +0.0685466438i
  pairing (12)(34): -0.2260180355 -0.1068449701i
  pairing (13)(24): -0.2341141718 +0.0876958069i
  pairing (14)(23): -0.2341141718 +0.0876958069i
  sum of the three:       -0.6942463791 +0.0685466438i
```

The sum of the pairings reproduces the operator calculation to all digits, and the program also checks that three fields give zero. Two of the pairings are equal here by an accident of the chosen times. For one mode, a product of two propagators is `e^{−iω(|Δt| + |Δt′|)}/(2ω)²`, which depends only on the total time spanned by the two pairs: `1.7 + 1.8 = 0.4 + 3.1 = 3.5` for the pairings `(13)(24)` and `(14)(23)`. In a field theory with many modes and spatial separations no such coincidence would occur.

The three terms have a simple reading. A quantum is created at the earliest point and absorbed at a later one, and each pairing says which point is connected to which. The vacuum expectation value sums the amplitudes of all ways that two free quanta could have been passed between the four points. Free quanta do not interact, so the total is a sum of products of independent single-quantum amplitudes.

#### The Proof by Induction

The theorem holds for two fields. Assume it for `k − 1` fields and add one more. Label the fields so that `x₁` has the latest time; then

    T{φ₁φ₂…φ_k} = φ₁ T{φ₂…φ_k} = (φ₁⁺ + φ₁⁻) N{φ₂…φ_k + all contractions among 2…k},

using the induction hypothesis. The creation part `φ₁⁻` may stand at the far left of any normal-ordered product, so `φ₁⁻N{…} = N{φ₁⁻…}` with nothing to do. The annihilation part `φ₁⁺` must be moved to the right, through each uncontracted field `φ_j` that remains in `N{…}`. Passing through a `φ_j⁺` costs nothing, since the annihilation parts commute. Passing through a `φ_j⁻` leaves behind the c-number `[φ₁⁺, φ_j⁻] = D(x₁ − x_j)`, which equals `D_F(x₁ − x_j)` because `x₁` is the latest time. So

    φ₁⁺ N{φ₂…φ_k} = N{φ₁⁺φ₂…φ_k} + Σ_j D_F(x₁ − x_j) N{φ₂…φ̂_j…φ_k},

where the hat marks the removed field. Adding the `φ₁⁻` term restores `N{φ₁φ₂…φ_k}`, and the sum over `j` adds every contraction of `φ₁` with another field. Applied to every term of the hypothesis, this produces every set of contractions of the `k` fields exactly once: those in which `φ₁` stays uncontracted, and those in which it is paired with each possible `φ_j`. That is the theorem for `k` fields.

The proof also shows what the theorem is: bookkeeping of commutators. Every contraction is a commutator left behind when an annihilation operator is moved to where it can act on the vacuum. For fermions, which anticommute, each exchange costs a sign, and Chapter 7 adds the signs.

**Example 5.10** (Wick's theorem as an operator identity). The vacuum expectation value tests only the full contractions. The program tests the theorem more stringently. For six fields it compares the matrix product with the sum over all 15 pairings. For four fields it computes `⟨2|T x₁x₂x₃x₄|0⟩`, the amplitude for the time-ordered product to create two quanta, where only the terms with exactly one contraction contribute: `⟨2|:x_kx_l:|0⟩ = √2 e^{iω(t_k + t_l)}/(2ω)` for the two uncontracted fields.

```text
--- Example 5.10: Wick's theorem as an operator identity
six fields: 15 pairings; matrices -0.4469369586 +1.0137805604i, Wick sum -0.4469369586 +1.0137805604i
<2|T x x x x|0>: matrices +0.1796495424 -0.2358974822i, six single-contraction terms +0.1796495424 -0.2358974822i
```

Both agree to all digits. The second line confirms that the partly contracted terms of the theorem are correct operators, not only that their vacuum expectation values vanish. Such terms matter when the external states are not the vacuum, which is the case in scattering (Chapter 6).

#### Exercises

**Exercise 5.12.** Show that `⟨0|T φ₁φ₂φ₃|0⟩ = 0` both from Wick's theorem and from a symmetry of the free theory.

<details><summary>Answer</summary>

Three fields cannot be fully paired, so every term of the theorem keeps at least one field inside `N{…}`, and its vacuum expectation value is zero. Alternatively, the free theory is invariant under `φ → −φ`, implemented by a unitary `P` with `P|0⟩ = |0⟩`, under which the product of three fields changes sign.

</details>

**Exercise 5.13.** Let the four times of Example 5.9 all coincide. What does the three-pairing formula give for one mode, and which earlier result does it reproduce?

<details><summary>Answer</summary>

Every propagator becomes `G(0) = 1/(2ω)`, so the sum is `3G(0)² = 3/(4ω²)`, which is `⟨0|x⁴|0⟩ = 0.75` of Example 5.7. At equal times `T` does nothing, and the time-ordered product is the ordinary power.

</details>

**Exercise 5.14.** In the proof, why must `x₁` be the *latest* time? What would go wrong with the earliest?

<details><summary>Answer</summary>

Only then is `T{φ₁…} = φ₁T{…}`, so that `φ₁` can be split off at the left, and only then does `[φ₁⁺, φ_j⁻] = D(x₁ − x_j)` equal `D_F(x₁ − x_j)`. With the earliest time one runs the same argument from the right, moving `φ₁⁻` to the left through the other fields; the commutators `[φ_j⁺, φ₁⁻] = D(x_j − x₁)` are again `D_F`. A field with an intermediate time can be split off at neither end.

</details>

### 5.2.3 Counting Contractions

Wick's theorem replaces an operator problem by a counting problem. This section counts the full contractions, which grow factorially, and shows that the theorem is at heart a fact about Gaussian integrals.

#### Perfect Matchings

A full contraction of `2j` fields is a *perfect matching*: a way to split `2j` objects into `j` unordered pairs. Count them by choosing a partner for the first field (`2j − 1` choices), then for the first field not yet paired (`2j − 3` choices), and so on:

    (2j − 1)(2j − 3)…3·1 = (2j − 1)!!.

The correlator `⟨0|T φ(x₁)…φ(x_E)(φ⁴)ⁿ|0⟩` of `E` external fields at order `n` contains `4n + E` fields, and so `(4n + E − 1)!!` full contractions.

**Example 5.11** (Counting the contractions). The module's `phi4_wick_diagrams(n, E)` enumerates every full contraction and groups them into diagrams. The program prints its total count, the double factorial, and the number of distinct diagrams, and it also enumerates the 945 matchings of 10 objects with its own recursion:

```text
--- Example 5.11: Counting the contractions
  n   E   contractions   (4n + E - 1)!!   diagrams
  1   0              3                3          1
  1   2             15               15          2
  1   4            105              105         10
  2   0            105              105          3
  2   2            945              945          7
  3   0          10395            10395          7
  2   4          10395            10395         44
```

The contractions grow factorially, but the diagrams grow far more slowly: 10395 contractions of the three-vertex vacuum fall into 7 diagrams. Many contractions give the same value, because they differ only by which of the identical fields at a vertex is used, or by how the identical vertices are labelled. Grouping them is the job of the Feynman diagram, and counting the size of each group is the job of the symmetry factor ([§5.3.2](#532-symmetry-factors)). Doing the count by brute force, as the module does, becomes impractical above about `4n + E = 14`; doing it by drawing pictures does not.

#### Gaussian Moments: Wick's Theorem on One Point

Shrink spacetime to a single point. A field is then one real variable `x`, the free "path integral" is the Gaussian weight `e^{−x²/2}/√(2π)`, and the propagator is the variance `⟨x²⟩₀ = 1`. The Gaussian moments are

    ⟨x^{2j}⟩₀ = ∫dx x^{2j} e^{−x²/2}/√(2π) = (2j − 1)!!,

which follows by integrating by parts: `∫x^{2j−1}·x e^{−x²/2} = (2j − 1)∫x^{2j−2}e^{−x²/2}`, so `⟨x^{2j}⟩₀ = (2j − 1)⟨x^{2j−2}⟩₀`. That recursion is exactly the count of matchings: the first `x` picks one of the `2j − 1` others as its partner, and the integration by parts "contracts" it. Wick's theorem says that the free field is a Gaussian random variable, an infinite-dimensional one, whose higher moments are all determined by its covariance, the propagator. A second course in quantum field theory derives the theorem in exactly this form from the path integral.

**Example 5.12** (Gaussian moments are Wick's theorem on one point). The program computes the moments by quadrature:

```text
--- Example 5.12: Gaussian moments are Wick's theorem on one point
  2j   <x^2j>_0 (quadrature)   (2j - 1)!!
   2               1.00000000            1
   4               3.00000000            3
   6              15.00000000           15
   8             105.00000000          105
  10             945.00000000          945
  12           10395.00000000        10395
```

The moments are the matching counts of Example 5.11. In zero dimensions every propagator equals 1 and there are no positions to integrate over, so the value of a correlator *is* its number of contractions, and Sub chapter 5.4 uses this to count diagrams exactly.

#### Exercises

**Exercise 5.15.** How many Wick contractions contribute to the four-point function `⟨φ₁φ₂φ₃φ₄⟩` at order `λ²`? Which Gaussian moment equals this number?

<details><summary>Answer</summary>

`4·2 + 4 = 12` fields, so `(12 − 1)!! = 11!! = 10395`. It is `⟨x¹²⟩₀ = 10395`, as Example 5.12 shows, and also the count for the three-vertex vacuum in Example 5.11: any `12` fields have the same number of matchings.

</details>

**Exercise 5.16.** How many perfect matchings do 20 fields have? Estimate how long a computer that checks `10⁹` matchings per second would need to enumerate the contractions of the four-point function at order `λ⁴`.

<details><summary>Answer</summary>

`19!! = 654 729 075`. At order `λ⁴` there are `4·4 + 4 = 20` fields, so enumeration takes about 0.65 s at that rate, before any grouping. At order `λ⁶`, `27!! ≈ 2.1×10¹⁴`, it takes days. Grouping by pictures sidesteps the enumeration.

</details>

**Exercise 5.17.** Show that the odd moments `⟨x^{2j+1}⟩₀` vanish and that `⟨x^{2j}⟩₀ = (2j)!/(2ʲ j!)`.

<details><summary>Answer</summary>

The integrand of an odd moment is odd. For the even ones, `(2j − 1)!! = (2j)!/((2j)(2j − 2)…2) = (2j)!/(2ʲj!)`.

</details>
