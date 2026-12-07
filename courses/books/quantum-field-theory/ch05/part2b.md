
## 5.2 Wick's Theorem

The Gell-Mann–Low formula reduces every correlator to vacuum expectation values `⟨0|T φ_I(x₁)…φ_I(x_k)|0⟩`, with four more fields at each order in `λ`. Wick's theorem evaluates them all with one rule: pair the fields in every possible way and replace each pair by a propagator. From here on all fields are interaction-picture fields, and the subscript `I` is dropped.

### 5.2.1 Normal Ordering and Contractions

The theorem compares two orderings of operators: by time, which the physics asks for, and by creation and annihilation parts, which makes vacuum expectation values trivial. This section defines the second and computes the difference for two fields.

#### Creation and Annihilation Parts

Split the free field into its annihilation and creation parts:

    φ⁺(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} a_p e^{−ip·x},     φ⁻(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} a_p† e^{ip·x},

so that `φ = φ⁺ + φ⁻`, `φ⁺|0⟩ = 0` and `⟨0|φ⁻ = 0`. The superscripts follow the frequency: `φ⁺` carries `e^{−iE_pt}`. A product is *normal ordered*, written `N{…}` or `:…:`, when every `φ⁻` stands left of every `φ⁺`. The vacuum expectation value of any normal-ordered product of fields is zero: each term has a `φ⁺` on the far right or a `φ⁻` on the far left.

Normal ordering removed the infinite zero-point energy from `H₀` in [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering). It does the same for any operator: it sets the zero of the scale. A bathroom scale reads zero with nobody on it because someone adjusted it; `:𝒪:` is `𝒪` adjusted to read zero in the vacuum. What is subtracted is built from c-number contractions, and Wick's theorem computes it.

**Example 5.7** (Normal ordering sets the zero). For one mode at `t = 0`, `φ⁺ = a/√(2ω)` and `φ⁻ = a†/√(2ω)`. The program builds `:x²:` and `:x⁴:` by writing every `a†` left of every `a`, and checks the equal-time identity `x⁴ = :x⁴: + 6G(0):x²: + 3G(0)²`, with `G(0) = ⟨0|x²|0⟩ = 1/(2ω)`, as matrices:

```text
--- Example 5.7: Normal ordering sets the zero
```

The `6` counts the ways to choose one pair out of four fields, and the `3` the ways to split four fields into two pairs. The vacuum value `3G(0)² = 0.75` is the first-order energy coefficient of the quantum mechanics book, §11.2.1. In field theory `G(0)` becomes `⟨0|φ(x)²|0⟩ = ∫d³p/((2π)³2E_p)`, which diverges quadratically. That is why the interaction is often written `(λ/4!):φ⁴:`, which discards the self-contractions at a vertex, the loops of [§5.3.1](#531-from-contractions-to-pictures).

#### The Contraction of Two Fields

Take `x⁰ > y⁰`, so that `T{φ(x)φ(y)} = φ(x)φ(y)`. Of its four terms, only `φ⁺(x)φ⁻(y)` is out of normal order. Reordering it costs a commutator,

    φ⁺(x)φ⁻(y) = φ⁻(y)φ⁺(x) + [φ⁺(x), φ⁻(y)],     [φ⁺(x), φ⁻(y)] = ∫ d³p/((2π)³ 2E_p) e^{−ip·(x−y)} = D(x − y),

a c-number by `[a_p, a_q†] = (2π)³δ³(p − q)`, and the two-point function of [§4.1.1](04-propagators.md#411-from-the-mode-expansion-to-dx--y). For `y⁰ > x⁰` the roles swap. So

    T{φ(x)φ(y)} = N{φ(x)φ(y)} + D_F(x − y),     D_F(x − y) = θ(x⁰ − y⁰)D(x − y) + θ(y⁰ − x⁰)D(y − x),

and [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced) showed that `D_F(x − y) = ∫d⁴p/(2π)⁴ i e^{−ip·(x−y)}/(p² − m² + iε)`. The c-number that time ordering adds to normal ordering is the *contraction* of the two fields, and it is the Feynman propagator. In the vacuum the normal-ordered part vanishes, and `⟨0|Tφ(x)φ(y)|0⟩ = D_F(x − y)` follows a second way.

**Example 5.8** (The contraction is the Feynman propagator). The program computes `⟨0|T x(t)x(0)|0⟩` with Fock-space matrices, compares it with `e^{−iω|t|}/(2ω)`, and evaluates the `k₀` integral of `i/(k₀² − ω² + iε)` numerically with the module's `mode_propagator_numeric` at `ε = 10⁻³`:

```text
--- Example 5.8: The contraction is the Feynman propagator
```

The time-ordered operator product and the contour integral are one function, for both signs of `t`. The numerical integral differs at the `10⁻³` level because `ε` is finite: the poles sit at `±√(ω² − iε)`, and the program checks the numerical values against the finite-`ε` closed form of `mode_propagator` to `10⁻⁹`. (The quadrature fails at `ε = 10⁻⁴` and below, where the integrand peaks too sharply; the matrices have no such limit.)

#### Exercises

**Exercise 5.7.** Write `:x²:` in terms of `a` and `a†`, and verify `x² = :x²: + G(0)` for one mode.

<details><summary>Answer</summary>

`x² = (a² + aa† + a†a + a†²)/(2ω)`. Normal ordering replaces `aa†` by `a†a`, so `:x²: = (a² + 2a†a + a†²)/(2ω)` and `x² − :x²: = [a, a†]/(2ω) = 1/(2ω)`.

</details>

**Exercise 5.8.** Wick's theorem writes `T{φ₁φ₂φ₃φ₄}` as `N{…}` of terms with zero, one and two contractions. How many of each are there?

<details><summary>Answer</summary>

One with none, `(4 choose 2) = 6` with one (the other two fields stay normal ordered), and 3 with two: 10 in all. Only the last 3 survive in the vacuum.

</details>

### 5.2.2 The Theorem and Its Proof

With two fields done, the general statement is: time ordering equals normal ordering plus every possible set of contractions. This section checks it on four and six fields and proves it by induction.

#### Four Fields by Hand

Wick's theorem (Wick 1950) states that

    T{φ(x₁)φ(x₂)…φ(x_k)} = N{φ(x₁)φ(x₂)…φ(x_k) + all ways of contracting pairs},

where every set of disjoint pairs, from none to a complete pairing, is included, each contracted pair replaced by its `D_F`. In the vacuum only *full contractions* survive. For four fields, with `D_ij = D_F(x_i − x_j)`,

    ⟨0|T φ₁φ₂φ₃φ₄|0⟩ = D₁₂D₃₄ + D₁₃D₂₄ + D₁₄D₂₃,

and an odd number of fields gives zero. Each term is the amplitude for two free quanta to be passed between the four points, a product because free quanta ignore each other.

**Example 5.9** (Four fields: three pairings). The program multiplies the one-mode matrices in time order at four times and compares with the three pairings:

```text
--- Example 5.9: Four fields: three pairings
```

The pairings reproduce the operator calculation to all digits, and three fields give zero. Two pairings coincide by an accident of the times: for one mode a product of two propagators depends only on the total time spanned, here `1.7 + 1.8 = 0.4 + 3.1`.

#### The Proof by Induction

Assume the theorem for `k − 1` fields, and label the `k` fields so that `x₁` is the latest. Then

    T{φ₁φ₂…φ_k} = φ₁ T{φ₂…φ_k} = (φ₁⁺ + φ₁⁻) N{φ₂…φ_k + all contractions among 2…k}.

The creation part `φ₁⁻` can stand at the far left of a normal-ordered product as it is. The annihilation part `φ₁⁺` must be moved right through each uncontracted field. Through a `φ_j⁺` it moves freely; through a `φ_j⁻` it leaves behind `[φ₁⁺, φ_j⁻] = D(x₁ − x_j)`, which is `D_F(x₁ − x_j)` because `x₁` is the latest. So

    φ₁⁺ N{φ₂…φ_k} = N{φ₁⁺φ₂…φ_k} + Σ_j D_F(x₁ − x_j) N{φ₂…φ̂_j…φ_k},

with the hat marking the removed field. Adding back `φ₁⁻` restores `N{φ₁φ₂…φ_k}`, and the sum adds every contraction of `φ₁` with another field. Applied to every term of the hypothesis, this produces each set of contractions of the `k` fields exactly once. The theorem is bookkeeping of commutators. For fermions each exchange also costs a sign ([§7.4.1](07-dirac-field.md#741-mode-expansion-and-the-sign-problem)).

**Example 5.10** (Wick's theorem as an operator identity). Vacuum values test only full contractions. For six fields the program compares the matrix product with all 15 pairings. For four fields it computes `⟨2|T x₁x₂x₃x₄|0⟩`, to which only the single-contraction terms contribute, each with `⟨2|:x_kx_l:|0⟩ = √2e^{iω(t_k + t_l)}/(2ω)`:

```text
--- Example 5.10: Wick's theorem as an operator identity
```

Both agree to all digits. The partly contracted terms are correct operators, not just terms with zero vacuum value; they matter when the external states are not the vacuum, as in scattering ([§6.2.2](06-scattering.md#622-the-reduction-formula)).

#### Exercises

**Exercise 5.9.** Show that `⟨0|T φ₁φ₂φ₃|0⟩ = 0` from Wick's theorem and from a symmetry of the free theory.

<details><summary>Answer</summary>

Three fields cannot be fully paired, so every term keeps a field inside `N{…}` and has zero vacuum value. Alternatively, the free theory is invariant under `φ → −φ`, implemented by a unitary that leaves `|0⟩` alone and flips the sign of the product of three fields.

</details>

**Exercise 5.10.** In the proof, why must `x₁` be the *latest* time? Could one use the earliest?

<details><summary>Answer</summary>

Only then is `T{φ₁…} = φ₁T{…}`, and only then does `[φ₁⁺, φ_j⁻] = D(x₁ − x_j)` equal `D_F(x₁ − x_j)`. With the earliest time, `φ₁` stands at the right; one moves `φ₁⁻` leftward instead, and the commutators `[φ_j⁺, φ₁⁻] = D(x_j − x₁)` are again `D_F`. A field with an intermediate time can be split off at neither end.

</details>

### 5.2.3 Counting Contractions

Wick's theorem replaces an operator problem by a counting problem. This section counts the full contractions and shows that the theorem is at heart a fact about Gaussian integrals.

#### Perfect Matchings

A full contraction of `2j` fields is a *perfect matching*, a split of `2j` objects into `j` unordered pairs. The first field has `2j − 1` possible partners, the first unpaired field after that `2j − 3`, and so on, so there are `(2j − 1)!!` matchings. The correlator `⟨0|T φ(x₁)…φ(x_E)(φ⁴)ⁿ|0⟩` contains `4n + E` fields and so `(4n + E − 1)!!` full contractions.

**Example 5.11** (Counting the contractions). The module's `phi4_wick_diagrams(n, E)` enumerates every full contraction and groups them into diagrams. The program prints the total count, the double factorial and the number of diagrams, and enumerates the 945 matchings of 10 objects with its own recursion:

```text
--- Example 5.11: Counting the contractions
```

The contractions grow factorially; the diagrams grow far more slowly. The 10395 contractions of the three-vertex vacuum fall into 7 diagrams, because contractions that differ only in which of the identical fields at a vertex is used, or in how the vertices are labelled, give the same value. Grouping them is the job of the Feynman diagram; counting each group is the job of the symmetry factor ([§5.3.2](#532-symmetry-factors)).

#### Gaussian Moments: Wick's Theorem on One Point

Shrink spacetime to a point. The field is one real variable `x`, the free weight is the Gaussian `e^{−x²/2}/√(2π)`, and the propagator is the variance `⟨x²⟩₀ = 1`. Integration by parts, `∫x^{2j−1}·xe^{−x²/2}dx = (2j − 1)∫x^{2j−2}e^{−x²/2}dx`, gives

    ⟨x^{2j}⟩₀ = (2j − 1)⟨x^{2j−2}⟩₀ = (2j − 1)!!.

The recursion is the count of matchings: the first `x` picks one of the `2j − 1` others as partner, and the integration by parts contracts them. Wick's theorem says that a free field is a Gaussian random variable, an infinite-dimensional one, whose moments are all fixed by its covariance, the propagator.

**Example 5.12** (Gaussian moments are Wick's theorem on one point). The program computes the moments by quadrature:

```text
--- Example 5.12: Gaussian moments are Wick's theorem on one point
```

The moments are the matching counts of Example 5.11. In zero dimensions every propagator is 1 and nothing is integrated, so a correlator *is* its number of contractions; [§5.4.1](#541-a-field-theory-on-a-point) uses this to count diagrams exactly.

#### Exercises

**Exercise 5.11.** How many Wick contractions contribute to the four-point function at order `λ²`? Which Gaussian moment equals this number?

<details><summary>Answer</summary>

`4·2 + 4 = 12` fields give `11!! = 10395` contractions, which is `⟨x¹²⟩₀` (Example 5.12) and also the count for the three-vertex vacuum (Example 5.11).

</details>

**Exercise 5.12.** How many contractions does the four-point function have at order `λ⁴`, and at order `λ⁶`? How long would a computer checking `10⁹` contractions per second need for each?

<details><summary>Answer</summary>

At order `λ⁴` there are 20 fields and `19!! = 654 729 075` contractions, 0.65 s of work. At order `λ⁶` there are 28 fields and `27!! ≈ 2.1×10¹⁴`, about 2.5 days. Grouping into diagrams sidesteps the enumeration.

</details>
