
## 5.3 Feynman Diagrams

Each full contraction is a product of propagators integrated over the vertex positions. Drawing each propagator as a line and each vertex as a dot turns the contraction into a graph, and contractions that give the same graph give the same value. A Feynman diagram is the class of all contractions with one picture. This sub chapter derives the rules for reading off a diagram's value, finds the symmetry factor that counts the class, and shows why only certain diagrams survive in a correlator.

### 5.3.1 From Contractions to Pictures

The simplest nontrivial correlator is the two-point function at first order. This section works it out by hand, turns the result into rules, and moves the rules to momentum space, where the calculations of the rest of the book are done.

#### The First-Order Two-Point Function

Expand the numerator of the Gell-Mann–Low formula for `⟨Ω|Tφ(x)φ(y)|Ω⟩` to first order in `λ`:

    ⟨0|T φ(x)φ(y) (−iλ/4!)∫d⁴z φ(z)⁴|0⟩.

There are six fields, so 15 full contractions, which fall into two groups.

- Contract `φ(x)` with `φ(y)`. The four `φ(z)` then pair among themselves in 3 ways, each giving `D_F(z − z)² = D_F(0)²`. Total: `3 D_F(x − y) D_F(0)²`.
- Contract `φ(x)` with one of the four `φ(z)` (4 ways) and `φ(y)` with one of the remaining three (3 ways); the last two `φ(z)` pair with each other. Total: `12 D_F(x − z) D_F(y − z) D_F(0)`.

So the first-order numerator is

    D_F(x − y) · (−iλ/8) ∫d⁴z D_F(0)²  +  (−iλ/2) ∫d⁴z D_F(x − z) D_F(z − z) D_F(z − y).

Draw each term. The second is a line from `x` to a vertex at `z`, a line from `z` to `y`, and a closed loop from `z` back to itself: the *tadpole*, a propagator with a loop hanging off it. The first is the free propagator from `x` to `y` next to a separate figure-eight made of two loops at one vertex: a *vacuum bubble*, a piece of diagram with no external points. The numerical factors `1/2` and `1/8` are `12/4!` and `3/4!`; [§5.3.2](#532-symmetry-factors) explains them as symmetry factors.

**Example 5.13** (The first-order two-point function). The module's `phi4_wick_diagrams(1, 2)` enumerates the 15 contractions and groups them. Its edge lists name the external points `e0, e1` and the vertex `v0`; `v0-v0` is a line from the vertex to itself:

```text
--- Example 5.13: The first-order two-point function
<phi(x1) phi(x2) phi(z)^4>: 15 contractions
  12 contractions  1/S =  1/2  connected     e0-v0 e1-v0 v0-v0
   3 contractions  1/S =  1/8  disconnected  e0-e1 v0-v0 v0-v0
```

The enumeration finds the two groups of the hand count, 12 and 3 contractions, with weights `1/2` and `1/8`. The first is the tadpole, connected; the second is the free line times the figure-eight, disconnected. [§5.3.3](#533-connected-diagrams-and-vacuum-bubbles) shows that the disconnected one cancels against the denominator.

#### Position-Space Rules

The example generalizes into the *Feynman rules in position space* for `⟨Ω|Tφ(x₁)…φ(x_E)|Ω⟩` in φ⁴ theory:

1. For each external point `x_i`, draw a point; for each vertex, draw a point `z` with four lines attached, and write `(−iλ)∫d⁴z`.
2. For each line joining two points `u` and `w`, write the propagator `D_F(u − w)`.
3. Divide by the symmetry factor `S` of the diagram.
4. Sum over all distinct diagrams with no vacuum bubbles.

The factor `−iλ` instead of `−iλ/4!` already includes the leg relabellings, and rule 3 corrects for the cases where relabellings do not produce new contractions. A Feynman diagram is a ledger. Each line is an entry for a quantum that travels between two points, each vertex is an entry for an interaction, and the rules say how to total the ledger.

The rules can be tried at once on the anharmonic mode, where all integrals can be done. The two-point function at equal times, `⟨Ω|x²|Ω⟩`, is the width of the ground state. Its first correction is the tadpole with both external points at `t = 0`:

    δ⟨x²⟩ = (−iλ/2) G_F(0) ∫dt G_F(t)²,     ∫dt G_F(t)² = ∫dt e^{−2iω|t|}/(4ω²) = 1/(4iω³),

where the time integral converges only because of the `iε`, which damps `e^{−2iω|t|(1 − iε)}` at large `|t|`. The product is `δ⟨x²⟩ = −λ/(16ω⁴)`. The same number follows after rotating to imaginary time, `t = −iτ`: the propagator becomes `G_E(τ) = e^{−ω|τ|}/(2ω)`, `dt = −idτ`, and the vertex factor `−iλ` times `−i` becomes `−λ`, so `δ⟨x²⟩ = −(λ/2)G_E(0)∫dτ G_E(τ)²` with an integral that converges without help.

**Example 5.14** (A tadpole in one dimension of time). The program evaluates the tadpole integral by quadrature in imaginary time and compares it with the derivative `d⟨x²⟩/dλ` at `λ = 0` from exact diagonalization of `H₀ + (λ/4!)x⁴`, at two frequencies:

```text
--- Example 5.14: A tadpole in one dimension of time
omega = 1.0: d<x^2>/d lam at 0: diagram -0.06250000, exact diagonalization -0.06250001, -1/(16 omega^4) = -0.06250000
omega = 2.0: d<x^2>/d lam at 0: diagram -0.00390625, exact diagonalization -0.00390625, -1/(16 omega^4) = -0.00390625
```

One Feynman diagram, evaluated with the rules, reproduces exact quantum mechanics. The sign is physical: the quartic term stiffens the spring, so the ground state gets narrower and `⟨x²⟩` falls.

#### Momentum-Space Rules

Positions are awkward for scattering, where the particles have definite momenta. Insert the Fourier representation of every propagator,

    D_F(u − w) = ∫ d⁴p/(2π)⁴ i e^{−ip·(u−w)} / (p² − m² + iε),

with the momentum `p` flowing from `w` to `u`. Each vertex position `z` now appears only in exponentials, `e^{−iz·(Σp_in − Σp_out)}`, and its integral gives `(2π)⁴δ⁴(Σp_in − Σp_out)`: four-momentum is conserved at every vertex. The rules become

1. each line carrying momentum `p`: `i/(p² − m² + iε)`;
2. each vertex: `−iλ`, with `(2π)⁴δ⁴(…)` conserving momentum;
3. each external point: `e^{−ip·x}` (Chapter 6 strips these off);
4. each momentum not fixed by the delta functions: `∫d⁴ℓ/(2π)⁴`;
5. divide by `S`.

How many momenta remain free? A connected diagram with `V` vertices and `I` internal lines has `I` internal momenta and `V` delta functions, one of which only expresses overall momentum conservation. So `L = I − V + 1` momenta are left to integrate. They are the *loop* momenta, one for each independent closed loop of the graph. A diagram without loops is a *tree*, whose value is a product of propagators and couplings; a diagram with loops needs integrals, some of them divergent.

**Example 5.15** (Loops are momenta that conservation leaves free). For each connected diagram with up to two vertices, the program counts `V` and `I`, evaluates `I − V + 1`, and independently computes the number of free momenta as `I` minus the rank of the matrix of momentum-conservation constraints (one row per vertex, one column per internal line). It also checks the leg count `4V = 2I + E` for every diagram:

```text
--- Example 5.15: Loops are momenta that conservation leaves free
  diagram                                       V  I_int  I - V + 1  rank count
  v0-v0 v0-v0                                   1      2          2           2
  v0-v0 v0-v1 v0-v1 v1-v1                       2      4          3           3
  v0-v1 v0-v1 v0-v1 v0-v1                       2      4          3           3
  e0-v0 e1-v0 v0-v0                             1      1          1           1
  e0-v0 e1-v0 v0-v1 v0-v1 v1-v1                 2      3          2           2
  e0-v0 e1-v1 v0-v0 v0-v1 v1-v1                 2      3          2           2
  e0-v0 e1-v1 v0-v1 v0-v1 v0-v1                 2      3          2           2
  e0-v0 e1-v0 e2-v0 e3-v0                       1      0          0           0
  e0-v0 e1-v0 e2-v0 e3-v1 v0-v1 v1-v1           2      2          1           1
```

The two counts agree everywhere. The cross-shaped four-point vertex at first order is a tree; the tadpole has one loop; the three corrections to the propagator at order `λ²` have two loops each. Combining `L = I − V + 1` with `4V = 2I + E` gives `L = V − E/2 + 1`: for a fixed number of external points, every extra power of `λ` adds exactly one loop. In φ⁴ theory the expansion in the coupling and the expansion in the number of loops are the same expansion.

#### Exercises

**Exercise 5.18.** Derive `I = 2V − E/2` and `L = V − E/2 + 1` for connected φ⁴ diagrams, and check them on the tadpole, the sunset and the one-loop four-point diagram.

<details><summary>Answer</summary>

Each vertex has 4 leg ends; each internal line uses 2 of them and each external line 1, so `4V = 2I + E` and `I = 2V − E/2`. Then `L = I − V + 1 = V − E/2 + 1`. The tadpole (`V = 1`, `E = 2`) has `L = 1`; the sunset (`V = 2`, `E = 2`) has `L = 2`; the four-point diagram at order `λ²` (`V = 2`, `E = 4`) has `L = 1`.

</details>

**Exercise 5.19.** Write the tadpole in momentum space as a correction to the propagator of momentum `p`. Show that it does not depend on `p`, and explain what it does to the particle.

<details><summary>Answer</summary>

The loop momentum `ℓ` runs around the self-loop, and momentum conservation at the vertex leaves `p` on both external lines. The diagram is `D(p)·(−iλ/2)∫d⁴ℓ/(2π)⁴ i/(ℓ² − m² + iε)·D(p)` with `D(p) = i/(p² − m² + iε)`. The loop integral involves no `p`. Summing the chain of such insertions, `D + D(−iΔ)D + …`, shifts `m²` by a constant `Δ`: the tadpole changes the mass. The integral diverges quadratically, so the shift depends on how high in momentum the theory is trusted, a question for a second course in quantum field theory.

</details>

**Exercise 5.20.** Do the real-time integral `∫dt G_F(t)²` of the one-mode tadpole with the `iε` explicitly, and show that it equals `−i` times its imaginary-time partner `∫dτ G_E(τ)² = 1/(4ω³)`.

<details><summary>Answer</summary>

With `ω → ω(1 − iε)`, `∫dt e^{−2iω|t|}/(4ω²) = (2/(4ω²))∫₀^∞ e^{−2iωt}dt = (1/(2ω²))·1/(2iω) = 1/(4iω³) = −i/(4ω³)`. The imaginary-time integral is `(2/(4ω²))∫₀^∞ e^{−2ωτ}dτ = 1/(4ω³)`. Rotating `t = −iτ` gives the factor `−i` from `dt`.

</details>

### 5.3.2 Symmetry Factors

The factors `1/2` and `1/8` of the first-order example are the inverse *symmetry factors* of the diagrams. This section shows where they come from, gives a way to read them off a picture, and applies it to the propagator at second order.

#### Where the 1/n! and the 1/4! Go

At order `n` the numerator contains

    (1/n!) (−iλ/4!)ⁿ ∫d⁴z₁…d⁴z_n ⟨0|T φ(x₁)…φ(x_E) φ(z₁)⁴…φ(z_n)⁴|0⟩.

Take one full contraction and its diagram. Two kinds of relabelling turn it into another contraction with the same value: permuting the `n` vertices, since the `z_i` are integrated over and the labels are dummies (`n!` permutations), and permuting the four fields within each vertex, since they are identical (`4!` per vertex). Together there are `n!(4!)ⁿ` relabellings, the same number that appears in the prefactor. If every relabelling produced a *different* contraction, the diagram would arise from exactly `n!(4!)ⁿ` contractions, the prefactor would cancel, and the diagram would carry `(−iλ)ⁿ` and nothing else.

Sometimes a relabelling gives back the *same* contraction. Swap the two ends of a self-loop: the two fields at the vertex that are contracted with each other are exchanged, and the pair is unchanged. Such relabellings form a group, the symmetry group of the diagram, and by the orbit–stabilizer theorem of group theory the number of distinct contractions is `n!(4!)ⁿ` divided by the order of that group. That order is the *symmetry factor*:

    S = n!(4!)ⁿ / (number of Wick contractions that give the diagram),

and the diagram is weighted by `1/S`. A necklace of beads is a good picture. Count the ways to thread `k` beads onto a ring by numbering positions, and a necklace that looks the same after a rotation has been counted fewer times than an asymmetric one, by exactly the number of rotations that leave it unchanged.

**Example 5.16** (Symmetry factors of the figure-eight and the tadpole). The program reads the counts off the enumeration and checks them against the symmetry group computed from the graph:

```text
--- Example 5.16: Symmetry factors of the figure-eight and the tadpole
  figure-eight:  3 of the contractions; S = 4!/count = 8
  tadpole     : 12 of the contractions; S = 4!/count = 2
```

The figure-eight has `S = 8`: each of its two loops can be flipped (2·2) and the two loops can be swapped (2). The tadpole has `S = 2`: its one loop can be flipped, while the external points, being labelled, cannot be swapped.

#### Symmetries of a Graph

The group can be read off the picture. For the φ⁴ diagrams of this chapter, its order is the product of

- 2 for every self-loop, which can be flipped;
- `k!` for every set of `k` lines that join the same two points, which can be permuted (and `k!·2ᵏ` for `k` self-loops on one vertex);
- the number of permutations of the vertices that map the graph onto itself while keeping each external point fixed.

**Example 5.17** (Symmetry factors as graph symmetries). The program computes `S` in this way for every diagram the module enumerates, connected or not, up to three vertices for the vacuum and two for the two- and four-point functions, and compares it with the count of contractions:

```text
--- Example 5.17: Symmetry factors as graph symmetries
  n  E  diagrams  S from counting = S from symmetries
  1  0         1    1 of 1 agree
  2  0         3    3 of 3 agree
  3  0         7    7 of 7 agree
  1  2         2    2 of 2 agree
  2  2         7    7 of 7 agree
  1  4        10   10 of 10 agree
  2  4        44   44 of 44 agree
```

All 74 diagrams agree. Two independent views of the same number: brute-force counting of contractions, and the symmetry of a picture. In practice one always draws the picture, finds its symmetries and divides; counting is how the rule is proved. A common slip is to forget the vertex permutations, which matter for symmetric diagrams such as vacuum bubbles, or to include permutations that move an external point, which are not symmetries because external points carry fixed labels.

#### The Order-λ² Corrections to the Propagator

At second order the two-point function has 945 contractions. Three connected diagrams survive:

- the *double scoop*: both external lines meet at one vertex, which is joined to the second vertex by two lines, and the second vertex has a self-loop. Symmetries: the two parallel lines (2!) and the self-loop (2), `S = 4`;
- *two tadpoles in a row*: the line from `x₁` to `x₂` passes through both vertices, each of which has its own self-loop. Symmetries: the two self-loops (2·2), `S = 4`; swapping the vertices would swap which one touches `x₁`, so it is not a symmetry;
- the *sunset*: each external line meets its own vertex, and the two vertices are joined by three lines. Symmetries: the three parallel lines (3!), `S = 6`.

**Example 5.18** (The order-λ² corrections to the propagator). The enumeration of `phi4_wick_diagrams(2, 2)`:

```text
--- Example 5.18: The order-lam^2 corrections to the propagator
<phi(x1) phi(x2)> at order lam^2: 945 contractions, 7 diagrams; the connected ones:
  288 contractions  1/S = 1/4  e0-v0 e1-v0 v0-v1 v0-v1 v1-v1
  288 contractions  1/S = 1/4  e0-v0 e1-v1 v0-v0 v0-v1 v1-v1
  192 contractions  1/S = 1/6  e0-v0 e1-v1 v0-v1 v0-v1 v0-v1
```

The weights are the hand-derived `1/4, 1/4, 1/6`, with counts `1152/S`. The other four of the seven diagrams contain vacuum bubbles. The three survivors differ in an important way. Cutting the single line between the two tadpoles of the second diagram cuts it in two; such a diagram is *one-particle reducible*, and it is just the first-order tadpole inserted twice. The other two cannot be cut in two by cutting one line; they are *one-particle irreducible* and contain new information. Of all of them, only the sunset depends on the external momentum, because only in it does the external momentum flow through a loop. Chapter 11 and a second course in quantum field theory organize corrections in exactly these terms.

#### Exercises

**Exercise 5.21.** Show by direct counting that the sunset arises from `2·4·4·3! = 192` of the `9!! = 945` contractions, so `S = 4!²·2!/192 = 6`.

<details><summary>Answer</summary>

Choose which vertex touches `x₁` (2 ways). `x₁` contracts with one of the four legs of that vertex (4 ways), and `x₂` with one of the four legs of the other (4 ways). The remaining three legs on each side pair across in `3!` ways. Total `2·4·4·6 = 192`, and `S = 1152/192 = 6`.

</details>

**Exercise 5.22.** Find the symmetry factor of the first-order four-point diagram, a single vertex with four external lines, and of the one-loop four-point diagram in which `x₁` and `x₂` meet at one vertex, `x₃` and `x₄` at the other, and the vertices are joined by two lines. How many such one-loop diagrams are there?

<details><summary>Answer</summary>

The cross has no symmetry, `S = 1`: all `4! = 24` contractions of four external fields with four legs are distinct. The one-loop diagram has `S = 2` from its two parallel lines. There are three of them, one for each way of splitting the four external points into two pairs (the `s`, `t` and `u` channels of Chapter 6). The enumeration at order `λ²` finds them, plus four diagrams with a tadpole on one external line: seven connected diagrams in all.

</details>

**Exercise 5.23.** Find the symmetry factor of the three-vertex vacuum diagram in which each vertex has a self-loop and the vertices are joined in a triangle.

<details><summary>Answer</summary>

Three self-loops give `2³ = 8`. The vertices can be permuted in all `3! = 6` ways, since the triangle looks the same under every permutation. `S = 48`, as Example 5.24 lists.

</details>

### 5.3.3 Connected Diagrams and Vacuum Bubbles

The first-order example produced a diagram with a vacuum bubble, and the Gell-Mann–Low formula has a denominator. This section shows that the two cancel exactly to all orders, and that the bubbles, far from being useless, carry the energy of the vacuum.

#### Bubbles Factor Out

Any diagram of the numerator splits into a part that touches the external points and a collection of vacuum bubbles: connected pieces with no external point. Call the connected bubbles `V₁, V₂, …`, each standing for its value with its own symmetry factor. A diagram whose bubble collection contains `n_i` copies of `V_i` has the value

    (bubble-free part) × Π_i V_iⁿⁱ / n_i!,

where the `n_i!` is the extra symmetry of permuting identical copies of a bubble. Where does the `1/n_i!` come from? The `n` labelled vertices of the full diagram are shared among the pieces, and the number of ways to decide which labels go to which piece is a multinomial coefficient. It cancels the `1/n!` of the expansion down to one factor `1/(number of vertices)!` per piece, which is what each piece needs on its own, except that permuting whole identical bubbles is counted in the multinomial but produces no new contraction; that overcounting is the `1/n_i!`. Summing over all diagrams, the choice of bubble-free part and the choice of bubbles are independent:

    numerator = (Σ bubble-free diagrams) × Σ_{n₁,n₂,…} Π_i V_iⁿⁱ/n_i! = (Σ bubble-free diagrams) × exp(Σ_i V_i).

**Example 5.19** (Bubbles factor out). In zero dimensions ([§5.2.3](#523-counting-contractions)) every propagator is 1 and every vertex is `−λ`, so the value of a diagram at order `n` is `(−λ)ⁿ/S`, and the factorization can be checked on the weights alone. The program sums the weights of all seven diagrams of the two-point function at order `λ²` and compares with the products of bubble-free parts and vacuum diagrams at lower orders:

```text
--- Example 5.19: Bubbles factor out
order lam^2 of <phi phi (phi^4)^2>, weights summed over all 7 diagrams:
  all diagrams: 105/128 = <x^10>_0/(4!^2 2!) = 105/128
  bubble-free x vacuum: 2/3*1 + 1/2*1/8 + 1*35/384 = 105/128
```

The total of all weights is the ten-field Gaussian moment divided by the prefactor, as it must be. It splits as (the three bubble-free second-order diagrams, `2/3`) × (no bubble) + (the tadpole, `1/2`) × (the first-order bubble, `1/8`) + (the free line, 1) × (all second-order vacuum diagrams, `35/384`). Each diagram of the numerator appears once on the right.

#### The Denominator Removes Them

The denominator of the Gell-Mann–Low formula is the numerator with no external points, which by the same argument is `exp(Σ_i V_i)`. The exponentials cancel:

    ⟨Ω|T φ(x₁)…φ(x_E)|Ω⟩ = sum of all diagrams with no vacuum bubbles.

This is rule 4 of the position-space rules. "No vacuum bubbles" is not the same as "connected": the four-point function contains `D_F(x₁ − x₂)D_F(x₃ − x₄)`, two separate lines, each attached to external points, and it stays. What goes is every piece that floats free of all external points. The physics is that a fluctuation of the vacuum far away, unconnected to the particles we are watching, cannot affect them. The bubbles multiply every amplitude by the same factor, the vacuum persistence amplitude, and dividing by `⟨Ω|Ω⟩` removes it.

**Example 5.20** (The denominator removes the bubbles). In zero dimensions the two-point function is `⟨x²⟩_λ = ∫x²e^{−x²/2 − λx⁴/4!}dx / ∫e^{−x²/2 − λx⁴/4!}dx`. The program expands numerator and denominator in exact fractions from the Gaussian moments, divides the series, and compares the coefficients with the sums of bubble-free (here connected) two-point diagrams at orders 1, 2 and 3, using `phi4_wick_diagrams(3, 2)` for the last. It then checks the series against quadrature:

```text
--- Example 5.20: The denominator removes the bubbles
<x^2>_lam = 1 -1/2 lam + 2/3 lam^2 -11/8 lam^3 + ...  (ratio of the two series)
  connected diagrams: order 1: 1/2, order 2: 2/3, order 3: 11/8 (10 diagrams)
  lam = 0.01: quadrature 0.995065328205, series to lam^3 0.995065291667, difference +3.7e-08
  lam = 0.05: quadrature 0.976515039742, series to lam^3 0.976494791667, difference +2.0e-05
```

The coefficients of the ratio are, with alternating sign, exactly the sums of the connected diagrams: the tadpole `1/2`; the double scoop, the two tadpoles and the sunset, `1/4 + 1/4 + 1/6 = 2/3`; and ten diagrams at third order, `11/8`. Before division the first-order numerator was `−15/24 = −(1/2 + 1/8)`, with the bubble included; the denominator took the `1/8` away. The remaining differences from quadrature are close to the next term of the series, `(34/9)λ⁴`, which is `3.8×10⁻⁸` and `2.4×10⁻⁵` at the two couplings.

#### Exponentiation and the Vacuum Energy

The denominator is itself worth computing. With `Z = ⟨0|T exp(−i∫ℋ_I)|0⟩ = exp(Σ_i V_i)`,

    ln Z = Σ connected vacuum bubbles.

Taking the logarithm keeps the connected bubbles and nothing else. In field theory each connected bubble contains one overall integral over the position of the whole bubble, which in momentum space is `(2π)⁴δ⁴(0)`, the volume `V` of space times the duration `2T`. So `ln Z = −iE_vac·2T` with `E_vac` proportional to `V`: the connected bubbles give the energy density of the interacting vacuum, the phase of Example 5.6 computed from diagrams.

**Example 5.21** (ln Z keeps the connected bubbles). In zero dimensions `Z = Σc_nλⁿ` with the coefficients of Sub chapter 5.4. The program takes the logarithm of the series in exact fractions:

```text
--- Example 5.21: ln Z keeps the connected bubbles
Z = 1 -1/8 lam + 35/384 lam^2 + ...;  ln Z = -1/8 lam + 1/12 lam^2 + ...
  c_2 - c_1^2/2 = 35/384 - 1/128 = 1/12
  connected two-vertex bubbles: 1/16 + 1/48 = 1/12
  the disconnected pair 1/128 = (1/8)^2/2!
```

The `λ²` coefficient of `ln Z` is the sum of the two connected two-vertex bubbles: the chain of a self-loop, a double line and a self-loop (`1/16`), and the *melon* of four lines between two vertices (`1/48`). The disconnected pair of figure-eights, `(1/8)²/2! = 1/128`, is exactly what the logarithm subtracts.

The anharmonic mode gives the same statement with energies. Its `ln⟨0|U(T, −T)|0⟩` is `−i(E_Ω − ω/2)·2T` at large `T`, and the connected bubbles, evaluated with the propagator of the mode, give the energy shift order by order. At first order the figure-eight gives `(−iλ/8)G_F(0)²·2T`, so `ΔE₁ = (λ/8)G(0)² = λ/(32ω²)`. At second order the two connected bubbles give, in imaginary time,

    ΔE₂ = −λ² [ (1/16) G_E(0)² ∫dτ G_E(τ)² + (1/48) ∫dτ G_E(τ)⁴ ].

**Example 5.22** (The vacuum energy of the anharmonic mode from its bubbles). With `ω = 1`, the integrals are `∫G_E² = 1/4` and `∫G_E⁴ = 1/32`. The program evaluates them by quadrature, assembles the two coefficients, and compares with the first and second derivatives of the exact ground energy, from diagonalization at `λ = ±10⁻³`:

```text
--- Example 5.22: The vacuum energy of the anharmonic mode from its bubbles
omega = 1, H = H0 + (lam/4!) x^4:  E_Omega = 1/2 + e1 lam + e2 lam^2 + ...
  e1: figure-eight (1/8) G(0)^2 = 1/32 = 0.03125000;  diagonalization 0.03125000
  e2: -[(1/16) G(0)^2 int G^2 + (1/48) int G^4] = -7/1536 = -0.00455729;  diagonalization -0.00455729
  as g = lam/24: E = 1/2 + (3/4) g -2.6250 g^2
```

The bubbles reproduce the energy to second order. Written with `g = λ/4!` as the coefficient of `x⁴`, they give `E = ½ + (3/4)g − (21/8)g²`, the Rayleigh–Schrödinger result of the quantum mechanics book, §11.2.1. There the second-order energy was a sum over intermediate states `|2⟩` and `|4⟩`; here it is two diagrams. The two calculations organize the same terms differently. Splitting a diagram's time integrals into the possible orderings of its vertices, and inserting free states between them, turns it into terms of the state sum; the diagram adds all orderings at once, which is what makes it Lorentz covariant in a field theory.

#### Exercises

**Exercise 5.24.** Compute `c₃` and `W₃`, the `λ³` coefficient of `ln Z`, and show that `−W₃` is the sum of the four connected three-vertex vacuum diagrams.

<details><summary>Answer</summary>

`c₃ = −385/3072`. The logarithm of `1 + c₁λ + c₂λ² + c₃λ³` has `λ³` coefficient `W₃ = c₃ − c₁c₂ + c₁³/3 = −11/96`. The four diagrams (Example 5.24) are the triangle with doubled edges (`1/48`), the triangle with a self-loop at each corner (`1/48`), a chain of a self-loop, a double line, a double line and a self-loop (`1/32`), and a three-line melon whose fourth lines meet at a third vertex with a self-loop (`1/24`). Their sum is `(2 + 2 + 3 + 4)/96 = 11/96`.

</details>

**Exercise 5.25.** Explain the three disconnected three-vertex vacuum weights `1/128`, `1/384` and `1/3072` as products of connected ones.

<details><summary>Answer</summary>

`1/128 = (1/8)·(1/16)`: a figure-eight next to the two-vertex chain. `1/384 = (1/8)·(1/48)`: a figure-eight next to the melon. `1/3072 = (1/8)³/3!`: three identical figure-eights, with the extra `1/3!` for permuting the copies. These are the terms of `exp(ΣV_i)` at order `λ³`.

</details>

**Exercise 5.26.** Restore `ω` in Example 5.22. Show that `ΔE₁ = λ/(32ω²)` and `ΔE₂ = −7λ²/(1536ω⁵)`, and check the result by dimensional analysis.

<details><summary>Answer</summary>

`G_E(0) = 1/(2ω)`, `∫G_E² = 1/(4ω³)` and `∫G_E⁴ = 2/(16ω⁴·4ω) = 1/(32ω⁵)`. Then `ΔE₂ = −λ²[(1/16)(1/(4ω²))(1/(4ω³)) + (1/48)(1/(32ω⁵))] = −λ²(6 + 1)/(1536ω⁵)`. In `0 + 1` dimensions `[x] = −½`, so `[λ] = 3`; `λ/ω³` is the dimensionless coupling and each energy is `ω` times a power of it: `ω(λ/ω³)` and `ω(λ/ω³)²`. The program confirms `−7/1536·λ²/32` at `ω = 2` by diagonalization.

</details>
