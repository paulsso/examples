
## 5.3 Feynman Diagrams

Each full contraction is a product of propagators integrated over the vertex positions. Drawing each propagator as a line and each vertex as a dot turns it into a graph, and contractions with the same graph have the same value. A Feynman diagram is the class of all contractions with one picture. This sub chapter derives the rules for a diagram's value, the symmetry factor that counts its class, and which diagrams survive in a correlator.

### 5.3.1 From Contractions to Pictures

This section works out the first-order two-point function by hand, turns the result into rules, and moves the rules to momentum space.

#### The First-Order Two-Point Function

To first order the numerator of the Gell-Mann–Low formula for `⟨Ω|Tφ(x)φ(y)|Ω⟩` is

    ⟨0|T φ(x)φ(y) (−iλ/4!)∫d⁴z φ(z)⁴|0⟩.

Its six fields have 15 full contractions in two groups. If `φ(x)` is contracted with `φ(y)`, the four `φ(z)` pair among themselves in 3 ways, giving `3D_F(x − y)D_F(0)²`. Otherwise `φ(x)` takes one of the four `φ(z)` (4 ways), `φ(y)` one of the remaining three (3 ways), and the last two pair up, giving `12D_F(x − z)D_F(y − z)D_F(0)`. So the numerator is

    D_F(x − y) · (−iλ/8) ∫d⁴z D_F(0)²  +  (−iλ/2) ∫d⁴z D_F(x − z) D_F(z − z) D_F(z − y).

The second term is a line from `x` to a vertex at `z`, on to `y`, with a loop from `z` back to itself: the *tadpole*. The first is the free line from `x` to `y` beside a figure-eight of two loops at one vertex, a *vacuum bubble*, a piece with no external point. The factors `1/2 = 12/4!` and `1/8 = 3/4!` are inverse symmetry factors ([§5.3.2](#532-symmetry-factors)).

**Example 5.13** (The first-order two-point function). The module's `phi4_wick_diagrams(1, 2)` enumerates and groups the 15 contractions. Its edge lists name the external points `e0, e1` and the vertex `v0`; `v0-v0` is a self-loop:

```text
--- Example 5.13: The first-order two-point function
```

The two groups of the hand count appear, with weights `1/2` and `1/8`. [§5.3.3](#533-connected-diagrams-and-vacuum-bubbles) shows that the disconnected one cancels against the denominator.

#### Position-Space Rules

The example generalizes into the *Feynman rules in position space* for `⟨Ω|Tφ(x₁)…φ(x_E)|Ω⟩` in φ⁴ theory:

1. for each external point `x_i`, a point; for each vertex, a point `z` with four lines and the factor `(−iλ)∫d⁴z`;
2. for each line joining points `u` and `w`, the propagator `D_F(u − w)`;
3. divide by the symmetry factor `S`;
4. sum over all distinct diagrams without vacuum bubbles.

The rules can be tried on the anharmonic mode, where every integral can be done. The width `⟨Ω|x²|Ω⟩` of the ground state gets its first correction from the tadpole with both external points at `t = 0`:

    δ⟨x²⟩ = (−iλ/2) G_F(0) ∫dt G_F(t)²,     ∫dt G_F(t)² = ∫dt e^{−2iω|t|}/(4ω²) = 1/(4iω³),

where the integral converges only thanks to the `iε`, which damps `e^{−2iω|t|(1 − iε)}`. So `δ⟨x²⟩ = −λ/(16ω⁴)`. Rotating to imaginary time, `t = −iτ`, gives `G_E(τ) = e^{−ω|τ|}/(2ω)` and `dt = −idτ`, so the vertex `−iλ` becomes `−λ` and `δ⟨x²⟩ = −(λ/2)G_E(0)∫dτ G_E(τ)²`, an integral that converges without help.

**Example 5.14** (A tadpole in one dimension of time). The program evaluates the imaginary-time integral by quadrature and compares it with `d⟨x²⟩/dλ` at `λ = 0` from exact diagonalization, at two frequencies:

```text
--- Example 5.14: A tadpole in one dimension of time
```

One diagram reproduces exact quantum mechanics. The sign is physical: the quartic term stiffens the spring, so the ground state narrows.

#### Momentum-Space Rules

For scattering, momenta are better than positions. Insert the Fourier form of every propagator, `D_F(u − w) = ∫d⁴p/(2π)⁴ i e^{−ip·(u−w)}/(p² − m² + iε)`. Each vertex position then appears only in exponentials, and `∫d⁴z` gives `(2π)⁴δ⁴(Σp_in − Σp_out)`: four-momentum is conserved at every vertex. The rules become

1. each line of momentum `p`: `i/(p² − m² + iε)`;
2. each vertex: `−iλ`, with momentum conserved;
3. each external point: `e^{−ip·x}` ([§6.2.2](06-scattering.md#622-the-reduction-formula) strips these off);
4. each momentum not fixed by conservation: `∫d⁴ℓ/(2π)⁴`;
5. divide by `S`.

A connected diagram with `V` vertices and `I` internal lines has `I` momenta and `V` conservation laws, one of which is overall conservation of the external momenta. So `L = I − V + 1` momenta remain free: the *loop* momenta, one per independent closed loop. A diagram without loops is a *tree*, a product of propagators and couplings; a diagram with loops needs integrals, some divergent.

**Example 5.15** (Loops are momenta that conservation leaves free). For each connected diagram with up to two vertices, the program computes `I − V + 1` and, independently, `I` minus the rank of the matrix of conservation constraints. It also checks `4V = 2I + E`:

```text
--- Example 5.15: Loops are momenta that conservation leaves free
```

The counts agree everywhere. Combining `L = I − V + 1` with `4V = 2I + E` gives `L = V − E/2 + 1`: at a fixed number of external points, each extra power of `λ` adds exactly one loop. In φ⁴ theory the expansion in the coupling is the expansion in loops.

#### Exercises

**Exercise 5.13.** Derive `I = 2V − E/2` and `L = V − E/2 + 1` for connected φ⁴ diagrams, and check them on the tadpole, the sunset and the one-loop four-point diagram.

<details><summary>Answer</summary>

Each vertex has 4 leg ends; an internal line uses 2 and an external line 1, so `4V = 2I + E`. Then `L = I − V + 1 = V − E/2 + 1`. The tadpole (`V = 1`, `E = 2`) has `L = 1`, the sunset (`V = 2`, `E = 2`) `L = 2`, and the one-loop four-point diagram (`V = 2`, `E = 4`) `L = 1`.

</details>

**Exercise 5.14.** Write the tadpole in momentum space as a correction to a propagator of momentum `p`. Show that it does not depend on `p`, and say what it does.

<details><summary>Answer</summary>

Conservation at the vertex leaves `p` on both external lines, and `ℓ` runs round the loop: `D(p)·(−iλ/2)∫d⁴ℓ/(2π)⁴ i/(ℓ² − m² + iε)·D(p)` with `D(p) = i/(p² − m² + iε)`. The loop involves no `p`. Summing the chain `D + D(−iΔ)D + …` shifts `m²` by a constant: the tadpole changes the mass. The integral diverges quadratically, a matter for a second course in quantum field theory.

</details>

### 5.3.2 Symmetry Factors

The factors `1/2` and `1/8` above are inverse *symmetry factors*. This section shows where they come from, reads them off pictures, and applies them to the propagator at second order.

#### Counting Relabellings

At order `n` the numerator contains

    (1/n!) (−iλ/4!)ⁿ ∫d⁴z₁…d⁴z_n ⟨0|T φ(x₁)…φ(x_E) φ(z₁)⁴…φ(z_n)⁴|0⟩.

Take one contraction. Permuting the `n` integrated vertices (`n!` ways) and the four identical fields at each vertex (`(4!)ⁿ` ways) turns it into a contraction with the same value. If every one of these `n!(4!)ⁿ` relabellings gave a *different* contraction, the prefactor would cancel and the diagram would carry `(−iλ)ⁿ` and nothing else. But some relabellings give back the same contraction: flipping the two ends of a self-loop exchanges two fields that are contracted with each other. These relabellings form the symmetry group of the diagram, and by the orbit–stabilizer theorem the number of distinct contractions is `n!(4!)ⁿ` divided by the group's order, the *symmetry factor*:

    S = n!(4!)ⁿ / (number of Wick contractions that give the diagram).

A necklace that looks the same after a rotation is likewise counted fewer times than an asymmetric one.

The group can be read off the picture. For the diagrams of this chapter its order is the product of 2 for every self-loop, which can be flipped; `k!` for every `k` lines joining the same two points (and `k!·2ᵏ` for `k` self-loops on one vertex); and the number of vertex permutations that map the graph onto itself with each external point fixed. External points carry labels and are never permuted.

**Example 5.16** (Symmetry factors by counting and by symmetry). The program reads `S` for the figure-eight and the tadpole off the contraction counts, then computes `S` from the graph symmetries for every diagram the module enumerates, connected or not, and compares:

```text
--- Example 5.16: Symmetry factors by counting and by symmetry
```

The figure-eight has `S = 8`: each loop can be flipped (2·2) and the loops swapped (2). The tadpole has `S = 2`: one flippable loop. All 74 diagrams agree. In practice one draws the picture and finds its symmetries; counting is how the rule is proved.

#### The Order-λ² Corrections to the Propagator

At second order the two-point function has 945 contractions and three connected diagrams:

- the *double scoop*: both external lines meet at one vertex, joined by two lines to a second vertex with a self-loop; `S = 2!·2 = 4`;
- *two tadpoles in a row*: the line from `x₁` to `x₂` passes through both vertices, each with a self-loop; `S = 2·2 = 4` (swapping the vertices would move `x₁`, so it is no symmetry);
- the *sunset*: each external line meets its own vertex, and the vertices are joined by three lines; `S = 3! = 6`.

**Example 5.17** (The order-λ² corrections to the propagator). The enumeration of `phi4_wick_diagrams(2, 2)`:

```text
--- Example 5.17: The order-lam^2 corrections to the propagator
```

The weights are the hand-derived `1/4, 1/4, 1/6`, with counts `1152/S`; the other four diagrams contain vacuum bubbles. Cutting the one line between the two tadpoles separates the second diagram: it is *one-particle reducible*, the first-order tadpole inserted twice. The other two are *one-particle irreducible* and contain new information. Only the sunset depends on the external momentum, which flows through its loops.

#### Exercises

**Exercise 5.15.** Show by direct counting that the sunset arises from `2·4·4·3! = 192` of the `9!! = 945` contractions, so `S = 4!²·2!/192 = 6`.

<details><summary>Answer</summary>

Choose the vertex that touches `x₁` (2 ways). `x₁` takes one of its four legs (4 ways), `x₂` one of the four legs of the other vertex (4 ways), and the remaining three legs on each side pair across in `3!` ways: `2·4·4·6 = 192`, and `S = 1152/192 = 6`.

</details>

**Exercise 5.16.** Find `S` for the first-order four-point diagram, a vertex with four external lines, and for the one-loop diagram in which `x₁, x₂` meet at one vertex, `x₃, x₄` at another, and the vertices are joined by two lines. How many such one-loop diagrams are there?

<details><summary>Answer</summary>

The cross has `S = 1`: all `4! = 24` attachments of four labelled points to four legs are distinct. The one-loop diagram has `S = 2` from its two parallel lines. There are three, one per split of the external points into pairs (the `s`, `t` and `u` channels of [§6.2.3](06-scattering.md#623-what-contributes-to-m)). With the four diagrams that carry a tadpole on one external line, the four-point function has seven connected diagrams at order `λ²`, as the enumeration confirms.

</details>

### 5.3.3 Connected Diagrams and Vacuum Bubbles

The first-order example produced a vacuum bubble, and the Gell-Mann–Low formula has a denominator. This section shows that the two cancel to all orders, and that the bubbles carry the energy of the vacuum.

#### Bubbles Factor Out

Every diagram of the numerator splits into a part attached to the external points and a collection of vacuum bubbles. Let `V₁, V₂, …` be the connected bubbles, each with its own symmetry factor. A diagram whose bubbles include `n_i` copies of `V_i` has the value

    (bubble-free part) × Π_i V_iⁿⁱ / n_i!.

The `n` labelled vertices are shared among the pieces, and the number of ways to assign labels to pieces is a multinomial coefficient that cancels the `1/n!` down to the factor each piece needs on its own. Permuting whole identical bubbles is counted in the multinomial but gives no new contraction; that overcount is the `1/n_i!`. Summing over all diagrams, the bubble-free part and the bubbles are chosen independently:

    numerator = (Σ bubble-free diagrams) × Σ_{n₁,n₂,…} Π_i V_iⁿⁱ/n_i! = (Σ bubble-free diagrams) × exp(Σ_i V_i).

**Example 5.18** (Bubbles factor out). In zero dimensions ([§5.2.3](#523-counting-contractions)) a diagram at order `n` is worth `(−λ)ⁿ/S`, so the factorization can be checked on the weights. The program sums all seven second-order two-point weights and compares with products of bubble-free parts and vacuum diagrams:

```text
--- Example 5.18: Bubbles factor out
```

The total is the ten-field moment divided by the prefactor. It splits as the three bubble-free second-order diagrams (`2/3`), plus the tadpole times the figure-eight (`1/2 × 1/8`), plus the free line times all second-order vacuum diagrams (`35/384`).

#### The Denominator Removes Them

The denominator is the numerator with no external points, `exp(Σ_i V_i)`, and the exponentials cancel:

    ⟨Ω|T φ(x₁)…φ(x_E)|Ω⟩ = sum of all diagrams with no vacuum bubbles.

That is rule 4. "No vacuum bubbles" is not "connected": the four-point function keeps `D_F(x₁ − x₂)D_F(x₃ − x₄)`, two lines each attached to external points. Only pieces that float free of every external point go. A vacuum fluctuation unconnected to the particles we watch cannot affect them; it only multiplies every amplitude by the vacuum persistence factor.

**Example 5.19** (The denominator removes the bubbles). In zero dimensions `⟨x²⟩_λ = ∫x²e^{−x²/2 − λx⁴/4!}dx / ∫e^{−x²/2 − λx⁴/4!}dx`. The program expands numerator and denominator in exact fractions, divides the series, compares the coefficients with the sums of connected two-point diagrams up to third order (using `phi4_wick_diagrams(3, 2)`), and checks the series against quadrature:

```text
--- Example 5.19: The denominator removes the bubbles
```

With alternating signs, the coefficients are exactly the connected sums: the tadpole `1/2`; `1/4 + 1/4 + 1/6 = 2/3`; and ten diagrams at third order, `11/8`. Before division the first-order numerator was `−15/24 = −(1/2 + 1/8)`; the denominator took the bubble's `1/8` away. The differences from quadrature are close to the next term, `(34/9)λ⁴`.

#### Exponentiation and the Vacuum Energy

With `Z = ⟨0|T exp(−i∫ℋ_I)|0⟩ = exp(Σ_i V_i)`,

    ln Z = Σ connected vacuum bubbles.

In field theory every connected bubble has one overall position integral, `(2π)⁴δ⁴(0) = V·2T`, the volume of space times the duration. So `ln Z = −iE_vac·2T` with `E_vac ∝ V`: the connected bubbles give the energy density of the interacting vacuum, the phase of Example 5.6.

**Example 5.20** (ln Z keeps the connected bubbles). The program takes the logarithm of the zero-dimensional series of [§5.4.1](#541-a-field-theory-on-a-point) in exact fractions:

```text
--- Example 5.20: ln Z keeps the connected bubbles
```

The `λ²` coefficient of `ln Z` is the sum of the two connected two-vertex bubbles, the chain of a self-loop, a double line and a self-loop (`1/16`), and the *melon* of four lines (`1/48`). The disconnected pair of figure-eights is what the logarithm subtracts.

For the anharmonic mode, `ln⟨0|U(T, −T)|0⟩ → −i(E_Ω − ω/2)·2T`, and the connected bubbles give the energy shift. At first order the figure-eight gives `(−iλ/8)G_F(0)²·2T`, so `ΔE₁ = (λ/8)G(0)² = λ/(32ω²)`. At second order, in imaginary time,

    ΔE₂ = −λ² [ (1/16) G_E(0)² ∫dτ G_E(τ)² + (1/48) ∫dτ G_E(τ)⁴ ].

**Example 5.21** (The vacuum energy of the anharmonic mode from its bubbles). With `ω = 1`, `∫G_E² = 1/4` and `∫G_E⁴ = 1/32`. The program evaluates both by quadrature and compares the coefficients with derivatives of the exact ground energy, from diagonalization at `λ = ±10⁻³`:

```text
--- Example 5.21: The vacuum energy of the anharmonic mode from its bubbles
```

With `g = λ/4!` as the coefficient of `x⁴`, the bubbles give `E = ½ + (3/4)g − (21/8)g²`, the Rayleigh–Schrödinger result of the quantum mechanics book, §11.2.1. There the second order was a sum over the intermediate states `|2⟩` and `|4⟩`; here it is two diagrams.

#### Exercises

**Exercise 5.17.** Compute `c₃` and `W₃`, the `λ³` coefficient of `ln Z`, and show that `−W₃` is the sum of the four connected three-vertex vacuum diagrams.

<details><summary>Answer</summary>

`c₃ = −385/3072`, and the logarithm of `1 + c₁λ + c₂λ² + c₃λ³` has `W₃ = c₃ − c₁c₂ + c₁³/3 = −11/96`. The four diagrams (Example 5.23) are the triangle with doubled edges (`1/48`), the triangle with a self-loop at each corner (`1/48`), the chain self-loop, double line, double line, self-loop (`1/32`), and a three-line melon whose fourth lines meet at a third vertex with a self-loop (`1/24`): `(2 + 2 + 3 + 4)/96 = 11/96`.

</details>

**Exercise 5.18.** Restore `ω` in Example 5.21: show that `ΔE₁ = λ/(32ω²)` and `ΔE₂ = −7λ²/(1536ω⁵)`, and check the powers of `ω` by dimensional analysis.

<details><summary>Answer</summary>

`G_E(0) = 1/(2ω)`, `∫G_E² = 1/(4ω³)` and `∫G_E⁴ = 1/(32ω⁵)`, so `ΔE₂ = −λ²[1/(256ω⁵) + 1/(1536ω⁵)] = −7λ²/(1536ω⁵)`. In `0 + 1` dimensions `[x] = −½`, so `[λ] = 3`, and each energy is `ω` times a power of `λ/ω³`. The program confirms both at `ω = 2` by diagonalization.

</details>
