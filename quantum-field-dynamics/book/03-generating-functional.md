# Chapter 3 — Perturbation Theory from the Generating Functional

The quantum field theory book derived the Feynman rules the long way, with operators that do not commute: the Dyson series, normal ordering, Wick's theorem and the Gell-Mann–Low formula. This chapter derives the same rules from one formula of [Chapter 1](01-path-integrals.md), the Gaussian integral with a source, and one operation, differentiation. Inside an integral a field `φ` can be traded for a derivative `δ/δJ` acting on `e^{∫Jφ}`; the interaction then moves outside the integral, and what is left is a Gaussian. Each derivative that strikes a source draws a line, each power of the interaction draws a vertex, and the rest is counting.

Two functions derived from `Z[J]` organize the counting. Its logarithm `W = ln Z` keeps only the *connected* diagrams; in statistical language it is a free energy and its derivatives are cumulants. The Legendre transform of `W`, the *effective action* `Γ`, keeps only the *one-particle-irreducible* diagrams. `Γ` is the central object of the rest of the book: its second derivative is the inverse propagator that [Chapter 5](05-phi4-renormalization.md) renormalizes, its fourth derivative is the vertex whose running [Chapter 6](06-renormalization-group.md) follows, and its minimum is the vacuum that [Chapter 8](08-effective-potential.md) looks for. Restoring `ħ` shows that the number of loops of a diagram is its power of `ħ`. And the series does not converge: its coefficients grow like `n!`, for a reason that has to do with tunnelling.

Everything is demonstrated on the simplest field theory there is, a single variable `x` in place of a field, so that the path integral is an ordinary integral, `Z(λ, J) = ∫ dx/√(2π) exp(−x²/2 − λx⁴/4! + Jx)`. Every propagator is 1 and every vertex `−λ`, so the Feynman expansion becomes pure combinatorics, and every coefficient can be computed three independent ways: by enumerating diagrams, by exact rational arithmetic, and by quadrature. The quantum field theory book used the same integral in its §5.4 to show that the series diverges; here it is the laboratory for the generating functionals themselves. After this chapter you will be able to derive Feynman rules from `Z[J]`, sort diagrams into connected and one-particle-irreducible ones, compute `Γ` numerically, expand it in loops, and judge how far a perturbative series can be trusted.

The signature is Euclidean, as in [Chapter 2](02-euclidean-lattice.md): the weight is `e^{−S + Jφ}`, the free propagator is `G = A⁻¹` for `S₀ = ½φAφ`, and the coupling is `λφ⁴/4!`. We set `ħ = 1` except in [§3.4.1](#341-loops-count-powers-of-ħ). The module functions are `zero_dim_action`, `zero_dim_w`, `zero_dim_effective_action`, `zero_dim_series` and `zero_dim_partial_sums` of `qfd.py`; the program `book/examples/ch03.py` checks every number below, and the notebook `ch03-generating-functional.ipynb` plots them.

## 3.1 Feynman Rules by Differentiation

The path-integral route to Feynman diagrams needs only the Gaussian integral with a source and the rule that differentiating an exponential brings down its exponent. This sub chapter builds the rules that way and sets up the zero-dimensional theory used in the rest of the chapter.

### 3.1.1 Sources and the Gaussian Generating Function

A *source* `J` is an external knob coupled linearly to the field. Its value is not physical; its derivatives produce the correlation functions.

#### A Moment-Generating Function

For one Gaussian variable, complete the square, `x²/2 − Jx = (x − J)²/2 − J²/2`:

    Z₀(J) = ∫ dx/√(2π) e^{−x²/2 + Jx} = e^{J²/2},     ∂ⁿZ₀/∂Jⁿ |_{J=0} = ⟨xⁿ⟩₀.

Each derivative brings down one `x`. In probability theory `E[e^{JX}]` is the *moment-generating function* of `X`, and that is what a generating functional is: all correlation functions stored as Taylor coefficients of one function of the source. Turning the knob tilts the integrand, and the response of `Z` measures the fluctuations.

The derivatives have a structure that foreshadows the whole chapter. Write the `n`-th derivative as `p_n(J) e^{J²/2}`. Then

    p_{n+1}(J) = p_n′(J) + J p_n(J).

Each new derivative either strikes a `J` already present (`p_n′`) or strikes the exponential and creates a new `J` (`Jp_n`). At `J = 0` only terms in which every created `J` was later struck survive. A created `J` and the derivative that removes it form a *pair*, so `⟨x^{2k}⟩₀` counts the pairings of `2k` objects, `(2k − 1)!!`.

**Example 3.1** (Moments from the Gaussian generating function). The program runs the recursion in exact arithmetic and compares with quadrature by `zero_dim_w` at `λ = 0`:

```text
--- Example 3.1: Moments from the Gaussian generating function
d^n/dJ^n e^(J^2/2) at J = 0  against  <x^n>_0 by quadrature (zero_dim_w, lam = 0):
  n =  2: derivative    1 = (n-1)!! =    1   quadrature 1.00000000
  n =  4: derivative    3 = (n-1)!! =    3   quadrature 3.00000000
  n =  6: derivative   15 = (n-1)!! =   15   quadrature 15.00000000
  n =  8: derivative  105 = (n-1)!! =  105   quadrature 105.00000000
  n = 10: derivative  945 = (n-1)!! =  945   quadrature 945.00000000
```

The even moments `1, 3, 15, 105, 945` are the numbers of pairings: Wick's theorem for one variable, with no operators anywhere ([§1.2.2](01-path-integrals.md#122-moments-and-wicks-theorem) met the same counts).

#### Many Variables and the Free Field

For `N` variables with `S₀ = ½xᵀAx`, [§1.2.1](01-path-integrals.md#121-one-variable-then-many) found `Z₀[J] = (2π)^{N/2}(det A)^{−1/2} exp(½JᵀGJ)` with `G = A⁻¹`. Two derivatives leave `G_ij`; four leave `G_ijG_kl + G_ikG_jl + G_ilG_jk`, because the `J`'s enter the exponent in pairs and the derivatives are used up in pairs. For a field ([§1.3.1](01-path-integrals.md#131-the-propagator-is-the-inverse-of-the-kinetic-operator)), `i` becomes a point `x`, sums become integrals and `∂/∂J_i` becomes `δ/δJ(x)`:

    Z₀[J] = Z₀[0] exp(½ ∫dᵈx dᵈy J(x) G(x − y) J(y)),     G = (−∂² + m²)⁻¹.

**Example 3.2** (Two sites: Z₀[J] = Z₀[0] exp(JGJ/2) and Wick pairings). The smallest lattice field is two sites on a periodic chain. `free_field_kernel((2,), 1.0)` builds its `A`: each site is both neighbours of the other, so the off-diagonal entries are `−2` and the diagonal `2 + m² = 3`. The program compares `Z₀[J]/Z₀[0]` in closed form and on a grid, and three four-field moments on the grid with the pairings:

```text
--- Example 3.2: Two sites: Z0[J] = Z0[0] exp(J G J/2) and Wick pairings
A = [[3, -2], [-2, 3]] (periodic 2-site lattice, m = 1);  G = A^-1 = [[0.60, 0.40], [0.40, 0.60]]
J = (0.3, -0.7): Z0[J]/Z0[0] closed form 1.0941742837, grid 1.0941742837, exp(J G J/2) = 1.0941742837
<x0^2 x1^2>: grid 0.68000000   G00 G11 + 2 G01^2 = 17/25 = 0.68000000
<x0^4>     : grid 1.08000000   3 G00^2 = 27/25 = 1.08000000
<x0^3 x1>  : grid 0.72000000   3 G00 G01 = 18/25 = 0.72000000
```

`⟨x₀²x₁²⟩` has three pairings, one giving `G₀₀G₁₁` and two `G₀₁²`; `⟨x₀³x₁⟩` pairs `x₁` with any of three `x₀`'s. The grid sum knows nothing of pairings; it integrates. Every statement below is made for one variable and holds for fields with `G` restored on each line.

#### Exercises

**Exercise 3.1.** Carry the recursion `p_{n+1} = p_n′ + Jp_n` to `n = 6`, and explain each coefficient of `p₆` as a count of pairings.

<details><summary>Answer</summary>

`p₆ = J⁶ + 15J⁴ + 45J² + 15`. The term `J^{6−2p}` has `p` closed pairs and `6 − 2p` open lines; its coefficient is `C(6, 2p)(2p − 1)!!`: `15·1 = 15`, `15·3 = 45`, `1·15 = 15`. At `J = 0`, `⟨x⁶⟩₀ = 15`.

</details>

**Exercise 3.2.** Show that `2n` labelled objects can be paired in `(2n)!/(2ⁿn!) = (2n − 1)!!` ways, and check against `len(qfd.wick_pairings(2n))`.

<details><summary>Answer</summary>

Line the objects up in `(2n)!` orders and pair neighbours; each pairing arises `2ⁿn!` times (swap within pairs, permute pairs). Equivalently the first object has `2n − 1` partners and the rest is the same problem for `2n − 2`. The program confirms it for `n ≤ 5`.

</details>

### 3.1.2 Lines, Vertices and Symmetry Factors

The source trick extends to the interacting theory, and the counting of its terms gives the symmetry factors.

#### Trading Fields for Derivatives

Split the action into a Gaussian part and an interaction, `S[φ] = ½φAφ + V(φ)`, with `V(φ)` short for `∫dᵈx V(φ(x))`. Since `δ/δJ(x)` acting on `e^{∫Jφ}` brings down `φ(x)`, any function of `φ` multiplying the source exponential can be replaced by the same function of `δ/δJ`, and moved outside the integral:

    Z[J] = exp(−∫dᵈx V(δ/δJ(x))) Z₀[J],      Z₀[J] = Z₀[0] exp(½ ∫∫ J G J).

This line contains all of perturbation theory. In zero dimensions, `Z(λ, J) = exp(−(λ/4!)∂_J⁴) e^{J²/2}`, and the first order is `−(λ/4!)∂_J⁴ e^{J²/2}`:

**Example 3.3** (First order by differentiation).

```text
--- Example 3.3: First order by differentiation
d^4/dJ^4 e^(J^2/2) = (J^4 + 6J^2 + 3) e^(J^2/2)
order lam: Z(J) = e^(J^2/2) [1 - lam (1/8 + 1/2 J^2/2! + 1 J^4/4!) + ...]
<x^2 e^(-V)>_0 at order lam: -(d^6 e^(J^2/2) at 0)/24 = -15/24 = -5/8 = -(1/2 + 1/8)
```

Written as `Σ_E (coefficient) J^E/E!`, the polynomial `J⁴ + 6J² + 3` says that at order `λ` the term with no source is `−λ/8`, the term with two is `−(λ/2)J²/2!`, the term with four is `−λJ⁴/4!`. Each is a diagram. The constant is the *figure-eight*, a vertex with its legs closed into two self-loops; the `J²` term is the *tadpole*, a line through a vertex with one self-loop; the `J⁴` term is the *cross*, four sources on one vertex. A `J` is a line ending on a source. The last line is the unnormalized two-point function at first order: of its 15 pairings, 12 give the tadpole (`12/24 = 1/2`) and 3 give a free line beside a disconnected figure-eight (`3/24 = 1/8`). In `d` dimensions each line carries `G(x − y)`, each vertex `−λ` and an integral over its position: the position-space Feynman rules, with the Euclidean vertex `−λ` in place of the Minkowski `−iλ`.

#### Symmetry Factors by Counting

At order `n` with `E` external points the prefactor is `(1/n!)(−λ/4!)ⁿ`, and the moment is a sum over pairings of `4n + E` fields. Relabelling the vertices and the legs at each vertex, `n!(4!)ⁿ` operations, maps a pairing to one with the same value. If each gave a new pairing, the prefactor would cancel exactly; but some give back the same pairing, such as flipping a self-loop. By the orbit–stabilizer theorem a diagram then arises from `n!(4!)ⁿ/S` pairings and carries

    (−λ)ⁿ / S × (product of propagators),     S = n! (4!)ⁿ / (number of pairings that give it),

where the *symmetry factor* `S` counts the relabellings that map the diagram onto itself with the external points fixed (the quantum field theory book, §5.3.2). By inspection: 2 for each self-loop, `k!` for `k` lines joining the same two vertices, and the vertex permutations that leave the picture unchanged. The program finds `S` by brute force instead. It enumerates the pairings with `qfd.wick_pairings`, reduces each to a canonical multigraph by trying every relabelling of the vertices, and counts. It also counts loops, `L = I − V + 1` (internal lines minus vertices plus one), and tests one-particle irreducibility, defined in [§3.3.2](#332-one-particle-irreducibility):

**Example 3.4** (Symmetry factors by counting contractions).

```text
--- Example 3.4: Symmetry factors by counting contractions
  diagram            n  E  contractions  S = n! 4!^n/count  S by symmetry  loops  1PI
  figure-eight       1  0             3                  8              8      2  yes
  tadpole            1  2            12                  2              2      1  yes
  cross              1  4            24                  1              1      0  yes
  dumbbell           2  0            72                 16             16      3  yes
  basketball         2  0            24                 48             48      3  yes
  cactus             2  2           288                  4              4      2  no
  double scoop       2  2           288                  4              4      2  yes
  sunset             2  2           192                  6              6      2  yes
  s-channel bubble   2  4           576                  2              2      1  yes
  leg tadpole        2  4           576                  2              2      1  no
```

The counts reproduce every hand-computed factor. The figure-eight has `S = 8` (two flippable loops that can also be swapped). The *dumbbell* is two vertices each with a self-loop, joined by two lines (`S = 16`); the *basketball* is two vertices joined by four lines (`S = 4!·2 = 48`). Among the order-`λ²` two-point diagrams, the *cactus* is two tadpoles in a row, the *double scoop* has both external lines on one vertex joined by two lines to a second vertex with a self-loop, and the *sunset* has the external lines on different vertices joined by three lines. The four-point function has three *bubbles* (the `s`, `t` and `u` channels) and four *leg tadpoles*, the cross with a tadpole on one leg. The cactus and the leg tadpole fall apart when one particular line is cut; the others, the dumbbell included, do not.

#### Exercises

**Exercise 3.3.** Count the pairings that produce the sunset and the double scoop, and recover `S = 6` and `S = 4`.

<details><summary>Answer</summary>

Sunset: the vertex touching `x₁` (2 ways), its leg (4), the leg of the other vertex for `x₂` (4), and the remaining three legs on each side paired across (3!): 192, so `S = 2!·24²/192 = 6`. Double scoop: the vertex carrying both external lines (2), their legs (4·3), two legs of the other vertex to join across (6) and how they join (2): 288, so `S = 4`.

</details>

**Exercise 3.4.** How many distinct diagrams contribute to `⟨x₁x₂x₃x₄(x⁴)²⟩₀`, how many are connected, and how many one-particle irreducible? Why are external points never permuted when computing `S`?

<details><summary>Answer</summary>

The enumeration finds 44 diagrams, 7 connected (three bubbles, four leg tadpoles) and 3 one-particle irreducible (the bubbles). External points are fixed arguments of the correlation function; exchanging them gives a different term, not the same one counted twice. Vertices are integrated and enter symmetrically through `(φ⁴)ⁿ/n!`.

</details>

### 3.1.3 Field Theory on a Point

To check the rules exactly we want a theory with trivial propagators and no vertex integrals. Shrink spacetime to a point.

#### The Integral and Its Closed Form

With no space and no time the field is one number `x`, the action is `S(x) = x²/2 + λx⁴/4!`, and

    Z(λ, J) = ∫ dx/√(2π) exp(−S(x) + Jx),

normalized so that `Z(0, 0) = 1`. The module codes `S` as `zero_dim_action` and evaluates `W = ln Z` with `zero_dim_w`, a trapezoid rule of 4001 points around the saddle of `S(x) − Jx`:

```python
def zero_dim_w(lam, source=0.0, hbar=1.0, moment=0, points=4001):
    xs = _zero_dim_saddle(lam, source)
    e0 = zero_dim_action(xs, lam) - source * xs
    x = xs + np.linspace(-40.0, 40.0, points) * math.sqrt(hbar)
    w = np.exp(-(zero_dim_action(x, lam) - source * x - e0) / hbar)
    if moment:
        return float(np.sum(x**moment * w) / np.sum(w))
    z = np.sum(w) * (x[1] - x[0])
    return float(-e0 + hbar * math.log(z / math.sqrt(2 * math.pi * hbar)))
```

Subtracting `e0` keeps the exponentials of order 1 for any `J`. For a smooth integrand that decays fast at both ends, the trapezoid error falls exponentially with the number of points, because every endpoint correction of the Euler–Maclaurin formula vanishes. The substitution `u = x²` gives a closed form (the quantum field theory book, Exercise 5.20):

    Z(λ, 0) = √(3/(2πλ)) e^{3/(4λ)} K_{1/4}(3/(4λ)).

**Example 3.5** (Zero dimensions: the integral and its closed form). The program compares quadrature with the Bessel formula, using SciPy's scaled `kve` so that `e^{3/(4λ)}` never overflows, and compares `λ = 10` with the pure quartic integral, mass term dropped:

```text
--- Example 3.5: Zero dimensions: the integral and its closed form
Z(lam) = int dx/sqrt(2 pi) exp(-x^2/2 - lam x^4/4!)
  lam =  0.1: quadrature 0.9883063981   Bessel closed form 0.9883063981
  lam =    1: quadrature 0.9189189059   Bessel closed form 0.9189189059
  lam =   10: quadrature 0.7177715020   Bessel closed form 0.7177715020
  pure quartic (mass term dropped): Gamma(1/4) (3/(2 lam))^(1/4)/sqrt(2 pi) = 0.9001 at lam = 10
```

The two agree to ten digits. `Z` falls slowly with the coupling. At `λ = 10` the width is set by `λx⁴/4! ≈ 1`, `x ≈ 1.2`, and dropping `e^{−x²/2} ≤ 1` gives the upper bound `Γ(1/4)(3/(2λ))^{1/4}/√(2π) = 0.9001`; `Z(10) = 0.7178` is 0.80 of it. Even at `λ = 10`, where perturbation theory is useless, `Z` is an unremarkable number: the difficulty is with the expansion, not the function.

#### Propagator 1, Vertex −λ

In zero dimensions every line is `G = 1`, every vertex is `−λ`, and nothing is integrated. A diagram with `n` vertices is worth `(−λ)ⁿ/S`, so the coefficient of `λⁿ` in any correlation function is `(−1)ⁿ` times a sum of `1/S`. Expanding `e^{−λx⁴/24}` and integrating term by term,

    Z(λ) = Σ_n c_n λⁿ,     c_n = (−1/24)ⁿ (4n − 1)!!/n!.

The module's `zero_dim_series` builds this and the other series in exact rational arithmetic:

```python
def moment_series(power):
    return [Fraction((-1) ** n * dfact(4 * n + power), 24**n * math.factorial(n))
            for n in range(order + 1)]
```

Here `dfact(k)` is `(k − 1)!!`, the moment `⟨x^k⟩₀`, so `moment_series(p)` lists the coefficients of `⟨xᵖ e^{−λx⁴/24}⟩₀`.

**Example 3.6** (Propagator 1, vertex −λ: the coefficients of Z count diagrams). The program enumerates every vacuum diagram to third order and sums `(−1)ⁿ/S`:

```text
--- Example 3.6: Propagator 1, vertex -lam: the coefficients of Z count diagrams
  lam^1:     3 contractions, 1 diagrams (1 connected), sum (-1)^n/S = -1/8;  exact series c_1 = -1/8
  lam^2:   105 contractions, 3 diagrams (2 connected), sum (-1)^n/S = 35/384;  exact series c_2 = 35/384
  lam^3: 10395 contractions, 7 diagrams (4 connected), sum (-1)^n/S = -385/3072;  exact series c_3 = -385/3072
```

`1/8` is the figure-eight; `35/384 = 1/16 + 1/48 + 1/128` is the dumbbell, the basketball and a pair of figure-eights. The number of pairings, `3, 105, 10395`, grows faster than any exponential, and [§3.4.2](#342-the-series-is-asymptotic) traces the divergence of the series to that growth.

#### Exercises

**Exercise 3.5.** Derive `c_n` and check `c₂ = 35/384`. Show also that `dZ/dλ = −⟨x⁴⟩_λ Z/24 < 0`.

<details><summary>Answer</summary>

`e^{−λx⁴/24} = Σ_n (−λ/24)ⁿx^{4n}/n!` and `⟨x^{4n}⟩₀ = (4n − 1)!!`; for `n = 2`, `105/(576·2) = 35/384`. Exchanging sum and integral is the questionable step ([§3.4.2](#342-the-series-is-asymptotic)). Differentiating under the integral brings down `−x⁴/24 ≤ 0`; at `λ = 0` it gives `−3/24 = c₁`.

</details>

**Exercise 3.6.** Why is the pure quartic integral an upper bound on `Z(λ)`, and why is the ratio still 0.80 at `λ = 10`?

<details><summary>Answer</summary>

The integrand is the quartic one times `e^{−x²/2} ≤ 1`. The typical `x` is `(24/λ)^{1/4}`, where the mass term is `x²/2 ~ √(6/λ)`, so the correction is of relative order `λ^{−1/2} ≈ 0.3` at `λ = 10`, enough to leave `Z` at 0.80 of the bound.

</details>

## 3.2 Connected Diagrams and W = ln Z

The expansion of `Z` contains every diagram, including pieces that float free of the external points and products of unrelated pieces. Taking the logarithm removes them all at once. This sub chapter shows why, and reads `W = ln Z` as a cumulant generating function and a free energy.

### 3.2.1 Exponentiation and Vacuum Bubbles

A diagram in several pieces is the product of its pieces, and the sum over all such products is an exponential.

#### Disconnected Diagrams Are Products

Let `C₁, C₂, …` be the connected vacuum diagrams with their weights `(−λ)^{n_i}/S_i`. A general vacuum diagram has `k₁` copies of `C₁`, `k₂` of `C₂`, and so on, and its value is

    Π_i C_i^{k_i} / k_i!.

The product is clear: with no lines between pieces, everything factorizes. The `1/k_i!` comes from the labels. Distributing the `n` vertex labels among the pieces is a multinomial coefficient that turns the overall `1/n!` into the `1/n_i!` each piece needs; but swapping two identical copies as wholes produces no new pairing, an extra symmetry of size `k_i!`. Summing over all `k_i` independently,

    Z = Σ_{k₁, k₂, …} Π_i C_i^{k_i}/k_i! = exp(Σ_i C_i),     W ≡ ln Z = Σ connected vacuum diagrams.

With sources the same argument makes `W[J]` the sum of all connected diagrams, each external line ending on a `J`. Statistical mechanics calls this the *cluster expansion*: the free energy of a dilute gas is a sum over connected clusters.

**Example 3.7** (Z = exp(connected vacuum diagrams)). The program sums the connected vacuum diagrams only, exponentiates exactly, and compares with all vacuum diagrams (Example 3.6):

```text
--- Example 3.7: Z = exp(connected vacuum diagrams)
connected vacuum diagrams: W = -1/8 lam + 1/12 lam^2 - 11/96 lam^3 + ...
exp(W)                = 1 - 1/8 lam + 35/384 lam^2 - 385/3072 lam^3
all vacuum diagrams Z = 1 - 1/8 lam + 35/384 lam^2 - 385/3072 lam^3
disconnected at lam^2: 1/128 = W_1^2/2!;  at lam^3: -11/1024 = W_1 W_2 + W_1^3/3!
```

The connected diagrams give `W = −λ/8 + λ²/12 − 11λ³/96 + …`, and their exponential is `Z`. The disconnected part is the pair of figure-eights at second order, `(1/8)²/2!`, and at third order a figure-eight beside a dumbbell (`1/128`) or a basketball (`1/384`), plus three figure-eights (`1/3072`), together `−11/1024`. In `d` dimensions each connected vacuum diagram has one free overall position integral, so `W` is proportional to the volume while `Z` is exponential in it. `W` per volume is the vacuum energy density, or at finite temperature the free energy density; `Z` itself has no infinite-volume limit.

#### Bubbles Cancel in Normalized Correlators

A correlation function is a ratio, `⟨x²⟩ = ∫dx x² e^{−S}/∫dx e^{−S}`. Each diagram of the numerator is a part attached to the external points times vacuum pieces, and the vacuum pieces sum to `exp(Σ_i C_i) = Z` whatever the attached part. So the denominator cancels them:

    ⟨x₁⋯x_E⟩ = sum of all diagrams with no vacuum bubbles.

This is the job of the Gell-Mann–Low denominator in the operator language (the quantum field theory book, §5.3.3); here it follows in one line from exponentiation.

**Example 3.8** (Vacuum bubbles cancel in ⟨x²⟩). The program expands numerator and denominator as exact series, divides, and compares with the connected two-point diagrams:

```text
--- Example 3.8: Vacuum bubbles cancel in <x^2>
numerator <x^2 e^-V>_0 = 1 - 5/8 lam + 105/128 lam^2 - 5005/3072 lam^3
divided by Z           = 1 - 1/2 lam + 2/3 lam^2 - 11/8 lam^3
connected two-point diagrams through lam^2: 1 - 1/2 lam + 2/3 lam^2
lam = 0.05: <x^2> quadrature 0.9765150397, series to lam^3 0.9764947917
```

The numerator starts `1 − 5λ/8`, the tadpole `1/2` plus the line beside a figure-eight `1/8` of Example 3.3. After division only the tadpole is left, and at second order the three connected diagrams of Example 3.4, `1/4 + 1/4 + 1/6 = 2/3`. The third coefficient, `−11/8`, sums ten diagrams (the quantum field theory book, §5.3.3). At `λ = 0.05` the series through `λ³` is `2.0 × 10⁻⁵` below quadrature, close to the next term `(34/9)λ⁴ = 2.4 × 10⁻⁵`. Not every surviving term is connected: the four-point function keeps `⟨x₁x₂⟩⟨x₃x₄⟩`. Only pieces with no external point cancel; removing products of lines needs the logarithm with sources on.

#### Exercises

**Exercise 3.7.** Show that `W₂ = c₂ − c₁²/2` and `W₃ = c₃ − c₁c₂ + c₁³/3`, and evaluate them from `c₁ = −1/8`, `c₂ = 35/384`, `c₃ = −385/3072`.

<details><summary>Answer</summary>

Expand `ln(1 + u) = u − u²/2 + u³/3` with `u = c₁λ + c₂λ² + c₃λ³` and collect powers. `W₂ = 35/384 − 3/384 = 1/12`; `W₃ = (−385 + 35 − 2)/3072 = −11/96`.

</details>

**Exercise 3.8.** In a box of volume `V_d`, show that each connected vacuum diagram is proportional to `V_d`. What happens to `Z[λ]/Z[0]` as `V_d → ∞`?

<details><summary>Answer</summary>

Propagators depend only on differences of positions, so all positions but one can be measured from the last, whose integral gives `V_d`. Hence `W = V_d w`, and `Z[λ]/Z[0] = e^{V_d(w(λ) − w(0))}` tends to 0 or ∞; only `W/V_d` has a limit.

</details>

### 3.2.2 Cumulants and the Free Energy

With sources on, `W[J]` is the sum of connected diagrams with external lines ending on `J`'s, so its derivatives are the connected correlation functions.

#### Connected Functions Are Cumulants

Expand `W(J) = W(0) + Σ_{n ≥ 1} G_c^{(n)} Jⁿ/n!`, with `G_c^{(n)} = ∂ⁿW/∂Jⁿ` at `J = 0`. In probability the logarithm of the moment-generating function is the *cumulant generating function*; its coefficients are the *cumulants*: mean, variance, then skewness and kurtosis. For a symmetric distribution,

    G_c^{(2)} = ⟨x²⟩,     G_c^{(4)} = ⟨x⁴⟩ − 3⟨x²⟩²,     G_c^{(6)} = ⟨x⁶⟩ − 15⟨x⁴⟩⟨x²⟩ + 30⟨x²⟩³.

Diagrammatically, `⟨x⁴⟩` contains the diagrams in which the four points are joined in two separate pairs, and these are exactly `3⟨x²⟩²`: three ways to pair, each with full propagators. What remains is connected. For a Gaussian `ln Z₀ = J²/2` and every cumulant beyond the second vanishes; a nonzero `G_c^{(4)}` is the signature of an interaction.

**Example 3.9** (Connected functions are derivatives of W). At `λ = 1` the program takes finite differences of `zero_dim_w(lam, J)` at seven sources spaced by `0.01` and compares them with the cumulants built from the moments `zero_dim_w(lam, moment=k)`:

```text
--- Example 3.9: Connected functions are derivatives of W
lam = 1, J = 0:
  W''(0)  finite difference 0.750510   <x^2>             = 0.750511
  W''''(0) finite difference -0.19286   <x^4> - 3<x^2>^2 = -0.19287
```

The two routes agree to the `O(h²)` accuracy of the differences. The variance has dropped from 1 to 0.75, and `G_c^{(4)} = −0.193` has the sign of the cross, `−λ`: a repulsive `x⁴` penalizes large excursions, so the distribution has thinner tails and a flatter top than a Gaussian of the same variance.

#### W as a Free Energy

[§2.2.1](02-euclidean-lattice.md#221-partition-functions-as-periodic-paths) identified the Euclidean path integral with a partition function. For a magnet in a field `h`, `Z(h) = Σ e^{−β(H − hM)}` and `ln Z = −βF`; differentiating with respect to `βh` brings down `M` as differentiating with respect to `J` brings down `x` (the computational-physics book made the same point in §10.1.1):

| field theory | statistical mechanics |
|---|---|
| source `J` | `βh` |
| `W = ln Z` | `−βF` |
| `⟨x⟩_J = W′(J)` | magnetization `⟨M⟩` |
| `G_c^{(2)} = W″` | `⟨M²⟩ − ⟨M⟩² = Tχ` |

The ratio `−G_c^{(4)}/G_c^{(2)2}` measures the *shape* of the distribution, not its width. The computational-physics book used it in §10.3.3 as the Binder cumulant, `U = 1 − ⟨M⁴⟩/(3⟨M²⟩²) = −G_c^{(4)}/(3G_c^{(2)2})` for a symmetric distribution.

**Example 3.10** (The shape of the distribution: −G4/G2² from Gaussian to Ising). The program follows the ratio from `λ = 0` to `10⁴` and compares with the pure quartic weight, for which `⟨x^{2k}⟩ ∝ Γ((2k + 1)/4)`, and with one Ising spin `s = ±1`, `Z = cosh J`:

```text
--- Example 3.10: The shape of the distribution: -G4/G2^2 from Gaussian to Ising
  lam        G2         G4        -G4/G2^2
  0        1.000000  +0.000000   -0.000000
  0.1      0.955577  -0.073978   0.081016
  1        0.750511  -0.192868   0.342409
  10       0.391487  -0.094678   0.617755
  100      0.150369  -0.016855   0.745425
  10000    0.016396  -0.000216   0.804753
  pure quartic limit 3 - Gamma(1/4)Gamma(5/4)/Gamma(3/4)^2 = 0.811560
  Ising spin, W = ln cosh J: -W''''/W''^2 = 2 (Binder U = ratio/3 = 2/3)
  approach: (limit - ratio) sqrt(lam) = 0.661 at lam = 100, 0.681 at lam = 1e4
```

The ratio rises from 0, the Gaussian, toward `3 − Γ(1/4)Γ(5/4)/Γ(3/4)² = 0.8116`, and the gap closes like `λ^{−1/2}`: the gap times `√λ` is 0.66 at `λ = 100` and 0.68 at `λ = 10⁴`. It never reaches the Ising value 2: a single hump, however sharp its shoulders, cannot mimic two spikes at `±1`. To turn `φ⁴` into an Ising spin the quadratic term must become negative, giving two humps that sharpen into spikes. That double-well limit is how [Chapter 7](07-critical-phenomena.md) connects the `φ⁴` field with the Ising model. In Binder's terms `U` runs from 0 (Gaussian) to `0.27` (quartic), and only two-valued spins reach `2/3`.

#### Exercises

**Exercise 3.9.** Derive `G_c^{(4)} = ⟨x⁴⟩ − 3⟨x²⟩²` by expanding `ln Z(J)`.

<details><summary>Answer</summary>

With `Z(J)/Z(0) = 1 + m₂J²/2 + m₄J⁴/24 + …`, `ln Z = m₂J²/2 + m₄J⁴/24 − (m₂J²/2)²/2 + O(J⁶)`, and the coefficient of `J⁴/4!` is `m₄ − 3m₂²`.

</details>

**Exercise 3.10.** For one Ising spin, `W = ln cosh J`. Find `W″(0)`, `W⁗(0)` and the Binder cumulant.

<details><summary>Answer</summary>

`ln cosh J = J²/2 − J⁴/12 + …`, so `W″(0) = 1`, `W⁗(0) = −2`, and `U = 2/3`, the ordered-phase value of the computational-physics book, §10.3.3.

</details>

**Exercise 3.11.** Show that `⟨x⁴⟩/⟨x²⟩² = Γ(1/4)Γ(5/4)/Γ(3/4)²` for the weight `e^{−ax⁴}`, for any `a > 0`, and evaluate it.

<details><summary>Answer</summary>

With `u = ax⁴`, `∫₀^∞ x^{2k}e^{−ax⁴}dx = ¼a^{−(2k+1)/4}Γ((2k + 1)/4)`, and the powers of `a` cancel in the ratio: `0.90640·3.62561/1.22542² = 2.18844`, so `3 − 2.18844 = 0.81156`.

</details>

## 3.3 The 1PI Effective Action

Many connected diagrams are still redundant. A two-point diagram made of two self-energy insertions joined by a line says nothing its halves did not already say. The Legendre transform of `W` strips these too and leaves the effective action `Γ`, built only from diagrams that cannot be cut in two by severing one line. `Γ` is the quantum analogue of the classical action, and this sub chapter shows in what precise sense.

### 3.3.1 The Legendre Transform

Thermodynamics uses the Legendre transform to exchange entropy for temperature, or volume for pressure. Here it exchanges the source for the mean field.

#### From a Source Knob to a Field Knob

`W(J)` answers: with the source set to `J`, what are the fluctuations? Its derivative is the mean, `φ(J) ≡ W′(J) = ⟨x⟩_J`. Often one wants the converse: which source holds the mean at a chosen `φ`, and what does that cost? An experimentalist can set a magnetic field and measure the magnetization (the *source knob*), or ask which field holds the magnetization at a chosen value (the *field knob*). The *effective action* answers the second question:

    Γ(φ) = Jφ − W(J),     with J = J(φ) the solution of W′(J) = φ.

The definition is due to Jona-Lasinio (1964). `W″` is a variance, hence positive, so `W′` is increasing and `J(φ)` is unique. Differentiating, `Γ′(φ) = J + φJ′ − W′(J)J′ = J`. The roles are symmetric: `W′(J) = φ` and `Γ′(φ) = J`, each function the Legendre transform of the other, just as the Gibbs free energy `G(T, P) = F + PV` is the transform of the Helmholtz `F(T, V)`. The vacuum has no source, `J = 0`, so it sits where `Γ′(φ) = 0`. That is why [Chapter 8](08-effective-potential.md) finds vacua by minimizing `Γ`.

For a free field, `W = J²/2`, so `φ = J` and `Γ = φ²/2`: the effective action equals the classical action. With interactions `Γ = S + (quantum corrections)`, which [§3.4.1](#341-loops-count-powers-of-ħ) orders in `ħ`. The module transforms numerically, solving `⟨x⟩_J = φ` with Brent's method from the classical guess `J = S′(φ)`:

```python
def zero_dim_effective_action(phi, lam, hbar=1.0):
    mean = lambda j: zero_dim_w(lam, j, hbar, moment=1) - phi
    j0 = phi + lam * phi**3 / 6  # classical source S'(φ)
    j = optimize.brentq(mean, j0 - 2.0, j0 + 2.0, xtol=1e-14, rtol=1e-15)
    return float(j * phi - zero_dim_w(lam, j, hbar)), float(j)
```

**Example 3.11** (The Legendre transform at λ = 1). The program computes `Γ(φ)` and `J(φ)`, then checks `Γ′(φ) = J` and `W′(J) = φ` by central differences:

```text
--- Example 3.11: The Legendre transform at lam = 1
   phi   J = Gamma'(phi)  S'(phi)   Gamma(phi)   S(phi)     Gamma' by differences  W'(J) by differences
   0.5   0.67907791      0.520833  0.25271036   0.127604   0.67907797             0.49999998
   1.0   1.44011307      1.166667  0.77716463   0.541667   1.44011319             0.99999997
   2.0   3.65815164      3.333333  3.21839786   2.666667   3.65815196             1.99999999
```

Both relations hold. `Γ` lies above `S`, and the source lies above the classical force: at `φ = 1`, `J = 1.440` against `S′ = 1.167`. The integral of a total derivative vanishes, `∫dx (d/dx)e^{−S + Jx} = 0`, so `⟨S′(x)⟩_J = J` exactly (the zero-dimensional Schwinger–Dyson equation, which the program checks as `J = φ + λ⟨x³⟩_J/6`). The source equals the force averaged over the fluctuations, not the force at the average. The cubic force weights the large excursions, `⟨x³⟩ = φ³ + 3φG_c^{(2)} + G_c^{(3)}`, and at `φ = 1` the average exceeds `S′(φ)` by 0.273.

#### The Curvature Is the Inverse Propagator

Differentiate `Γ′(φ(J)) = J` with respect to `J`: `Γ″(φ)φ′(J) = 1`, and `φ′ = W″`, so

    Γ″(φ) = 1 / W″(J).

`W″` is the connected two-point function in the background `φ`, the full propagator; `Γ″` is the full inverse propagator. At tree level it is `S″`. In a field theory `Γ″` is the operator `δ²Γ/δφ(x)δφ(y)`, whose Fourier transform at `φ = 0` is `p² + m² − Σ(p²)` with the self-energy `Σ` of [§3.3.2](#332-one-particle-irreducibility). Its zero is the pole of the propagator, the physical mass, which is how [Chapter 5](05-phi4-renormalization.md) fixes the mass counterterm.

**Example 3.12** (The curvature of Γ is the inverse propagator). The program compares second differences of `Γ` with the reciprocal variance at the corresponding source:

```text
--- Example 3.12: The curvature of Gamma is the inverse propagator
phi = 0.0: Gamma''(phi) = 1.332425   1/W''(J) = 1/(<x^2>_J - <x>_J^2) = 1.332425   S''(phi) = 1.000000
phi = 1.0: Gamma''(phi) = 1.668020   1/W''(J) = 1/(<x^2>_J - <x>_J^2) = 1.668020   S''(phi) = 1.500000
perturbative Gamma''(0) = 1 + lam/2 - 5 lam^2/12 at lam = 1: 1.083333
```

At `φ = 0` the curvature is `1.332` against the classical 1: the interaction stiffens the field, a positive mass shift. The perturbative `1 + λ/2 − 5λ²/12 = 1.083` is far off at `λ = 1`.

#### Γ Is Convex

`W″(J)` is a variance and positive for every `J`, so `Γ″(φ) > 0` for every `φ`: the effective action is convex whatever the classical action looks like. For a double well, `S = −x²/2 + λx⁴/4!`, with two minima at `±√(6/λ)` and a hump between, this is striking. `Γ(φ)` is the cheapest way to hold the *average* at `φ`. Between the wells the cheapest way is not to sit on the hump but to occupy both wells with suitable weights. The effective potential is the true landscape after averaging the shaking, and the shaking removes every dip that a mixture can undercut.

**Example 3.13** (Γ is convex even when S is not). For `λ = 0.5` the program transforms the double well with its own quadrature and compares second differences of `Γ` with `1/W″`:

```text
--- Example 3.13: Gamma is convex even when S is not
double well S = -x^2/2 + lam x^4/4!, lam = 0.5: minima at x = +-sqrt(6/lam) = +-3.4641
   phi    S''(phi)   Gamma''(phi)   Gamma(phi) - Gamma(0)   S(phi) - S(0)
   0.0000 -1.0000    0.093707       +0.000000              +0.000000
   1.0000 -0.7500    0.102151       +0.047523              -0.479167
   2.0000 +0.0000    0.139155       +0.199373              -1.666667
   3.0000 +1.2500    0.321065       +0.499522              -2.812500
   3.4641 +2.0000    0.874547       +0.738568              -3.000000
   4.5000 +4.0625    3.963327       +2.553774              -1.582031
```

`S″ < 0` for `|φ| < 2`, yet `Γ″ > 0` everywhere. Its smallest value, `0.094` at the origin, is the reciprocal of a large variance, `⟨x²⟩ ≈ 10.7`: with no source the field sits in either well, near `x² = 12`. At the classical minimum `φ = 3.4641`, `Γ` lies `0.74` above `Γ(0)`, close to `ln 2 = 0.69`. Holding the mean at 0 lets the field use both wells; holding it at one minimum confines it to one, an entropy cost `ln 2`. In infinite volume that cost becomes negligible next to the volume, and `Γ` turns flat between the minima, the Maxwell construction of [§8.3.2](08-effective-potential.md#832-the-flat-bottom).

#### Exercises

**Exercise 3.12.** Show that the Legendre transform of `W = ½JᵀGJ` is `Γ = ½φᵀAφ` with `A = G⁻¹`, and check `zero_dim_effective_action(0.7, 0.0)`.

<details><summary>Answer</summary>

`φ = GJ`, so `J = Aφ` and `Γ = φᵀAφ − ½φᵀAφ = ½φᵀAφ`: for a free theory `Γ = S`. The module returns `Γ = 0.245` and `J = 0.7`.

</details>

**Exercise 3.13.** Differentiate `Γ″(φ(J)) = 1/W″(J)` once more to show `Γ‴ = −W‴/W″³`, and check it at `λ = 1`, `J = 0.8`.

<details><summary>Answer</summary>

The left side gives `Γ‴W″`, the right side `−W‴/W″²`. The program finds `Γ‴ = 0.38116` from `Γ` and `−W‴/W″³ = 0.38114` from `W`: the vertex is the connected three-point function with its legs removed.

</details>

**Exercise 3.14.** A student argues that the double well's `Γ` has two minima, because `Γ = S + (small corrections)`. What is wrong, and when is the argument nearly right?

<details><summary>Answer</summary>

Where `S″ < 0` the corrections are not small; the one-loop term `ln S″` of [§3.4.1](#341-loops-count-powers-of-ħ) is not even real. Convexity is exact. The argument is nearly right when tunnelling is suppressed, at small `ħ` or large volume: then `Γ` is nearly flat between the wells and close to `S + (ħ/2) ln S″` near each minimum.

</details>

### 3.3.2 One-Particle Irreducibility

A diagram is *one-particle irreducible* (1PI) if it stays connected when any single internal line is cut. This section shows that the Taylor coefficients of `Γ` are the 1PI diagrams with their legs removed, and that `W` is rebuilt from them as trees.

#### Self-Energy and the Geometric Series

Let the *self-energy* `Σ` be the sum of 1PI two-point diagrams without their two external propagators. Every connected two-point diagram is a chain, line–insertion–line–insertion–…, because a reducible diagram has a line whose cutting leaves two parts, each again a chain. Summing,

    G = G₀ + G₀ΣG₀ + G₀ΣG₀ΣG₀ + … = 1/(G₀⁻¹ − Σ),     Γ⁽²⁾ = 1/G = G₀⁻¹ − Σ.

This is the Dyson equation; in zero dimensions `Γ⁽²⁾ = 1 − Σ`. Watch the sign. The weight is `e^{−S}`, so the action's `+λx⁴/4!` gives the diagram factor `−λ`, while `Γ` enters like `S`. Hence for `n ≥ 3` the coefficient `Γ⁽ⁿ⁾` is *minus* the sum of amputated 1PI diagrams, and `Γ⁽⁴⁾` starts at `+λ` while the cross is `−λ`.

**Example 3.14** (The self-energy and the geometric series). The program sums the 1PI two-point diagrams, inverts `1 − Σ` as a series, and compares with `zero_dim_series`:

```text
--- Example 3.14: The self-energy and the geometric series
1PI two-point diagrams: Sigma = -1/2 lam + 5/12 lam^2
G2 = 1/(1 - Sigma) = 1 - 1/2 lam + 2/3 lam^2   (cactus = Sigma_1^2 = 1/4)
Gamma2 = 1 - Sigma = 1 + 1/2 lam - 5/12 lam^2;  exact 1/G2: 1 + 1/2 lam - 5/12 lam^2
```

The 1PI diagrams are the tadpole and, at second order, the double scoop and the sunset, `5/12`. The geometric series supplies the reducible cactus, `Σ₁² = 1/4`. In field theory only the sunset depends on the momentum flowing through it, which makes it the first diagram to renormalize the field itself, as [Chapter 5](05-phi4-renormalization.md) notes.

#### Amputation and the Four-Point Vertex

Two more derivatives of `Γ″ = 1/W″` (Exercise 3.13 did the first) give

    Γ⁗ = −W⁗/W″⁴ + 3W‴²/W″⁵,     so at φ = 0:  Γ⁽⁴⁾ = −G_c^{(4)} / (G_c^{(2)})⁴,

since symmetry makes `W‴` vanish there. Each external point of `G_c^{(4)}` hangs on a full propagator; dividing by four of them *amputates* the legs and leaves the vertex itself, without the corrections that merely dress the incoming and outgoing particles.

**Example 3.15** (Amputation: the four-point vertex). The program compares the connected, the 1PI and the amputated exact series, then computes `Γ⁽⁴⁾` at `λ = 0.1` from fourth differences of `Γ` and from the moments:

```text
--- Example 3.15: Amputation: the four-point vertex
connected four-point diagrams: G4 = -lam + 7/2 lam^2
1PI (amputated) four-point diagrams: -lam + 3/2 lam^2  ->  Gamma4 = -(1PI) = lam - 3/2 lam^2
-G4/G2^4 from the exact series: lam - 3/2 lam^2
lam = 0.1: Gamma''''(0) by differences of Gamma 0.08872;  -G4/G2^4 from moments 0.08872
  series lam - 3/2 lam^2 + 21/4 lam^3 - 45/2 lam^4: to lam^2 0.08500, to lam^3 0.09025, to lam^4 0.08800
```

The connected `7/2` is three bubbles and four leg tadpoles, `3·½ + 4·½`. The 1PI diagrams are the bubbles alone, and amputation removes the leg tadpoles, which are first-order self-energies on a leg. At `λ = 0.1` both numerical routes give `0.08872`, and the exact series brackets it: `0.08500`, `0.09025`, `0.08800` through `λ²`, `λ³`, `λ⁴`, with growing coefficients, a first sight of [§3.4.2](#342-the-series-is-asymptotic). The bubble's four-dimensional loop integral diverges logarithmically ([Chapter 4](04-loops-regularization.md)).

#### Trees of Γ Rebuild W

Take `Γ` as if it were a classical action, with propagator `1/Γ″` and vertices `−Γ⁽ⁿ⁾`, and draw only *trees*, diagrams without loops. Their sum is the exact `W`. The reason is the Legendre transform itself. At tree level `∫dx e^{−S + Jx}` is dominated by the classical solution `S′(x_c) = J`, and `W_tree = Jx_c − S(x_c)` is the transform of `S`. Solving `S′(x) = J` by iteration, `x = J − (λ/6)x³ = J − (λ/6)J³ + …`, grafts one vertex onto the branches at each step: the iteration *is* the sum of trees. Since `W` is the transform of `Γ`, it is the sum of trees of `Γ`. The full quantum theory is the classical theory of `Γ`; that is the sense in which `Γ` is the *quantum action*, with all the loops hidden in its vertices.

At `φ = 0`, two more derivatives of the Legendre relations give the six-point function

    G_c^{(6)} = −Γ⁽⁶⁾ (G_c^{(2)})⁶ + 10 (Γ⁽⁴⁾)² (G_c^{(2)})⁷:

one 1PI six-point vertex with six legs, plus two four-point vertices joined by one line, with 10 ways to split six legs into two triples. The first 1PI six-point diagram is the triangle, a loop of three vertices each with two legs: 15 ways to pair the legs, one cyclic arrangement, `S = 1`, so `Γ⁽⁶⁾ = −(−λ)³·15 = 15λ³`.

**Example 3.16** (Trees of Γ rebuild W: the six-point function). The program computes the sixth cumulant from exact moments and compares with the tree formula:

```text
--- Example 3.16: Trees of Gamma rebuild W: the six-point function
connected six-point function (cumulant from exact moments): 10 lam^2 - 80 lam^3 + ...
trees: -Gamma6 G2^6 + 10 Gamma4^2 G2^7 = 10 lam^2 - 80 lam^3 + ...  (Gamma6 = 15 lam^3 + ...)
```

Both give `10λ² − 80λ³`. At `λ²` the six-point function is a pure tree, two crosses joined by a line. At `λ³` the tree term gives `−65λ³` (loop corrections on its vertices and lines) and the triangle `−15λ³`.

#### Three Routes to the Same Coefficients

The table collects the diagrams through second order, signs `(−1)ⁿ` included, with `Γ⁽⁴⁾ = −(1PI)`:

| quantity | λ¹ | λ² |
|---|---|---|
| `W(0)` | figure-eight `−1/8` | dumbbell `1/16` + basketball `1/48` = `1/12` |
| `G_c^{(2)}` | tadpole `−1/2` | cactus `1/4` + double scoop `1/4` + sunset `1/6` = `2/3` |
| `G_c^{(4)}` | cross `−1` | bubbles `3·½` + leg tadpoles `4·½` = `7/2` |
| `Γ⁽²⁾ = 1 − Σ` | `+1/2` | `−`(double scoop `1/4` + sunset `1/6`) = `−5/12` |
| `Γ⁽⁴⁾` | `1` | `−3/2` (bubbles only) |

Three independent routes give these numbers: the program's enumeration of Wick pairings, classified by graph algorithms; the exact series of `zero_dim_series`, with logarithm, division and the Legendre relations done in rational arithmetic; and quadrature by `zero_dim_w` at eight couplings between 0.002 and 0.016, followed by a least-squares fit of a degree-5 polynomial.

**Example 3.17** (Three routes to the same coefficients).

```text
--- Example 3.17: Three routes to the same coefficients
coefficients of lam^0, lam^1, lam^2: diagrams | exact series | quadrature fit (8 lams in [0.002, 0.016])
  W       0, -1/8, 1/12    | 0, -1/8, 1/12    | 0, -0.125000, +0.083333
  G2      1, -1/2, 2/3     | 1, -1/2, 2/3     | 1, -0.500000, +0.666666
  G4      0, -1, 7/2       | 0, -1, 7/2       | 0, -1.000000, +3.499977
  Gamma2  1, 1/2, -5/12    | 1, 1/2, -5/12    | 1, +0.500000, -0.416666
  Gamma4  0, 1, -3/2       | 0, 1, -3/2       | 0, +1.000000, -1.499988
```

The first two columns agree fraction for fraction, and the fits agree with them to better than `10⁻⁴`: perturbation theory checked by its own rules, by the integral it approximates, and by numbers that know nothing about either. A fit has a limited depth of field: on a window ten times wider the neglected powers, whose coefficients grow like `n!`, would contaminate even the low coefficients.

#### Exercises

**Exercise 3.15.** Derive `Γ⁗ = −W⁗/W″⁴ + 3W‴²/W″⁵`.

<details><summary>Answer</summary>

Differentiate `Γ‴ = −W‴W″^{−3}` with respect to `J` and divide by `φ′(J) = W″`: `Γ⁗ = [−W⁗W″^{−3} + 3W‴²W″^{−4}]/W″`.

</details>

**Exercise 3.16.** Solve `S′(x) = J` to order `λ²` and show that `W_tree = J²/2 − λJ⁴/24 + λ²J⁶/72 + …`. Which number of Example 3.16 does the last term reproduce?

<details><summary>Answer</summary>

`x = J − λJ³/6 + λ²J⁵/12`, and `dW_tree/dJ = x_c` integrates to the stated series. `6!/72 = 10`: the `10λ²` of the six-point function, two crosses joined by a line.

</details>

**Exercise 3.17.** Extend the table to `λ³` for `W(0)`, and check against the quadrature fit.

<details><summary>Answer</summary>

The exact series gives `−11/96 = −0.114583`; the fit gives `−0.1146`. The four connected three-vertex vacuum diagrams have `1/S = 1/48` (a triangle with doubled edges), `1/48` (a triangle with a self-loop at each corner), `1/32` (self-loop, double line, double line, self-loop) and `1/24` (two vertices joined by three lines whose remaining legs meet at a third vertex with a self-loop), summing to `11/96`, with the sign `(−1)³`.

</details>

## 3.4 The Loop Expansion and the Limits of Perturbation Theory

Sorting diagrams by their number of loops instead of their power of the coupling turns out to be more physical: it is an expansion in `ħ` about classical physics, and at each order it gives a closed function of the background field. Neither sorting gives a convergent series. This sub chapter derives the loop expansion, shows why the coupling series diverges, and traces the divergence to a saddle point at negative coupling, the zero-dimensional ancestor of an instanton.

### 3.4.1 Loops Count Powers of ħ

Restoring `ħ` costs nothing in zero dimensions and makes the classical limit visible.

#### Restoring ħ

With `ħ` the weight is `e^{−(S − Jx)/ħ}`:

    Z(J) = ∫ dx/√(2πħ) e^{−(S(x) − Jx)/ħ},     W(J) = ħ ln Z(J).

The quadratic exponent `x²/(2ħ)` makes the propagator `ħ`; each vertex carries `−λ/ħ` and each source `J/ħ`. A connected diagram of `ln Z` with `I` internal lines, `V` vertices and `E` external lines has `I + E` propagators and `V + E` inverse powers, so it carries

    ħ^{I − V} = ħ^{L − 1},     L = I − V + 1,

where `L` is the number of independent loops: a connected graph on `V` vertices needs `V − 1` lines to form a tree, and every further line closes a loop. With the `ħ` of `W = ħ ln Z`, an `L`-loop diagram contributes `ħ^L` to `W`. Trees survive as `ħ → 0`; they are classical physics, the solution of the field equation with a source ([§3.3.2](#332-one-particle-irreducibility)). Each loop is a quantum fluctuation costing one `ħ`. The classical limit is the Euclidean form of the stationary-phase limit of the advanced quantum mechanics book, §8.4.1: the integral is dominated by the classical path, with Gaussian fluctuations of width `√ħ`.

**Example 3.18** (Loops count powers of ħ). The program lists lines, vertices and loops for the diagrams of Example 3.4, and tests `W(0) = −λħ²/8 + …`, the two-loop figure-eight, with `zero_dim_w(lam, 0.0, hbar)`:

```text
--- Example 3.18: Loops count powers of hbar
  diagram           E   I  V   L = I - V + 1   weight in W[J]
  figure-eight      0   2  1        2          hbar^2
  tadpole           2   1  1        1          hbar^1
  cross             4   0  1        0          hbar^0
  dumbbell          0   4  2        3          hbar^3
  basketball        0   4  2        3          hbar^3
  cactus            2   3  2        2          hbar^2
  double scoop      2   3  2        2          hbar^2
  sunset            2   3  2        2          hbar^2
  s-channel bubble  4   2  2        1          hbar^1
  leg tadpole       4   2  2        1          hbar^1
W(J = 0) at small hbar: W/hbar^2 -> -lam/8 (the two-loop figure-eight)
  hbar = 0.1    W/hbar^2 = -0.11762510   -1/8 + hbar/12 = -0.11666667
  hbar = 0.01   W/hbar^2 = -0.12417790   -1/8 + hbar/12 = -0.12416667
  hbar = 0.001  W/hbar^2 = -0.12491678   -1/8 + hbar/12 = -0.12491667
```

The cross is a tree, the tadpole and the bubbles one-loop, the sunset, double scoop and cactus two-loop. Loops and powers of the coupling differ in general: `4V = 2I + E` for `φ⁴` gives `L = V − E/2 + 1`, so the six-point tree of Example 3.16 has two vertices and no loop. At `J = 0` the substitution `x = √ħ y` makes `ħ` and `λ` enter only through `λħ`, which the program confirms as `W(λ, ħ)/ħ = W(λħ, 1)`. `W/ħ²` approaches `−1/8 + ħ/12`, the figure-eight plus the three-loop dumbbell and basketball.

#### The Saddle-Point Expansion of Γ

Expand `W(J)` about the classical solution `S′(x_c) = J`. To second order, `S − Jx ≈ S(x_c) − Jx_c + ½S″(x_c)(x − x_c)²`, and the Gaussian integral divided by `√(2πħ)` gives `S″^{−1/2}`:

    W(J) = J x_c − S(x_c) − (ħ/2) ln S″(x_c) + O(ħ²).

The tree term is the Legendre transform of `S`. Transforming back, `Γ(φ) = max_J [Jφ − W(J)]`; the bracket is stationary at the maximum, so a change `ħW₁` of `W` changes `Γ` by `−ħW₁` at the classical source, where `x_c = φ`. Hence

    Γ(φ) = S(φ) + (ħ/2) ln S″(φ) + ħ² [S⁗/(8S″²) − S‴²/(12S″³)] + O(ħ³).

In field theory `S″` is the operator `−∂² + V″(φ)` and the one-loop term is `(ħ/2) Tr ln(−∂² + V″(φ))`, the Coleman–Weinberg potential of [§8.1.2](08-effective-potential.md#812-the-one-loop-potential). For the two-loop term, expand about `φ`: the fluctuation has propagator `ħ/S″(φ)` and vertices `−S‴(φ)y³/3!` and `−S⁗(φ)y⁴/4!`. The two-loop vacuum diagrams of `W` are the figure-eight with a quartic vertex (`S = 8`), the sunset of two cubic vertices joined by three lines (`S = 12`), and the *barbell*, two cubic vertices each with a self-loop joined by one line (`S = 8`). The barbell is reducible, and the Legendre transform removes it as it removed the cactus; the two 1PI diagrams make the bracket.

**Example 3.19** (The loop expansion of Γ by numerical Legendre transform). At `φ = λ = 1`, `S″ = 3/2` and `S‴ = S⁗ = 1`, so the two-loop coefficient is `1/18 − 1/40.5 = 5/162`. The program runs `zero_dim_effective_action(1.0, 1.0, hbar)` at four `ħ` and peels off the orders:

```text
--- Example 3.19: The loop expansion of Gamma by numerical Legendre transform
phi = 1, lam = 1: S = 0.54166667, one-loop (1/2) ln S'' = 0.20273255, two-loop coefficient 5/162 = 0.03086420
  hbar = 0.1000: Gamma = 0.56225511, (Gamma - S)/hbar = 0.205884, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03152
  hbar = 0.0500: Gamma = 0.55188132, (Gamma - S)/hbar = 0.204293, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03121
  hbar = 0.0250: Gamma = 0.54675438, (Gamma - S)/hbar = 0.203509, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03104
  hbar = 0.0125: Gamma = 0.54420566, (Gamma - S)/hbar = 0.203119, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03095
  Richardson 2 c(0.0125) - c(0.025) = 0.030867
```

`(Γ − S)/ħ` approaches `½ ln S″ = 0.2027`, the deviation halving with `ħ`. The next ratio approaches `5/162` linearly, and one Richardson step, `2c(ħ) − c(2ħ)` (the computational-physics book, §1.3.2), gives `0.030867`, within `3 × 10⁻⁶`.

#### One Loop Is a Sum of Rings

Expand the one-loop term in the field. With `S″ = 1 + λφ²/2`,

    ½ ln(1 + λφ²/2) = ½ Σ_{k ≥ 1} ((−1)^{k+1}/k) (λφ²/2)^k.

Each term is a *ring*: a loop of `k` vertices, each with two external legs. Counting rings directly, `(2k)!/(2^k k!)` ways to pair the legs times `(k − 1)!/2` cyclic arrangements gives `Γ⁽²ᵏ⁾ = (−1)^{k+1} λ^k (2k)!/(2^{k+1}k)` at one loop. For `k = 1, 2` there is one arrangement, but the symmetry factor 2 (the tadpole's loop, the bubble's double line) supplies the same `1/2`.

**Example 3.20** (One loop is a sum of rings; two loops at φ = 0). The program compares the Taylor coefficients of `½ ln S″` with the ring count and with earlier values, then expands the two-loop bracket to order `φ²`:

```text
--- Example 3.20: One loop is a sum of rings; two loops at phi = 0
  Gamma^(2k) at one loop: Taylor of (1/2) ln(1 + lam phi^2/2) | ring count (-1)^(k+1) (2k)!/(2^(k+1) k) | known
  2k = 2:    1/2 lam    |    1/2 lam    |    1/2 lam
  2k = 4:   -3/2 lam^2  |   -3/2 lam^2  |   -3/2 lam^2
  2k = 6:     15 lam^3  |     15 lam^3  |     15 lam^3
two loops: S''''/(8S''^2) - S'''^2/(12S''^3) = lam/8 + (-5/24) lam^2 phi^2 + ...  ->  Gamma2 at lam^2: 2! x -5/24 = -5/12
```

The tadpole (`λ/2`), the three bubbles (`−3λ²/2`) and the triangle (`15λ³`) are one term of one function. The `λ²` term of `Γ⁽²⁾` is two-loop: the bracket's `φ²` coefficient `−(1/8 + 1/12)λ²` times `2!` is `−5/12`, the double scoop and the sunset, and its `φ⁰` term `λ/8` is the figure-eight. Each loop order sums infinitely many orders of the coupling into a closed function of the background.

#### Exercises

**Exercise 3.18.** Prove `L = I − V + 1` for a connected graph and derive `L = V − E/2 + 1` for `φ⁴`.

<details><summary>Answer</summary>

Start from `V` isolated vertices. A line joining two components reduces their number by one; a line inside a component closes a loop. Connecting all takes `V − 1` lines, so `I − V + 1` close loops. Four legs per vertex: `4V = 2I + E`, so `I = 2V − E/2` and `L = V − E/2 + 1`.

</details>

**Exercise 3.19.** At `λ = 1`, `Γ(0) = −ln Z(1) = 0.084557`. Compare with the loop expansion at `φ = 0`: two loops `λ/8`, three loops `λ/8 − λ²/12`.

<details><summary>Answer</summary>

At `φ = 0` the one-loop term vanishes. Two loops give `0.125`, three `0.0417`: the orders overshoot alternately and do not settle, an asymptotic series used far outside its useful range.

</details>

### 3.4.2 The Series Is Asymptotic

The partial sums of every series in this chapter first approach the exact value and then run away.

#### Factorial Growth

From `(4n + 3)!!/(4n − 1)!! = (4n + 3)(4n + 1)`,

    |c_{n+1}/c_n| = (4n + 3)(4n + 1) / (24(n + 1)) → 2n/3.

In a convergent series this ratio tends to the inverse radius of convergence. Here it grows without bound, so the terms `c_nλⁿ` eventually grow for any `λ ≠ 0`: the radius of convergence is zero. Stirling gives `|c_n| ≈ (2/3)ⁿ n!/(√2 π n)` (the quantum field theory book, §5.4.2); the quantum mechanics book met the same disease in the anharmonic oscillator, §11.2.2 (Bender and Wu 1969). What grows is the number of diagrams, `(4n − 1)!!` pairings, each worth about 1.

**Example 3.21** (Factorial growth of the coefficients).

```text
--- Example 3.21: Factorial growth of the coefficients
   n    |c_n|              (2/3)^n n!/(sqrt2 pi n)   |c_(n+1)/c_n|   (4n+3)(4n+1)/(24(n+1))   2n/3
    5   6.852108e-01     7.113610e-01                 3.3542          3.3542                  3.3333
   10   1.390097e+03     1.416399e+03                 6.6780          6.6780                  6.6667
   20   8.157055e+12     8.233881e+12                13.3393         13.3393                 13.3333
  100   5.157017e+137     5.166696e+137                66.6679         66.6679                 66.6667
```

At `n = 100` the coefficient is `5 × 10¹³⁷` and the ratio `66.6679` differs from `2n/3` by `0.0012`. The estimate approaches the exact values like `1 − 3/(16n)`; [§3.4.3](#343-instantons-and-large-orders) shows that this correction is the first-order coefficient `c₁ = −1/8` reappearing in the large orders.

#### Optimal Truncation

A series is *asymptotic* if at fixed order `N` the error of `S_N = Σ_{n≤N} c_nλⁿ` vanishes faster than `λ^N` as `λ → 0`. Convergence would promise instead that at fixed `λ` the error vanishes as `N → ∞`; an asymptotic series keeps the first promise and breaks the second. The terms shrink while `2nλ/3 < 1`, so the smallest sits near

    N* ≈ 3/(2λ),

and *optimal truncation* there leaves an error of about that term, `e^{−N*}/√(πN*)` by Stirling: `e^{−3/(2λ)}` up to a power of `λ`. The module sums the series in `zero_dim_partial_sums`:

```python
def zero_dim_partial_sums(lam, nmax):
    vals, acc = [], 0.0
    for n in range(nmax + 1):
        dfact = float(np.prod(np.arange(4 * n - 1, 0, -2, dtype=float)))
        acc += (-lam / 24.0) ** n * dfact / math.factorial(n)
        vals.append(acc)
    return np.array(vals)
```

**Example 3.22** (Optimal truncation).

```text
--- Example 3.22: Optimal truncation
lam = 1: partial sums N = 0..6: 1.0000 0.8750 0.9661 0.8408 1.0954 0.4102 2.7085  (exact 0.9189)
lam = 1: best partial sum N = 1, 0.8750, relative error 4.8%
lam = 0.2: best N = 7 (3/(2 lam) = 7.5), error 5.52e-05 < next term 1.11e-04; e^(-3/(2 lam)) = 5.53e-04; N = 60 error 8.7e+26
  Z(0.2) = 0.97791537, S_7 = 0.97786016
lam = 0.1: best N = 15 (3/(2 lam) = 15.0), error 2.18e-08 < next term 4.43e-08; e^(-3/(2 lam)) = 3.06e-07; N = 60 error 6.8e+08
```

At `λ = 0.1` optimal truncation at `N = 15` leaves `2 × 10⁻⁸`, yet the 60th partial sum is off by `7 × 10⁸`. At `λ = 0.2` the best is `S₇ = 0.97786016` against `0.97791537`. At `λ = 1` the best is the first-order `0.8750`, 4.8% low, and no partial sum is good to better than 4%. The printed `e^{−3/(2λ)}` sit ten to fourteen times above the errors: the factor `1/√(πN*)` accounts for 5 to 7, and the error is about half the next term. A navigator adding ever less reliable bearings to a fix improves it at first and then spoils it.

#### Why the Error Is Below the First Omitted Term

In Example 3.22 the best error lies below the first omitted term. That is not true of every alternating asymptotic series; here it follows from positivity. Substitute `t = x⁴/24`, with `dx = 24^{1/4}t^{−3/4}dt/4` and both signs of `x`:

    Z(λ) = ∫₀^∞ dt ρ(t) e^{−λt},     ρ(t) = (24^{1/4}/(2√(2π))) t^{−3/4} e^{−√(6t)} ≥ 0.

`Z` is the Laplace transform of a positive density, a *completely monotone* function. Taylor's theorem with the Lagrange remainder gives, for `u = λt ≥ 0`,

    e^{−u} − Σ_{k ≤ N} (−u)^k/k! = (−1)^{N+1} e^{−ξ} u^{N+1}/(N + 1)!,     0 ≤ ξ ≤ u:

the sign `(−1)^{N+1}`, and a size below the first omitted term. Integrating against `ρ ≥ 0` keeps both. So the partial sums alternate around `Z` and `|Z − S_N| < |c_{N+1}|λ^{N+1}`. (Since `ρ` is itself completely monotone, `Z` is even a Stieltjes function, but the bound needs only `ρ ≥ 0`.)

**Example 3.23** (Why the error is below the first omitted term). The program checks the Laplace form at `λ = 1` and the alternation and bound for every `N ≤ 20` at `λ = 0.2`:

```text
--- Example 3.23: Why the error is below the first omitted term
Laplace form: int_0^inf rho(t) e^(-t) dt = 0.9189189059;  Z(1) = 0.9189189059
lam = 0.2, N = 0..20: sign of S_N - Z alternates as (-1)^N: yes;  |S_N - Z| < |next term| for all N: yes
  |S_N - Z| / |next term| at N = 1, 7, 15: 0.800 0.499 0.328
```

The error is 0.80 of the next term at `N = 1`, 0.50 at the optimum `N = 7`, and 0.33 at `N = 15`. Near the optimum successive terms are nearly equal and opposite, so `Z` sits halfway between successive partial sums.

#### Exercises

**Exercise 3.20.** At `λ = 0.2`, which partial sum of `Z` is closest to the exact value?

<details><summary>Answer</summary>

`N = 7`: `0.97786016` against `Z(0.2) = 0.97791537`, consistent with `N* ≈ 3/(2λ) = 7.5`.

</details>

**Exercise 3.21.** Show that `|c_{n+1}/c_n| = (4n + 3)(4n + 1)/(24(n + 1))`, and compare with `2n/3` at `n = 100`.

<details><summary>Answer</summary>

`(4n + 3)!!/(4n − 1)!! = (4n + 3)(4n + 1)`, `24^{n+1}/24ⁿ = 24`, `(n + 1)!/n! = n + 1`. At `n = 100`, `403·401/2424 = 66.6679` against `66.6667`.

</details>

**Exercise 3.22.** Estimate the smallest term at `λ = 0.1` from `e^{−N*}/√(πN*)` and compare with the exact one.

<details><summary>Answer</summary>

`e^{−15}/√(15π) = 4.456 × 10⁻⁸` against `|c₁₅|(0.1)¹⁵ = 4.425 × 10⁻⁸`, within 0.7%. The optimal error of Example 3.22, `2.18 × 10⁻⁸`, is half of it.

</details>

### 3.4.3 Instantons and Large Orders

The growth `(2/3)ⁿ n!` and the floor `e^{−3/(2λ)}` both come from a saddle point that exists only at negative coupling.

#### Dyson's Argument and the Negative-Coupling Saddle

Dyson (1952) explained the divergence without computing a coefficient. If the series converged in a disc, `Z` would be analytic at small negative `λ`. But there the integrand `e^{−x²/2 + |λ|x⁴/24}` grows without bound: the potential is a well with a rim beyond which it falls forever. So `Z` cannot be analytic at `λ = 0`.

Write `λ = −g`. The action `S = x²/2 − gx⁴/24` has saddles on the rim:

    x_s² = 6/g,     S(x_s) = 3/(2g),     S″(x_s) = −2.

Continuing `Z` from positive `λ` through the upper half plane rotates the integration contour, which then passes over the saddles along their steepest-descent direction and picks up only half of each Gaussian. The two saddles give

    Im Z(−g + i0) ≈ −2 · ½ · (1/√(2π)) √(2π/|S″|) e^{−S(x_s)} = −e^{−3/(2g)}/√2.

In quantum mechanics the imaginary part of a metastable energy is half the tunnelling decay rate, and the saddle is the *bounce* or *instanton* (the advanced quantum mechanics book treated the double-well instanton in §7.4.3). The Bessel form makes the continuation exact. With `λ = −g + i0`, `z = 3/(4λ) = we^{−iπ}`, `w = 3/(4g)`, and the continuation formula `K_ν(we^{−iπ}) = e^{iπν}K_ν(w) + iπI_ν(w)` (NIST Digital Library of Mathematical Functions, §10.34), together with `λ^{−1/2} = −ig^{−1/2}`, gives

    Im Z(−g + i0) = −(1/√2) √(3/(2πg)) e^{−3/(4g)} K_{1/4}(3/(4g)) = −Z(g) e^{−3/(2g)} / √2.

The imaginary part at negative coupling is the function at positive coupling times the instanton factor.

**Example 3.24** (Negative coupling: the saddle and the imaginary part). The program evaluates the Bessel formula just above the negative axis, `λ = g e^{i(π − 10⁻¹³)}`, and compares with the identity and the saddle estimate:

```text
--- Example 3.24: Negative coupling: the saddle and the imaginary part
S(x) = x^2/2 - g x^4/24, g = 0.1: saddles at x = +-sqrt(6/g) = +-7.7460, S = 15.0000 = 3/(2g), S'' = -2
   g      Im Z(-g + i0), continued Bessel   -Z(g) e^(-3/(2g))/sqrt2   saddle -e^(-3/(2g))/sqrt2
   0.1   -2.13776215e-07                  -2.13776214e-07             -2.16305605e-07
   0.2   -3.82452639e-04                  -3.82452639e-04             -3.91089709e-04
   0.5   -3.35123523e-02                  -3.35123523e-02             -3.52047737e-02
   1.0   -1.44984130e-01                  -1.44984130e-01             -1.57776849e-01
```

The continued function and the identity agree to eight digits. The saddle estimate lacks the factor `Z(g) → 1`: it is 1.2% high at `g = 0.1` and 8.8% at `g = 1`. The imaginary part, `2 × 10⁻⁷` at `g = 0.1`, is invisible at every order of perturbation theory, because `e^{−3/(2g)}` has a Taylor series of zeros.

#### A Dispersion Relation for the Coefficients

`Z` is analytic in the plane cut along `λ < 0`, vanishes like `λ^{−1/4}` at infinity, and its asymptotic expansion holds up to the cut. Cauchy's formula for `Z/λ^{n+1}` on a keyhole contour then has three parts: the large circle contributes nothing, the small circle around the origin gives `c_n`, and the banks of the cut give the discontinuity `2i Im Z(−g + i0)`. Exactly,

    c_n = ((−1)ⁿ / (π√2)) ∫₀^∞ dg Z(g) e^{−3/(2g)} g^{−n−1}.

At large `n` the integrand peaks at `g ≈ 3/(2n)`, where `Z ≈ 1`, and `∫₀^∞ g^{−n−1}e^{−3/(2g)}dg = (2/3)ⁿ(n − 1)!`:

    c_n ≈ (−1)ⁿ (2/3)ⁿ (n − 1)! / (π√2),

the estimate of [§3.4.2](#342-the-series-is-asymptotic). The `(2/3)ⁿ` is `1/S(x_s)` per order at `g = 1`; the `n!` is the Gamma function of the integral. Expanding `Z(g) = Σ_k c_k g^k` inside gives the corrections, `c_n/c_n^{lead} ≈ Σ_k c_k(3/2)^k(n − 1 − k)!/(n − 1)!`: the low orders reappear in the high ones, a first glimpse of what is called *resurgence*.

**Example 3.25** (The coefficients from the discontinuity). The program evaluates the dispersion integral by quadrature, with `kve` to avoid overflow:

```text
--- Example 3.25: The coefficients from the discontinuity
   n   from Im Z (dispersion)     exact c_n                 leading saddle (-1)^n (2/3)^n (n-1)!/(pi sqrt2)
   1   -1.2500000000e-01        -1.2500000000e-01         -1.500527e-01
   2   +9.1145833333e-02        +9.1145833333e-02         +1.000351e-01
   3   -1.2532552083e-01        -1.2532552083e-01         -1.333802e-01
   5   -6.8521075779e-01        -6.8521075779e-01         -7.113610e-01
  10   +1.3900969422e+03        +1.3900969422e+03         +1.416399e+03
  20   +8.1570547384e+12        +8.1570547384e+12         +8.233881e+12
n = 20: c_n / leading = 0.990670;  1 - (1/8)(3/2)/(n-1) = 0.990132
  with c_0..c_4 of Z itself: sum_k c_k (3/2)^k (n-1-k)!/(n-1)! = 0.990672
```

The integral reproduces the exact fractions to every printed digit, from `c₁` to `c₂₀ = 8.2 × 10¹²`. The leading term is 20% high at `n = 1` and 1% high at `n = 20`; the first correction is the figure-eight `c₁ = −1/8` at work, and `c₁` through `c₄` reproduce the ratio `0.990670` to `2 × 10⁻⁶`. In field theory the same reasoning (Lipatov for fields, Bender and Wu for the anharmonic oscillator) ties large orders to classical Euclidean solutions at negative coupling; Zinn-Justin's book develops it, and [§11.3](11-anomalies-instantons.md#113-instantons) meets the instantons of quantum mechanics and gauge theories, with a non-perturbative factor beyond every order ([§11.3.3](11-anomalies-instantons.md#1133-beyond-every-order)).

#### What Perturbation Theory Cannot See

The best accuracy of the coupling series, about `e^{−3/(2λ)}`, is limited by exactly the effect it cannot represent, and no precision of arithmetic lowers that floor. At strong coupling there is no useful truncation at all: at `λ = 1` no partial sum of `Z` is good to better than 4%, and `Γ` is not "`S` plus small corrections". It must be computed another way: by an exact Legendre transform, which keeps it convex ([§8.3.1](08-effective-potential.md#831-why-the-exact-γ-is-convex)), or by Monte Carlo on a lattice ([Chapter 12](12-lattice-field-theory.md)).

The loop expansion fails more gracefully. In a background `φ` the fluctuations feel the coupling `S⁗/S″² = λ/(1 + λφ²/2)²`, the combination in the two-loop bracket: a large background stiffens them and weakens their interaction.

**Example 3.26** (Strong coupling: the loop expansion against the exact Γ). At `λ = ħ = 1` the program compares the exact `Γ(φ)` with the classical, one-loop and two-loop approximations:

```text
--- Example 3.26: Strong coupling: the loop expansion against the exact Gamma
lam = 1, hbar = 1:
   phi  exact Gamma           S   S + 1 loop  S + 1 + 2 loops   lam/S''^2
   0.0    0.084557    0.000000    0.000000     0.125000        1.0000
   1.0    0.777165    0.541667    0.744399     0.775263        0.4444
   2.0    3.218398    2.666667    3.215973     3.217516        0.1111
   4.0   19.764998   18.666667   19.765279    19.764993        0.0123
```

At `φ = 0`, where the effective coupling is 1, two loops give `0.125` against `0.0846`. At `φ = 1` they are within `0.002`, at `φ = 2` within `0.001`, and at `φ = 4`, where `λ/S″² = 0.012`, within `6 × 10⁻⁶`. The same theory at the same coupling is strongly coupled near the origin and weakly coupled far from it, which is why [Chapter 8](08-effective-potential.md) can trust the one-loop potential away from the origin and must distrust it near the origin, where it would make `Γ` non-convex ([§8.3.3](08-effective-potential.md#833-where-it-fails-complex-one-loop-potentials)).

#### Exercises

**Exercise 3.23.** Continue to `λ < 0`. Show that `S = x²/2 − |λ|x⁴/24` has saddles at `x² = 6/|λ|` with `S = 3/(2|λ|)`, and explain why this fixes the large-order growth.

<details><summary>Answer</summary>

`S′ = x − |λ|x³/6 = 0` gives `x² = 6/|λ|` and `S = 3/|λ| − 3/(2|λ|) = 3/(2|λ|)`. Tunnelling out of the false vacuum at `x = 0` has rate `∝ e^{−3/(2|λ|)}`, so `Z` has a cut along `λ < 0` with that discontinuity, and the dispersion relation turns it into `c_n ∝ (−1)ⁿ(2/3)ⁿ n!`: the growth is fixed by the instanton action.

</details>

**Exercise 3.24.** Compute `Im Z(−0.05 + i0)` from the identity and compare with the optimal-truncation error at `λ = 0.05`.

<details><summary>Answer</summary>

`−Z(0.05)e^{−30}/√2 = −0.99396 × 9.36 × 10⁻¹⁴/1.414 = −6.58 × 10⁻¹⁴`. Optimal truncation stops near `N* = 30` with an error of order `e^{−30}/√(30π) ≈ 10⁻¹⁴`: the ambiguity of the series and the non-perturbative imaginary part are of the same size.

</details>

**Exercise 3.25.** Why does the loop expansion of Example 3.26 improve at large `φ`, while no truncation of the coupling series of `Z` helps at `λ = 1`?

<details><summary>Answer</summary>

Each loop order resums all orders of `λ`, and the fluctuations about `φ` feel `λ/(1 + λφ²/2)²`, which falls like `φ⁻⁴`. The series of `Z` has the fixed parameter `λ = 1`; its smallest term, `|c₂| = 0.091` (the estimate `e^{−N*}/√(πN*)` with `N* = 3/2` gives 0.10), sets a floor of order 10%.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
- S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985.
- G. Jona-Lasinio, *Relativistic field theories with symmetry-breaking solutions*, Il Nuovo Cimento, 1964.
- F. J. Dyson, *Divergence of perturbation theory in quantum electrodynamics*, Physical Review, 1952.
- C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review, 1969.
- F. W. J. Olver, D. W. Lozier, R. F. Boisvert and C. W. Clark (eds.), *NIST Handbook of Mathematical Functions*, Cambridge University Press, 2010.
