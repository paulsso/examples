# Chapter 3 — Perturbation Theory from the Generating Functional

The quantum field theory book derived the Feynman rules the long way. It built the interaction picture, expanded the time-evolution operator in a Dyson series, normal-ordered products of field operators, proved Wick's theorem by induction, and finally divided by the vacuum amplitude with the Gell-Mann–Low formula. Every step was needed, and every step involved operators that do not commute. This chapter derives the same rules from one formula of [Chapter 1](01-path-integrals.md), the Gaussian integral with a source, and one operation, differentiation. Inside an integral, a field `φ` can be replaced by a derivative `δ/δJ` acting on `e^{∫Jφ}`. Once that is done the interaction can be pulled outside the integral, and what is left is a Gaussian that we can do exactly. Each derivative that strikes a source draws a line, each power of the interaction draws a vertex, and the rest is counting.

The counting is organized by two functions derived from `Z[J]`. The logarithm `W = ln Z` keeps only the *connected* diagrams; in statistical language it is the free energy, and its derivatives are cumulants. The Legendre transform of `W`, the *effective action* `Γ`, keeps only the *one-particle-irreducible* diagrams, those that stay in one piece when any single line is cut. `Γ` is the most useful object in the rest of the book: its second derivative is the full inverse propagator that [Chapter 5](05-phi4-renormalization.md) renormalizes, its fourth derivative is the vertex whose running [Chapter 6](06-renormalization-group.md) follows, and its minimum is the vacuum that [Chapter 8](08-effective-potential.md) looks for. Restoring `ħ` shows that the number of loops in a diagram counts its power of `ħ`, so the "loop expansion" of `Γ` is an expansion about classical physics. And the series it produces does not converge. Its coefficients grow like `n!`, for a reason that has to do with tunnelling, and the best one can do is stop near the smallest term.

All of this is demonstrated on the simplest field theory there is: a single real variable `x` instead of a field, so that the path integral is an ordinary integral, `Z(λ, J) = ∫ dx/√(2π) exp(−x²/2 − λx⁴/4! + Jx)`. Every propagator is 1 and every vertex is `−λ`, so the Feynman expansion turns into pure combinatorics, and every coefficient can be computed in three independent ways: by enumerating the diagrams, by expanding the integral in exact rational arithmetic, and by numerical quadrature. The quantum field theory book used the same integral in its §5.4 to show that the coupling series diverges. Here it is the laboratory for the generating functionals themselves. After this chapter you will be able to derive any Feynman rule from `Z[J]`, find symmetry factors by counting contractions, sort diagrams into connected and one-particle-irreducible ones, compute `Γ` by a numerical Legendre transform, expand it in loops, and say how far a perturbative series can be trusted.

The signature is Euclidean throughout, as in [Chapter 2](02-euclidean-lattice.md): the weight is `e^{−S + Jφ}`, the free propagator is `G = A⁻¹` for `S₀ = ½φAφ`, and in zero dimensions `A = 1`. The coupling is `λφ⁴/4!`. We set `ħ = 1` except in [§3.4.1](#341-loops-count-powers-of-ħ), where it is restored to count loops. The module functions are `zero_dim_action`, `zero_dim_w`, `zero_dim_effective_action`, `zero_dim_series` and `zero_dim_partial_sums` of `qfd.py`; the program `book/examples/ch03.py` prints and checks every number below, and the notebook `ch03-generating-functional.ipynb` plots them.

## 3.1 Feynman Rules by Differentiation

The operator route to Feynman diagrams needs four ideas: time ordering, normal ordering, contraction and the vacuum projection. The path-integral route needs one, the Gaussian integral with a source, plus the rule of calculus that differentiating an exponential brings down its exponent. This sub chapter builds the rules from that rule, counts symmetry factors by brute force, and sets up the zero-dimensional theory used in the rest of the chapter.

### 3.1.1 Sources and the Gaussian Generating Function

A *source* `J` is an external knob coupled linearly to the field. Its value is not physical; it is a bookkeeping device whose derivatives produce correlation functions. This section shows how, first for one variable and then for many.

#### A Moment-Generating Function

Start with one Gaussian variable. Complete the square, `x²/2 − Jx = (x − J)²/2 − J²/2`, and the shifted Gaussian integrates to `√(2π)`:

    Z₀(J) = ∫ dx/√(2π) e^{−x²/2 + Jx} = e^{J²/2}.

Differentiating under the integral sign brings down one `x` for each derivative, so

    ∂ⁿZ₀/∂Jⁿ |_{J=0} = ⟨xⁿ⟩₀,

the `n`-th moment of the unit Gaussian. In probability theory `Z₀(J) = E[e^{JX}]` is called the *moment-generating function* of the random variable `X`, and that is exactly what the generating functional of field theory is: a machine that stores all correlation functions in the Taylor coefficients of one function of the source. Turning the knob `J` tilts the integrand, and how `Z` responds to the tilt, order by order, measures the fluctuations of `x`.

The derivatives of `e^{J²/2}` have a simple structure that foreshadows everything in this chapter. Write the `n`-th derivative as `p_n(J) e^{J²/2}` with a polynomial `p_n`. Then

    p_{n+1}(J) = p_n′(J) + J p_n(J).

Each new derivative either strikes one of the `J`'s already present (the term `p_n′`) or strikes the exponential and creates a new `J` (the term `Jp_n`). At `J = 0` only the terms in which every created `J` has later been struck survive. A created `J` and the derivative that later removes it form a *pair*, so `⟨x^{2k}⟩₀` counts the ways to group `2k` derivatives into pairs: `(2k − 1)!!`. The program carries out the recursion in exact arithmetic and compares with the moments computed by quadrature with `zero_dim_w` at `λ = 0`:

**Example 3.1** (Moments from the Gaussian generating function).

```text
--- Example 3.1: Moments from the Gaussian generating function
d^n/dJ^n e^(J^2/2) at J = 0  against  <x^n>_0 by quadrature (zero_dim_w, lam = 0):
  n =  2: derivative    1 = (n-1)!! =    1   quadrature 1.00000000
  n =  4: derivative    3 = (n-1)!! =    3   quadrature 3.00000000
  n =  6: derivative   15 = (n-1)!! =   15   quadrature 15.00000000
  n =  8: derivative  105 = (n-1)!! =  105   quadrature 105.00000000
  n = 10: derivative  945 = (n-1)!! =  945   quadrature 945.00000000
```

The odd derivatives vanish at `J = 0` because `p_n` then has only odd powers of `J`. The even ones are `1, 3, 15, 105, 945`: one pairing of two objects, three of four, fifteen of six. This is Wick's theorem for a single variable, with no operators anywhere. The quantum field theory book met the same numbers in its §5.2.3 as the Gaussian moments of a field at one point.

#### Many Variables and the Free Field

For `N` variables with `S₀ = ½xᵀAx` and `A` symmetric and positive definite, [Chapter 1](01-path-integrals.md) proved

    Z₀[J] = ∫ dᴺx e^{−½xᵀAx + Jᵀx} = (2π)^{N/2} (det A)^{−1/2} exp(½ JᵀGJ),     G = A⁻¹.

Only the factor `exp(½JᵀGJ)` depends on the source. Differentiating with respect to `J_i` and `J_j` and setting `J = 0` leaves `G_ij`, so `G` is the two-point function. Four derivatives give `G_ijG_kl + G_ikG_jl + G_ilG_jk`: each derivative must strike a `J`, the `J`'s enter the exponent in pairs, and so the derivatives are used up in pairs, each pair contributing one `G`. A continuum free field is the same formula with the index `i` promoted to a point `x` and sums to integrals,

    Z₀[J] = Z₀[0] exp(½ ∫dᵈx dᵈy J(x) G(x − y) J(y)),     G = (−∂² + m²)⁻¹,

and `∂/∂J_i` becomes the functional derivative `δ/δJ(x)`. Every statement of this chapter is first made for one variable and then holds for fields with `G` restored on each line.

**Example 3.2** (Two sites: `Z₀[J] = Z₀[0] exp(JGJ/2)` and Wick pairings). The smallest lattice field is two sites on a periodic chain. The module's `free_field_kernel((2,), 1.0)` builds its `A`: each site has the other as both its left and right neighbour, so the off-diagonal entries are `−2` and the diagonal `2 + m² = 3`. The program inverts it, evaluates `Z₀[J]/Z₀[0]` both in closed form and on a grid, and compares three four-field moments on the grid with the pairings:

```text
--- Example 3.2: Two sites: Z0[J] = Z0[0] exp(J G J/2) and Wick pairings
A = [[3, -2], [-2, 3]] (periodic 2-site lattice, m = 1);  G = A^-1 = [[0.60, 0.40], [0.40, 0.60]]
J = (0.3, -0.7): Z0[J]/Z0[0] closed form 1.0941742837, grid 1.0941742837, exp(J G J/2) = 1.0941742837
<x0^2 x1^2>: grid 0.68000000   G00 G11 + 2 G01^2 = 17/25 = 0.68000000
<x0^4>     : grid 1.08000000   3 G00^2 = 27/25 = 1.08000000
<x0^3 x1>  : grid 0.72000000   3 G00 G01 = 18/25 = 0.72000000
```

`G` has `G₀₀ = 3/5` and `G₀₁ = 2/5`: the two sites are strongly correlated because each pulls on the other twice. Each moment is a sum of products of `G`'s over pairings. `⟨x₀²x₁²⟩` has three pairings, one with `G₀₀G₁₁` and two with `G₀₁²`. `⟨x₀⁴⟩` has three identical ones, and `⟨x₀³x₁⟩` pairs `x₁` with any of the three `x₀`'s and the remaining two with each other. The grid sum knows nothing about pairings; it simply integrates. That the two agree to all printed digits is the whole content of Wick's theorem for bosons.

#### Exercises

**Exercise 3.1.** Carry the recursion `p_{n+1} = p_n′ + Jp_n` to `n = 6`. Read off `⟨x⁶⟩₀` and explain each coefficient of `p₆` as a count of pairings.

<details><summary>Answer</summary>

`p₆ = J⁶ + 15J⁴ + 45J² + 15`. A term `J^{6−2p}` arises when `p` pairs have been closed and `6 − 2p` derivatives are still sitting on created `J`'s. Its coefficient is the number of ways to choose the `2p` paired derivatives, `C(6, 2p)`, times the number of ways to pair them, `(2p − 1)!!`: `C(6,2)·1 = 15`, `C(6,4)·3 = 45`, `C(6,6)·15 = 15`. At `J = 0`, `⟨x⁶⟩₀ = 15`.

</details>

**Exercise 3.2.** Show that the number of ways to split `2n` labelled objects into pairs is `(2n)!/(2ⁿn!) = (2n − 1)!!`, and check it against `len(qfd.wick_pairings(2n))`.

<details><summary>Answer</summary>

Line the `2n` objects up in any of `(2n)!` orders and pair the first with the second, the third with the fourth, and so on. Each pairing arises `2ⁿn!` times: the two members of each pair can be swapped and the `n` pairs can be permuted. Alternatively, the first object has `2n − 1` partners to choose from, and the rest is the same problem for `2n − 2` objects, giving `(2n − 1)(2n − 3)⋯1`. The program confirms `wick_pairings` for `n = 1, …, 5`.

</details>

**Exercise 3.3.** Why does the fact that `ln Z₀[J]` is a quadratic polynomial in `J` imply that every Gaussian moment is a sum over pairings? What would change if `ln Z` also had a `J⁴` term?

<details><summary>Answer</summary>

Each derivative of `exp(½JGJ)` either strikes the exponent, which produces one `J` (one end of a line), or strikes a previously produced `J`, which closes the line. Because the exponent is quadratic, nothing else can happen, and every surviving term is a product of `G`'s. A `J⁴` term in `ln Z` would add a new object that absorbs four derivatives at once: a connected four-point function. That is exactly what an interaction produces, as [§3.2.2](#322-cumulants-and-the-free-energy) shows.

</details>

### 3.1.2 Lines, Vertices and Symmetry Factors

The source trick extends from the free theory to the interacting one: any function of the field inside the integral can be replaced by the same function of `δ/δJ` outside it. This section derives the Feynman rules that way and checks the symmetry factors by brute-force counting.

#### Trading Fields for Derivatives

Split the Euclidean action into its Gaussian part and an interaction, `S[φ] = ½φAφ + V(φ)`, where `V(φ)` is shorthand for `∫dᵈx V(φ(x))`. Since `(δ/δJ(x)) e^{∫Jφ} = φ(x) e^{∫Jφ}`, any power of `φ(x)` multiplying the source exponential can be written as the same power of `δ/δJ(x)` acting on it, and so can any function with a power series. The interaction factor can therefore be moved outside the integral:

    Z[J] = ∫Dφ e^{−½φAφ − V(φ) + ∫Jφ} = exp(−∫dᵈx V(δ/δJ(x))) ∫Dφ e^{−½φAφ + ∫Jφ}
         = exp(−∫dᵈx V(δ/δJ(x))) Z₀[J],      Z₀[J] = Z₀[0] exp(½ ∫∫ J G J).

This one line contains all of perturbation theory. Expand the first exponential in powers of the coupling and the second in powers of `J`, and let the derivatives act. In zero dimensions, with `V = λx⁴/4!` and `Z₀ = e^{J²/2}`,

    Z(λ, J) = exp(−(λ/4!) ∂⁴/∂J⁴) e^{J²/2}.

The first order is `−(λ/4!)∂_J⁴ e^{J²/2}`, which the recursion of Exercise 3.1 evaluates at once:

**Example 3.3** (First order by differentiation).

```text
--- Example 3.3: First order by differentiation
d^4/dJ^4 e^(J^2/2) = (J^4 + 6J^2 + 3) e^(J^2/2)
order lam: Z(J) = e^(J^2/2) [1 - lam (1/8 + 1/2 J^2/2! + 1 J^4/4!) + ...]
<x^2 e^(-V)>_0 at order lam: -(d^6 e^(J^2/2) at 0)/24 = -15/24 = -5/8 = -(1/2 + 1/8)
```

The polynomial `J⁴ + 6J² + 3` is the whole first-order theory. Written in the form `Σ_E (coefficient) J^E/E!`, it says that at order `λ` the term with no source is `−λ/8`, the term with two is `−(λ/2)J²/2!`, and the term with four is `−λ J⁴/4!`. Each is a diagram. The constant is the *figure-eight*, a vertex whose four legs are joined in two self-loops. The `J²` term is the *tadpole*, a line from one source to the other passing through a vertex that carries one self-loop. The `J⁴` term is the *cross*, four sources joined directly to the vertex. A `J` is a line ending on a source, and differentiating it at the end of a calculation pins that end to an external point.

The last line of the output is the unnormalized two-point function at first order, `∂²_J` of the same expression at `J = 0`. Its value `−15/24` splits as `12 + 3`. Twelve of the fifteen pairings of six fields give the tadpole, with weight `12/24 = 1/2`. The other three pair the two external fields with each other and close the vertex on itself, so they produce a free line times a disconnected figure-eight, `3/24 = 1/8`. [§3.2.1](#321-exponentiation-and-vacuum-bubbles) shows that such disconnected pieces cancel from every normalized correlation function.

In `d` dimensions nothing changes except that each line carries a propagator `G(x − y)` between the points it joins, each vertex carries `−λ` and an integral over its position, and each external point is the argument of a correlation function. These are the position-space Feynman rules, here with the Euclidean vertex `−λ` instead of the Minkowski `−iλ`.

#### Symmetry Factors by Counting

At order `n` with `E` external points the prefactor is `(1/n!)(−λ/4!)ⁿ`, and the moment `⟨φ(x₁)⋯φ(x_E) φ⁴⋯φ⁴⟩₀` is a sum over all pairings of `4n + E` fields. Pairings that differ only by relabelling the `n` vertices or the four legs at a vertex give the same diagram with the same value. There are `n!(4!)ⁿ` such relabellings, which would cancel the prefactor exactly if each produced a different pairing. Some do not: swapping the two ends of a self-loop, or two lines joining the same pair of vertices, gives back the very same pairing. By the orbit–stabilizer theorem the number of distinct pairings that produce a diagram is `n!(4!)ⁿ/S`, where the *symmetry factor* `S` is the number of relabellings that map the diagram onto itself with the external points held fixed. The diagram therefore carries

    (−λ)ⁿ / S × (product of propagators),     S = n! (4!)ⁿ / (number of pairings that give it).

The quantum field theory book derived this rule in its §5.3.2. One can find `S` by inspecting a picture: a factor 2 for each self-loop that can be flipped, `k!` for `k` lines joining the same two vertices, and the number of ways to permute vertices that leave the picture unchanged. The program finds it the other way, by enumerating all pairings with `qfd.wick_pairings`, turning each into a multigraph, reducing the multigraph to a canonical form by trying every relabelling of its vertices, and counting how many pairings land on each form. It also classifies each diagram as connected or not, counts its loops `L = I − V + 1` (internal lines minus vertices plus one, [§3.4.1](#341-loops-count-powers-of-ħ)), and tests whether it is one-particle irreducible, a property defined in [§3.3.2](#332-one-particle-irreducibility):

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

The counts reproduce every hand-computed factor. The figure-eight has `S = 8`: each of its two loops can be flipped and the two loops can be swapped. The *dumbbell*, two vertices each with a self-loop joined by two lines, has `S = 2·2·2·2 = 16`, and the *basketball* (also called the melon), two vertices joined by four lines, has `S = 4!·2 = 48`. Among the order-`λ²` two-point diagrams, the *cactus* is two tadpoles in a row, the *double scoop* has both external lines on one vertex that is joined by two lines to a second vertex with a self-loop, and the *sunset* has the external lines on different vertices joined by three lines. The four-point function at this order has three *bubbles* (one per way of splitting the four external points into two pairs, the `s`, `t` and `u` channels) and four *leg tadpoles*, the cross with a tadpole inserted on one external leg.

The last column anticipates [§3.3.2](#332-one-particle-irreducibility). The cactus and the leg tadpole fall apart if one particular line is cut, the line between the two tadpoles or the leg carrying the tadpole. Every other diagram in the table survives the cutting of any single line. The dumbbell survives too, because its two vertices are joined by two lines. A different diagram with a similar name will appear in [§3.4.1](#341-loops-count-powers-of-ħ), with one line across, and that one is reducible.

#### Exercises

**Exercise 3.4.** Count the pairings that produce the sunset and the double scoop directly, and recover `S = 6` and `S = 4`.

<details><summary>Answer</summary>

Sunset: choose which vertex touches `x₁` (2 ways), the leg it takes (4), the leg of the other vertex that `x₂` takes (4), and pair the remaining three legs on each side across (3! ways): `2·4·4·6 = 192`, so `S = 2!·24²/192 = 6`. Double scoop: choose the vertex carrying both external lines (2), the legs for `x₁` and `x₂` (4·3), the two of the other vertex's legs that join across (C(4,2) = 6) and how they join the remaining two legs of the first vertex (2): `2·12·6·2 = 288`, so `S = 1152/288 = 4`. The program prints 192 and 288.

</details>

**Exercise 3.5.** How many distinct diagrams contribute to `⟨x₁x₂x₃x₄ (x⁴)²⟩₀`, how many are connected, and how many of these are one-particle irreducible?

<details><summary>Answer</summary>

The enumeration finds 44 diagrams, 7 of them connected (the three bubbles and the four leg tadpoles) and 3 one-particle irreducible (the bubbles). The other 37 contain a vacuum bubble or a free line that does not touch the vertices, or both.

</details>

**Exercise 3.6.** Why are external points never permuted when computing `S`, while vertices are?

<details><summary>Answer</summary>

The vertex positions are integrated over and the `n` vertices enter symmetrically through `(φ⁴)ⁿ/n!`, so relabelling them is a symmetry of the expression. The external points `x₁, …, x_E` are fixed arguments of the correlation function: exchanging `x₁` and `x₂` produces a different term (a different function of the external points), not the same one counted twice.

</details>

### 3.1.3 Field Theory on a Point

To check the rules exactly we need a theory in which the propagators and the vertex integrals are trivial. Shrink spacetime to a single point.

#### The Integral and Its Closed Form

With no space and no time, the field is one real number `x`, the Euclidean action of `φ⁴` theory with unit mass is

    S(x) = x²/2 + λx⁴/4!,

and the generating functional is an ordinary integral,

    Z(λ, J) = ∫ dx/√(2π) exp(−S(x) + Jx).

It is normalized so that `Z(0, 0) = 1`: at zero coupling the integral is the Gaussian of [§3.1.1](#311-sources-and-the-gaussian-generating-function). The module codes `S` as `zero_dim_action` and evaluates `W = ln Z` with `zero_dim_w`, which places a trapezoid grid of 4001 points around the saddle point of `S(x) − Jx`:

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

Subtracting `e0`, the value of the exponent at the saddle, keeps the exponentials of order 1 however large `J` is. The trapezoid rule may look crude, but for an integrand that is smooth and decays faster than any power at both ends its error falls exponentially with the number of points, because the endpoint corrections of the Euler–Maclaurin formula all vanish. The integral also has a closed form. The substitution `u = x²` turns it into an integral representation of a modified Bessel function, as the quantum field theory book showed in its Exercise 5.20:

    Z(λ, 0) = √(3/(2πλ)) e^{3/(4λ)} K_{1/4}(3/(4λ)).

**Example 3.5** (Zero dimensions: the integral and its closed form). The program compares the quadrature with the Bessel formula, evaluated with SciPy's exponentially scaled `kve` so that `e^{3/(4λ)}` never overflows, and compares the strongest coupling with the pure quartic integral, in which the mass term is dropped:

```text
--- Example 3.5: Zero dimensions: the integral and its closed form
Z(lam) = int dx/sqrt(2 pi) exp(-x^2/2 - lam x^4/4!)
  lam =  0.1: quadrature 0.9883063981   Bessel closed form 0.9883063981
  lam =    1: quadrature 0.9189189059   Bessel closed form 0.9189189059
  lam =   10: quadrature 0.7177715020   Bessel closed form 0.7177715020
  pure quartic (mass term dropped): Gamma(1/4) (3/(2 lam))^(1/4)/sqrt(2 pi) = 0.9001 at lam = 10
```

The two evaluations agree to all ten printed digits. `Z` falls slowly as the coupling grows, since the quartic term only suppresses the integrand. At `λ = 10` the width of the distribution is set by `λx⁴/4! ≈ 1`, that is `x ≈ (24/λ)^{1/4} ≈ 1.2`. Dropping the factor `e^{−x²/2} ≤ 1` gives the pure quartic integral `Γ(1/4)(3/(2λ))^{1/4}/√(2π) = 0.9001`, an upper bound that `Z(10) = 0.7178` respects. Even at `λ = 10`, where perturbation theory is useless, `Z` is an unremarkable number; the difficulty is with the expansion, not with the function.

#### Propagator 1, Vertex −λ

In zero dimensions the Feynman rules of [§3.1.2](#312-lines-vertices-and-symmetry-factors) become as simple as they can be. Every line is the propagator `G = A⁻¹ = 1`, every vertex is `−λ`, and there are no positions to integrate. A diagram with `n` vertices is worth `(−λ)ⁿ/S`, so the coefficient of `λⁿ` in any correlation function is `(−1)ⁿ` times the sum of `1/S` over its diagrams. For the vacuum amplitude itself, expanding `e^{−λx⁴/24}` and integrating term by term with `⟨x^{4n}⟩₀ = (4n − 1)!!` gives

    Z(λ) = Σ_n c_n λⁿ,     c_n = (−1/24)ⁿ (4n − 1)!!/n!.

The module's `zero_dim_series` builds this series, and those of the correlation functions, in exact rational arithmetic with Python's `Fraction`:

```python
def moment_series(power):
    return [Fraction((-1) ** n * dfact(4 * n + power), 24**n * math.factorial(n))
            for n in range(order + 1)]
```

Here `dfact(k)` is `(k − 1)!!`, the Gaussian moment `⟨x^k⟩₀`. So `moment_series(p)` lists the coefficients of `⟨xᵖ e^{−λx⁴/24}⟩₀`.

**Example 3.6** (Propagator 1, vertex −λ: the coefficients of Z count diagrams). The program enumerates every vacuum diagram up to third order and sums `(−1)ⁿ/S`:

```text
--- Example 3.6: Propagator 1, vertex -lam: the coefficients of Z count diagrams
  lam^1:     3 contractions, 1 diagrams (1 connected), sum (-1)^n/S = -1/8;  exact series c_1 = -1/8
  lam^2:   105 contractions, 3 diagrams (2 connected), sum (-1)^n/S = 35/384;  exact series c_2 = 35/384
  lam^3: 10395 contractions, 7 diagrams (4 connected), sum (-1)^n/S = -385/3072;  exact series c_3 = -385/3072
```

Each exact coefficient is a sum of inverse symmetry factors: `1/8` is the figure-eight; `35/384 = 1/16 + 1/48 + 1/128`, the dumbbell, the basketball, and a pair of figure-eights; and the third order collects seven diagrams, four connected and three made of smaller pieces. The number of pairings, `(4n − 1)!! = 3, 105, 10395`, grows faster than any exponential. [§3.4.2](#342-the-series-is-asymptotic) traces the divergence of the series to this growth.

#### Exercises

**Exercise 3.7.** Derive `c_n = (−1/24)ⁿ(4n − 1)!!/n!` and check `c₂ = 35/384`.

<details><summary>Answer</summary>

`e^{−λx⁴/24} = Σ_n (−λ/24)ⁿ x^{4n}/n!`, and the Gaussian average of `x^{4n}` is `(4n − 1)!!`. For `n = 2`: `(1/576)·105/2 = 105/1152 = 35/384`. Exchanging the sum and the integral is the questionable step; [§3.4.2](#342-the-series-is-asymptotic) shows that it produces an asymptotic, not a convergent, series.

</details>

**Exercise 3.8.** Show that `Z(λ)` decreases with `λ` and that `dZ/dλ = −⟨x⁴⟩_λ Z/24`. What is `dZ/dλ` at `λ = 0`?

<details><summary>Answer</summary>

Differentiating under the integral brings down `−x⁴/24 ≤ 0`, so `dZ/dλ = −(1/24)∫dx/√(2π) x⁴ e^{−S} = −⟨x⁴⟩_λ Z/24 < 0`. At `λ = 0`, `⟨x⁴⟩₀ = 3` and `Z = 1`, so `dZ/dλ = −1/8 = c₁`: the figure-eight.

</details>

**Exercise 3.9.** Why is the pure quartic integral an upper bound on `Z(λ)`, and why does `Z` approach it, relative to its own size, only as `λ → ∞`?

<details><summary>Answer</summary>

The full integrand is the quartic one times `e^{−x²/2} ≤ 1`. The typical `x` is of order `(24/λ)^{1/4}`, where the mass term `x²/2 ~ √(6/λ)`; its effect on the integrand is a factor `1 − O(λ^{−1/2})`. At `λ = 10` that correction is still large (`Z/Z_quartic = 0.80`).

</details>

## 3.2 Connected Diagrams and W = ln Z

The expansion of `Z` contains every diagram, including pieces that float free of the external points and products of pieces that have nothing to do with one another. Taking the logarithm removes them all at once. This sub chapter shows why, and reads `W = ln Z` in the language of statistics: as a cumulant generating function and as a free energy.

### 3.2.1 Exponentiation and Vacuum Bubbles

A diagram that falls into several pieces is the product of the pieces, and the sum over all such products is an exponential. This section proves the statement for vacuum diagrams and then uses it to show that vacuum bubbles cancel from correlation functions.

#### Disconnected Diagrams Are Products

Call `C₁, C₂, …` the connected vacuum diagrams, each with its weight `(−λ)^{n_i}/S_i`. A general vacuum diagram consists of `k₁` copies of `C₁`, `k₂` copies of `C₂`, and so on. Its value is

    Π_i C_i^{k_i} / k_i!.

The product is clear: with no lines between the pieces, the integrals and the propagators factorize. The `1/k_i!` needs a word. The `n = Σ k_in_i` vertices of the whole diagram can be distributed among the pieces in `n!/Π(n_i!)^{k_i}` ways, a multinomial coefficient that turns the overall `1/n!` into the `1/n_i!` that each piece needs on its own. But swapping two identical copies of `C_i` as wholes is counted in the multinomial and produces no new pairing, so `k_i!` of those distributions are the same; equivalently, permuting identical copies is an extra symmetry of the whole diagram and enlarges its `S` by `k_i!`. Summing over all `k_i` independently,

    Z = Σ_{k₁, k₂, …} Π_i C_i^{k_i}/k_i! = Π_i e^{C_i} = exp(Σ_i C_i),     W ≡ ln Z = Σ connected vacuum diagrams.

The same argument works with sources. Then the connected pieces include those with external lines ending on `J`'s, and `W[J] = ln Z[J]` is the sum of all connected diagrams, each external line ending on a source.

Statistical mechanics knows this theorem as the *cluster expansion*: the partition function of a dilute gas is the exponential of the sum over connected clusters, and its logarithm, the free energy, is extensive because each connected cluster can be placed anywhere in the volume independently. A photograph album is an everyday version. The number of possible albums made of independent snapshots is a product, and its logarithm is a sum over the kinds of snapshot.

**Example 3.7** (`Z = exp`(connected vacuum diagrams)). The program sums the weights of the connected vacuum diagrams only, exponentiates the series exactly, and compares with the sum over all vacuum diagrams of Example 3.6:

```text
--- Example 3.7: Z = exp(connected vacuum diagrams)
connected vacuum diagrams: W = -1/8 lam + 1/12 lam^2 - 11/96 lam^3 + ...
exp(W)                = 1 - 1/8 lam + 35/384 lam^2 - 385/3072 lam^3
all vacuum diagrams Z = 1 - 1/8 lam + 35/384 lam^2 - 385/3072 lam^3
disconnected at lam^2: 1/128 = W_1^2/2!;  at lam^3: -11/1024 = W_1 W_2 + W_1^3/3!
```

The connected diagrams alone give `W = −λ/8 + λ²/12 − 11λ³/96 + …`, and their exponential reproduces `Z` exactly. At second order the disconnected part is the pair of figure-eights, `(1/8)²/2! = 1/128`, the `1/2!` being the symmetry of swapping the two copies. At third order it is `W₁W₂ + W₁³/3! = −11/1024`, which is a figure-eight next to a dumbbell (`1/128`), a figure-eight next to a basketball (`1/384`), and three figure-eights (`1/3072`), all with the sign `(−1)³`. In four dimensions the logarithm matters even more than here. Each connected vacuum diagram carries one overall integral over the position of the diagram, which gives a factor of the spacetime volume, so `W` is proportional to the volume while `Z` is exponential in it. A quantity proportional to volume, `W/(volume)`, is the vacuum energy density (or, at finite temperature, the free energy density); `Z` itself has no sensible infinite-volume limit.

#### Bubbles Cancel in Normalized Correlators

A correlation function is a ratio. In zero dimensions,

    ⟨x²⟩ = ∫dx x² e^{−S(x)} / ∫dx e^{−S(x)}.

Expand the numerator in diagrams. Each of its diagrams consists of a part attached to the external points and a collection of vacuum pieces, and by the argument just made the vacuum pieces sum to `exp(Σ_i C_i) = Z` independently of the attached part. So the numerator is (bubble-free diagrams) `× Z`, and the denominator `Z` cancels:

    ⟨x₁⋯x_E⟩ = sum of all diagrams with no vacuum bubbles.

This is how the denominator of the Gell-Mann–Low formula works in the operator language (the quantum field theory book, §5.3.3). In the path integral it is a one-line consequence of exponentiation.

**Example 3.8** (Vacuum bubbles cancel in ⟨x²⟩). The program expands the numerator `⟨x² e^{−λx⁴/24}⟩₀` and the denominator `Z` as exact series, divides, and compares the result with the connected two-point diagrams from the enumeration:

```text
--- Example 3.8: Vacuum bubbles cancel in <x^2>
numerator <x^2 e^-V>_0 = 1 - 5/8 lam + 105/128 lam^2 - 5005/3072 lam^3
divided by Z           = 1 - 1/2 lam + 2/3 lam^2 - 11/8 lam^3
connected two-point diagrams through lam^2: 1 - 1/2 lam + 2/3 lam^2
lam = 0.05: <x^2> quadrature 0.9765150397, series to lam^3 0.9764947917
```

The numerator starts `1 − (5/8)λ`, and `5/8 = 1/2 + 1/8` is the tadpole plus the line with a figure-eight beside it, the two terms of Example 3.3. After division only the tadpole is left, and at second order only the three connected diagrams of Example 3.4, `1/4 + 1/4 + 1/6 = 2/3`. The third-order coefficient `−11/8` is the sum over ten connected two-point diagrams, which the quantum field theory book enumerated in its §5.3.3. At `λ = 0.05` the series through `λ³` differs from the quadrature by `2.0 × 10⁻⁵`, close to the next term `(34/9)λ⁴ = 2.4 × 10⁻⁵`.

Not every term that survives is connected. The full four-point function keeps products such as `⟨x₁x₂⟩⟨x₃x₄⟩`, two separate lines, each attached to external points. Only pieces with no external point at all cancel. Removing the products of lines as well takes the logarithm with sources switched on, the subject of the next section.

#### Exercises

**Exercise 3.10.** Show that `W₂ = c₂ − c₁²/2` and `W₃ = c₃ − c₁c₂ + c₁³/3`, and evaluate them from `c₁ = −1/8`, `c₂ = 35/384`, `c₃ = −385/3072`.

<details><summary>Answer</summary>

`ln(1 + u) = u − u²/2 + u³/3 − …` with `u = c₁λ + c₂λ² + c₃λ³`. Collecting `λ²`: `c₂ − c₁²/2`; collecting `λ³`: `c₃ − c₁c₂ + c₁³/3`. Numerically `W₂ = 35/384 − 3/384 = 1/12` and `W₃ = −385/3072 + 35/3072 − 2/3072 = −352/3072 = −11/96`.

</details>

**Exercise 3.11.** List the three disconnected third-order vacuum diagrams and verify that their weights add to `11/1024`.

<details><summary>Answer</summary>

Figure-eight and dumbbell: `(1/8)(1/16) = 1/128 = 24/3072`. Figure-eight and basketball: `(1/8)(1/48) = 1/384 = 8/3072`. Three figure-eights: `(1/8)³/3! = 1/3072`. The sum is `33/3072 = 11/1024`, and with the sign of three vertices it is the `−11/1024` of Example 3.7.

</details>

**Exercise 3.12.** In a `d`-dimensional theory on a box of volume `V_d`, show that each connected vacuum diagram is proportional to `V_d`. What happens to the ratio of two partition functions, `Z[λ]/Z[0]`, as `V_d → ∞`?

<details><summary>Answer</summary>

The propagator depends only on differences of positions, so in a connected diagram all positions but one can be measured relative to the remaining one; that one integral is free and gives `V_d`. Hence `W = V_d·w` with a finite density `w`, and `Z[λ]/Z[0] = e^{V_d(w(λ) − w(0))}`, which tends to 0 or ∞. Only `W/V_d` has a limit, which is why the logarithm, and not `Z`, is the physical object.

</details>

### 3.2.2 Cumulants and the Free Energy

With sources switched on, `W[J]` is the sum of connected diagrams with any number of external lines ending on `J`'s. Its derivatives are therefore the connected correlation functions. This section identifies them with the cumulants of probability theory and reads `W` as a free energy.

#### Connected Functions Are Cumulants

Expand `W(J) = ln Z(J)` in powers of the source:

    W(J) = W(0) + Σ_{n ≥ 1} G_c^{(n)} Jⁿ/n!,     G_c^{(n)} = ∂ⁿW/∂Jⁿ |_{J=0}.

In probability theory the logarithm of the moment-generating function is the *cumulant generating function*, and its Taylor coefficients `κ_n` are the *cumulants*: `κ₁` is the mean, `κ₂` the variance, and `κ₃`, `κ₄` measure the skewness and the "flat-toppedness" (kurtosis) of the distribution. Differentiating `ln Z` by the chain rule expresses them in terms of moments. For a distribution symmetric under `x → −x`, so that all odd moments vanish,

    G_c^{(2)} = ⟨x²⟩,     G_c^{(4)} = ⟨x⁴⟩ − 3⟨x²⟩²,     G_c^{(6)} = ⟨x⁶⟩ − 15⟨x⁴⟩⟨x²⟩ + 30⟨x²⟩³.

The diagrammatic meaning is direct. `⟨x⁴⟩` contains every diagram with four external points, including those in which the points are joined in two separate pairs, and the full two-point function `⟨x²⟩` dressed with all its corrections can be paired up in three ways: `3⟨x²⟩²` is exactly the disconnected part. What remains, `G_c^{(4)}`, is the sum of diagrams in which all four points hang together. For a Gaussian every cumulant beyond the second vanishes: `ln Z₀ = J²/2` has no higher terms. A nonzero `G_c^{(4)}` is the signature of an interaction.

**Example 3.9** (Connected functions are derivatives of W). At `λ = 1` the program computes `W(J)` with `zero_dim_w` at seven sources spaced by `h = 0.01`, takes second and fourth finite differences, and compares them with the cumulants built from the moments `⟨x²⟩` and `⟨x⁴⟩`, which `zero_dim_w` returns with `moment=2` and `moment=4`:

```text
--- Example 3.9: Connected functions are derivatives of W
lam = 1, J = 0:
  W''(0)  finite difference 0.750510   <x^2>             = 0.750511
  W''''(0) finite difference -0.19286   <x^4> - 3<x^2>^2 = -0.19287
```

The two routes agree to the accuracy of the finite differences, `O(h²)`. At this coupling the variance has dropped from 1 to 0.75, and the connected four-point function is `−0.193`. Its sign is that of the first-order diagram, the cross, `−λ`. A repulsive `x⁴` interaction penalizes large excursions, so the distribution has thinner tails and a flatter top than a Gaussian of the same variance; its fourth cumulant is negative.

#### W as a Free Energy

[Chapter 2](02-euclidean-lattice.md) identified the Euclidean path integral with a partition function. The source then plays the role of an external field: for a magnet with Hamiltonian `H` and magnetization `M` in a field `h`,

    Z(h) = Σ_states e^{−β(H − hM)},     ln Z = −βF(h),

and differentiating with respect to `βh` brings down `M`, just as differentiating with respect to `J` brings down `x`. The computational-physics book made the same observation in its §10.1.1: `ln Z` is a cumulant generating function, whose first derivative is a mean and whose second is a variance. The dictionary reads:

| field theory | statistical mechanics |
|---|---|
| source `J` | field times inverse temperature, `βh` |
| `W = ln Z` | `−βF`, minus the free energy over `T` |
| `⟨x⟩_J = W′(J)` | magnetization `⟨M⟩` |
| `G_c^{(2)} = W″` | `⟨M²⟩ − ⟨M⟩² = Tχ`, the susceptibility times `T` |
| `G_c^{(4)} = W⁗` | the fourth cumulant of `M` |

The fourth cumulant, divided by the square of the second, is a pure number that measures the *shape* of the distribution, not its width. The computational-physics book used it in §10.3.3 as the Binder cumulant `U = 1 − ⟨M⁴⟩/(3⟨M²⟩²)`, which for a symmetric distribution is `U = −G_c^{(4)}/(3G_c^{(2)2})`.

**Example 3.10** (The shape of the distribution: −G4/G2² from Gaussian to Ising). The program follows the ratio `−G_c^{(4)}/G_c^{(2)2}` as the coupling grows from 0 to `10⁴`, compares the strong-coupling end with the pure quartic distribution `e^{−λx⁴/24}`, for which `⟨x^{2k}⟩ ∝ Γ((2k + 1)/4)`, and with a single Ising spin `s = ±1`, for which `Z = cosh J`:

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

The ratio rises monotonically from 0, the Gaussian, toward `3 − Γ(1/4)Γ(5/4)/Γ(3/4)² = 0.8116`, the value for a pure quartic weight, and the gap closes like `λ^{−1/2}`: the gap times `√λ` is 0.66 at `λ = 100` and 0.68 at `λ = 10⁴`. It never reaches the Ising value 2. A distribution with a single hump, however sharp its shoulders, cannot mimic two spikes at `±1`. To turn `φ⁴` into an Ising spin, the quadratic term must become negative, so that the weight has two humps at `±φ₀`, which sharpen into spikes as the coupling grows with `φ₀` fixed. That double-well limit is how Chapter 7 connects the `φ⁴` field to the Ising model, and the shape ratio is how it is measured. In the language of the Binder cumulant, `U` runs from 0 (Gaussian) to `0.8116/3 = 0.27` (quartic) and only reaches `2/3` for two-valued spins.

#### Exercises

**Exercise 3.13.** Derive `G_c^{(4)} = ⟨x⁴⟩ − 3⟨x²⟩²` for a symmetric distribution by differentiating `ln Z(J)` four times.

<details><summary>Answer</summary>

Write `Z(J) = 1 + m₂J²/2 + m₄J⁴/24 + …` with `Z(0)` normalized to 1 and `m_k = ⟨x^k⟩`. Then `ln Z = m₂J²/2 + m₄J⁴/24 − (m₂J²/2)²/2 + O(J⁶) = m₂J²/2 + (m₄ − 3m₂²)J⁴/24 + …`. The coefficient of `J⁴/4!` is `m₄ − 3m₂²`.

</details>

**Exercise 3.14.** For a single Ising spin, `W(J) = ln cosh J`. Find `W″(0)` and `W⁗(0)`, and the Binder cumulant.

<details><summary>Answer</summary>

`ln cosh J = J²/2 − J⁴/12 + …`, so `W″(0) = 1` and `W⁗(0) = −24/12 = −2`. The shape ratio is `2` and `U = 2/3`, the ordered-phase value of the computational-physics book, §10.3.3: the distribution of a single spin is two spikes.

</details>

**Exercise 3.15.** Show that `⟨x⁴⟩/⟨x²⟩² = Γ(1/4)Γ(5/4)/Γ(3/4)²` for the weight `e^{−ax⁴}`, whatever `a > 0`, and evaluate it.

<details><summary>Answer</summary>

With `u = ax⁴`, `∫₀^∞ x^{2k}e^{−ax⁴}dx = (1/4)a^{−(2k+1)/4}Γ((2k + 1)/4)`. In the ratio the powers of `a` cancel: `Γ(5/4)Γ(1/4)/Γ(3/4)² = 0.90640·3.62561/1.22542² = 2.18844`. So `3 − 2.18844 = 0.81156`, the limit in Example 3.10.

</details>

## 3.3 The 1PI Effective Action

`W` removed the disconnected diagrams. Many connected diagrams are still redundant: a two-point diagram made of two self-energy insertions joined by a line contains no information that its two halves did not already carry. The Legendre transform of `W` strips these too and leaves a function, the effective action `Γ`, whose Taylor coefficients are built only from diagrams that cannot be cut in two by severing one line. `Γ` is the quantum analogue of the classical action, and this sub chapter shows in what precise sense.

### 3.3.1 The Legendre Transform

The Legendre transform exchanges a variable for the derivative of a function with respect to it. Thermodynamics uses it to exchange entropy for temperature, or volume for pressure. Here it exchanges the source for the mean field.

#### From a Source Knob to a Field Knob

`W(J)` answers the question: with the source set to `J`, what are the fluctuations? Its first derivative is the mean,

    φ(J) ≡ W′(J) = ⟨x⟩_J,

the expectation value of the field in the presence of the source. Often one wants the converse: what source is needed to hold the mean at a prescribed `φ`, and what does it cost? An experimentalist can set the magnetic field and measure the magnetization, or ask which field would hold the magnetization at a chosen value. The first is the *source knob*, the second the *field knob*. The *effective action* turns the second into a function:

    Γ(φ) = Jφ − W(J),     with J = J(φ) the solution of W′(J) = φ.

The definition is due to Jona-Lasinio (1964). Since `W″ = G_c^{(2)} > 0` (a variance), `W′` is strictly increasing and the inversion `J(φ)` is unique. Differentiating the definition, and using `W′(J) = φ`,

    Γ′(φ) = J + φ J′(φ) − W′(J) J′(φ) = J.

The roles are perfectly symmetric: `W′(J) = φ` and `Γ′(φ) = J`. Each function is the Legendre transform of the other. In thermodynamics the same construction turns the Helmholtz free energy `F(T, V)` into the Gibbs free energy `G(T, P) = F + PV`, and for a magnet it turns the free energy at fixed field into the free energy at fixed magnetization. The physical vacuum is the state with no source, `J = 0`, so it sits where

    Γ′(φ) = 0:

the vacuum expectation value of the field is a stationary point of `Γ`. That is why [Chapter 8](08-effective-potential.md) looks for vacua by minimizing `Γ`.

Two limits fix the meaning of `Γ`. For a free field, `W = J²/2`, so `φ = J` and `Γ = φ² − φ²/2 = φ²/2`: the effective action equals the classical action. With interactions, `Γ(φ) = S(φ) + (quantum corrections)`, and [§3.4.1](#341-loops-count-powers-of-ħ) shows that the corrections are organized by powers of `ħ`. The module performs the transform numerically. It solves `⟨x⟩_J = φ` for `J` with Brent's root finder, starting from the classical guess `J = S′(φ)`, and returns `Γ` and `J`:

```python
def zero_dim_effective_action(phi, lam, hbar=1.0):
    mean = lambda j: zero_dim_w(lam, j, hbar, moment=1) - phi
    j0 = phi + lam * phi**3 / 6  # classical source S'(φ)
    j = optimize.brentq(mean, j0 - 2.0, j0 + 2.0, xtol=1e-14, rtol=1e-15)
    return float(j * phi - zero_dim_w(lam, j, hbar)), float(j)
```

**Example 3.11** (The Legendre transform at λ = 1). The program computes `Γ(φ)` and `J(φ)` at three field values, then checks both halves of the symmetry by central differences: `Γ′(φ)` against the `J` returned, and `W′(J)` against `φ`:

```text
--- Example 3.11: The Legendre transform at lam = 1
   phi   J = Gamma'(phi)  S'(phi)   Gamma(phi)   S(phi)     Gamma' by differences  W'(J) by differences
   0.5   0.67907791      0.520833  0.25271036   0.127604   0.67907797             0.49999998
   1.0   1.44011307      1.166667  0.77716463   0.541667   1.44011319             0.99999997
   2.0   3.65815164      3.333333  3.21839786   2.666667   3.65815196             1.99999999
```

Both relations hold to the accuracy of the differences. The quantum `Γ` lies above the classical `S` and the source needed to hold the field lies above the classical force `S′(φ)`: at `φ = 1`, `J = 1.440` against `S′ = 1.167`. Fluctuations explain the difference. The integral of a total derivative vanishes, `∫dx (d/dx) e^{−S + Jx} = 0`, so `⟨S′(x)⟩_J = J` exactly: the source equals the restoring force *averaged over the fluctuations*, not the force at the average. The cubic part of the force weights the large excursions, `⟨x³⟩ = φ³ + 3φ G_c^{(2)} + G_c^{(3)}` in the tilted distribution, so at `φ = 1` the average force exceeds `S′(φ)` by 0.273. (This identity, the zero-dimensional Schwinger–Dyson equation, is checked by the program as `J = φ + λ⟨x³⟩_J/6`.)

#### The Curvature Is the Inverse Propagator

Differentiate `Γ′(φ(J)) = J` with respect to `J`. The chain rule gives `Γ″(φ) φ′(J) = 1`, and `φ′(J) = W″(J)`, so

    Γ″(φ) = 1 / W″(J).

`W″(J)` is the connected two-point function in the presence of the source, the full propagator in the background `φ`. Its reciprocal is the full inverse propagator. At tree level `Γ″ = S″`, the inverse of the free propagator `A⁻¹`. In a field theory, where `Γ[φ]` is a functional, `Γ″` becomes the operator `δ²Γ/δφ(x)δφ(y)`, the inverse of the full propagator `⟨φ(x)φ(y)⟩_c`. Its Fourier transform at `φ = 0` is `p² + m² − Σ(p²)`, with `Σ` the self-energy of [§3.3.2](#332-one-particle-irreducibility). The pole of the full propagator, the physical mass, is the zero of `Γ″`. That is how [Chapter 5](05-phi4-renormalization.md) fixes the mass counterterm.

**Example 3.12** (The curvature of Γ is the inverse propagator). The program takes second differences of `Γ` with step `10⁻³` and compares them with the reciprocal of the variance `⟨x²⟩_J − ⟨x⟩_J²` at the corresponding source:

```text
--- Example 3.12: The curvature of Gamma is the inverse propagator
phi = 0.0: Gamma''(phi) = 1.332425   1/W''(J) = 1/(<x^2>_J - <x>_J^2) = 1.332425   S''(phi) = 1.000000
phi = 1.0: Gamma''(phi) = 1.668020   1/W''(J) = 1/(<x^2>_J - <x>_J^2) = 1.668020   S''(phi) = 1.500000
perturbative Gamma''(0) = 1 + lam/2 - 5 lam^2/12 at lam = 1: 1.083333
```

At `φ = 0` the quantum curvature is 1.332, a third larger than the classical `S″ = 1`: the interaction stiffens the field, which is a positive mass shift. The perturbative value through `λ²`, `1 + λ/2 − 5λ²/12 = 1.083`, is far off at `λ = 1`. The exact `Γ″` is easy to compute numerically in zero dimensions; in four dimensions it is the hardest part of the theory.

#### Γ Is Convex

`W″(J)` is the variance of `x` in the tilted distribution and therefore positive for every `J`. Hence

    Γ″(φ) = 1/W″(J) > 0     for every φ:

the effective action is a convex function, whatever the classical action looks like. This is striking for a double well, `S = −x²/2 + λx⁴/4!`, whose curvature is negative near the origin. The classical action has two minima at `x = ±√(6/λ)` and a maximum between them, but `Γ` has a single minimum. Think of `Γ(φ)` as the cheapest way to hold the *average* of the field at `φ`. For `φ` between the wells the cheapest way is not to put the field near `φ`, on the barrier top, but to let it sit in both wells with suitable weights. Averaging over the shaking flattens the landscape and removes every dip that a mixture could undercut. The effective potential is the true landscape after averaging the shaking, and it is always convex.

**Example 3.13** (Γ is convex even when S is not). For `λ = 0.5` the program performs the Legendre transform of the double well with its own trapezoid quadrature, takes second differences of `Γ`, and compares with `1/W″`:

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

`S″` is negative for `|φ| < 2`, yet `Γ″` is positive everywhere. Its smallest value, `0.094` at the origin, is the reciprocal of a large variance, `⟨x²⟩ ≈ 10.7`: with no source the field sits in either well with equal weight, near `x² = 12`, so its variance is large. `Γ` rises monotonically from the origin while `S` falls by 3 into the wells. At the classical minimum `φ = 3.4641`, `Γ` lies `0.74` above `Γ(0)`, close to `ln 2 = 0.69`. That number has a simple reading: holding the mean at 0 lets the field use both wells, while holding it at one minimum confines it to one, which costs an entropy `ln 2`. The rest of the difference is the source needed to keep the mean exactly at the minimum of an asymmetric well. In a finite system, here a single variable, `Γ` is strictly convex with a unique minimum at `φ = 0`. In infinite volume the barrier between the two wells becomes infinitely high, the cost `ln 2` becomes negligible next to the volume, and `Γ` becomes flat between the minima: the Maxwell construction. [Chapter 8](08-effective-potential.md) takes up what this means for spontaneous symmetry breaking.

#### Exercises

**Exercise 3.16.** Show that the Legendre transform of `W = ½JᵀGJ` is `Γ = ½φᵀAφ` with `A = G⁻¹`, and check `zero_dim_effective_action(0.7, 0.0)`.

<details><summary>Answer</summary>

`φ = ∂W/∂J = GJ`, so `J = Aφ` and `Γ = Jᵀφ − ½JᵀGJ = φᵀAφ − ½φᵀAφ = ½φᵀAφ`: for a free theory `Γ = S`. In zero dimensions `Γ(0.7) = 0.245` and `J = 0.7`, which the program confirms.

</details>

**Exercise 3.17.** Differentiate `Γ″(φ(J)) = 1/W″(J)` once more to show `Γ‴ = −W‴/W″³`. Check it at `λ = 1`, `J = 0.8`.

<details><summary>Answer</summary>

`d/dJ` of the left side is `Γ‴ φ′(J) = Γ‴ W″`; of the right side `−W‴/W″²`. Hence `Γ‴ = −W‴/W″³`. At `J = 0.8` the program finds `Γ‴ = 0.38116` from differences of `Γ` and `−W‴/W″³ = 0.38114` from differences of `W`. The three-point vertex is the connected three-point function with its three external propagators removed.

</details>

**Exercise 3.18.** A student argues that the double well's `Γ` must have two minima, because `Γ = S + (small corrections)`. What is wrong with the argument, and when does it become nearly right?

<details><summary>Answer</summary>

The corrections are not small where `S″ < 0`: the loop expansion of [§3.4.1](#341-loops-count-powers-of-ħ) contains `ln S″(φ)`, which is not even real there. Convexity is exact, so `Γ` has a single minimum. The argument becomes nearly right when tunnelling between the wells is suppressed, at small `ħ` or large volume. Then `Γ` is very flat between the wells and its curvature there is tiny, while near each classical minimum `Γ ≈ S + (ħ/2) ln S″`.

</details>

### 3.3.2 One-Particle Irreducibility

A diagram is *one-particle irreducible* (1PI) if it stays connected when any single internal line is cut. This section shows that the Taylor coefficients of `Γ` are the 1PI diagrams with their external legs removed, and that `W` is rebuilt from them as a sum of trees.

#### Self-Energy and the Geometric Series

Call `Σ` the sum of all 1PI two-point diagrams with the two external propagators removed, the *self-energy*. Every connected two-point diagram is a chain: a free line, then a 1PI insertion, then a free line, then another insertion, and so on, because a reducible diagram by definition has a line whose cutting separates it into two parts, and each part again starts and ends on a line. Summing the chains,

    G = G₀ + G₀ Σ G₀ + G₀ Σ G₀ Σ G₀ + … = G₀ / (1 − Σ G₀) = 1/(G₀⁻¹ − Σ).

This is the Dyson equation, here a geometric series. Comparing with `Γ″ = 1/G` gives the first precise statement about `Γ`:

    Γ⁽²⁾ = G₀⁻¹ − Σ,

which in zero dimensions, with `G₀ = 1`, is `Γ⁽²⁾ = 1 − Σ`. The minus sign is a convention worth watching. The Euclidean weight is `e^{−S}`, so a vertex of the action `+λx⁴/4!` gives the diagram factor `−λ`, while `Γ` enters as `+Γ`, like `S`. The two differ by a sign: for `n ≥ 3` the coefficient `Γ⁽ⁿ⁾` is *minus* the sum of amputated 1PI diagrams, which is why `Γ⁽⁴⁾` starts at `+λ`, the coefficient of the action, while the cross is `−λ`.

**Example 3.14** (The self-energy and the geometric series). The program sums the 1PI two-point diagrams of the enumeration, inverts `1 − Σ` as a series, and compares with the exact `G₂` and `Γ⁽²⁾` of `zero_dim_series`:

```text
--- Example 3.14: The self-energy and the geometric series
1PI two-point diagrams: Sigma = -1/2 lam + 5/12 lam^2
G2 = 1/(1 - Sigma) = 1 - 1/2 lam + 2/3 lam^2   (cactus = Sigma_1^2 = 1/4)
Gamma2 = 1 - Sigma = 1 + 1/2 lam - 5/12 lam^2;  exact 1/G2: 1 + 1/2 lam - 5/12 lam^2
```

The 1PI diagrams are the tadpole at first order and, at second, the double scoop and the sunset, `1/4 + 1/6 = 5/12`. The geometric series supplies the missing reducible diagram: `Σ₁² = 1/4` is the cactus, two tadpoles in a row. `Γ⁽²⁾ = 1 + λ/2 − 5λ²/12` contains the 1PI diagrams alone, and the series `1/G₂` from the exact moments agrees. In field theory `Σ` depends on the momentum flowing through it. Only the sunset does, which makes it the first diagram to renormalize the field itself in [Chapter 5](05-phi4-renormalization.md).

#### Amputation and the Four-Point Vertex

Differentiate `Γ″(φ(J)) = 1/W″(J)` twice more, using `φ′(J) = W″`. Exercise 3.17 found `Γ‴ = −W‴/W″³`; one more derivative gives

    Γ⁗ = −W⁗/W″⁴ + 3W‴²/W″⁵.

At `φ = 0`, where symmetry makes `W‴` vanish,

    Γ⁽⁴⁾ = −G_c^{(4)} / (G_c^{(2)})⁴.

Each of the four external points of `G_c^{(4)}` is attached by a full propagator `G_c^{(2)}`; dividing by four of them *amputates* the legs. What remains is the vertex itself, all the ways the four lines can scatter, without the corrections that merely dress the incoming and outgoing particles. Diagrammatically, a connected four-point diagram is a 1PI core with full propagators on its legs, plus, at higher orders, trees of smaller cores joined by single lines; with only four legs and a symmetric theory, the tree parts vanish and the formula is exact. The 1PI cores, with a minus sign, are `Γ⁽⁴⁾`.

**Example 3.15** (Amputation: the four-point vertex). The program compares the connected four-point diagrams, the 1PI ones, and the amputated exact series, and then computes `Γ⁽⁴⁾` at `λ = 0.1` two ways: from fourth differences of the numerical `Γ`, and from the moments:

```text
--- Example 3.15: Amputation: the four-point vertex
connected four-point diagrams: G4 = -lam + 7/2 lam^2
1PI (amputated) four-point diagrams: -lam + 3/2 lam^2  ->  Gamma4 = -(1PI) = lam - 3/2 lam^2
-G4/G2^4 from the exact series: lam - 3/2 lam^2
lam = 0.1: Gamma''''(0) by differences of Gamma 0.08872;  -G4/G2^4 from moments 0.08872
  series lam - 3/2 lam^2 + 21/4 lam^3 - 45/2 lam^4: to lam^2 0.08500, to lam^3 0.09025, to lam^4 0.08800
```

The connected function at second order, `7/2 = 3·½ + 4·½`, consists of the three bubbles and the four leg tadpoles. The 1PI diagrams are the bubbles alone, `3/2`, and amputation removes the leg tadpoles, which are the first-order self-energy on an external line. With the sign convention, `Γ⁽⁴⁾ = λ − 3λ²/2`. At `λ = 0.1` the two numerical routes agree to five digits, `0.08872`, and the exact series brackets it from both sides: `0.08500`, `0.09025`, `0.08800` through `λ²`, `λ³`, `λ⁴`. The oscillation around the exact value with growing coefficients (`21/4`, then `−45/2`) is a first sight of the asymptotic behaviour of [§3.4.2](#342-the-series-is-asymptotic). The bubble is the diagram that makes the coupling run: in four dimensions its loop integral diverges logarithmically, which is the subject of [Chapter 4](04-loops-regularization.md).

#### Trees of Γ Rebuild W

The inverse statement is the deepest property of `Γ`. Take `Γ` as if it were a classical action, with propagator `1/Γ″` and vertices `−Γ⁽ⁿ⁾`, and draw only *tree* diagrams, diagrams with no closed loops. Their sum is the exact `W`. The reason is the Legendre transform. At tree level, `W` is the Legendre transform of the action: the integral `∫dx e^{−S + Jx}` is dominated by the classical solution `S′(x_c) = J`, and `W_tree(J) = Jx_c − S(x_c)`. Solving `S′(x) = J` iteratively, `x = J − (λ/6)x³ = J − (λ/6)J³ + …`, produces exactly the tree diagrams: each iteration grafts another vertex onto the branches. So "Legendre transform" and "sum of trees" are the same operation. Since `W` is the Legendre transform of `Γ`, `W` is the sum of trees built from `Γ`. The full quantum theory is the classical, tree-level theory of `Γ`. That is the sense in which `Γ` is the *quantum action*, and it is why all the loops can be hidden inside the vertices of `Γ`.

The six-point function shows the trees at work. At `φ = 0` with `W‴ = 0`, two more derivatives of the Legendre relations give

    G_c^{(6)} = −Γ⁽⁶⁾ (G_c^{(2)})⁶ + 10 (Γ⁽⁴⁾)² (G_c^{(2)})⁷.

The first term is a single 1PI six-point vertex with six full legs. The second is two four-point vertices joined by one internal propagator, with three external legs on each: seven propagators in all, and 10 ways to split six legs into two groups of three. The first 1PI six-point diagram is the triangle, a loop of three vertices each carrying two external legs. Its legs can be distributed in 15 ways (the pairings of six legs, each pair going to one vertex, and the cyclic order of three vertices fixed up to reflection), and its symmetry factor is 1, so `Γ⁽⁶⁾ = −(−λ)³·15 = 15λ³` at lowest order.

**Example 3.16** (Trees of Γ rebuild W: the six-point function). The program computes the sixth cumulant from the exact moments and compares it with the tree formula, using `Γ⁽⁴⁾` and `G₂` from `zero_dim_series` and the hand-counted triangle:

```text
--- Example 3.16: Trees of Gamma rebuild W: the six-point function
connected six-point function (cumulant from exact moments): 10 lam^2 - 80 lam^3 + ...
trees: -Gamma6 G2^6 + 10 Gamma4^2 G2^7 = 10 lam^2 - 80 lam^3 + ...  (Gamma6 = 15 lam^3 + ...)
```

Both sides give `10λ² − 80λ³`. At order `λ²` the six-point function is pure tree, two crosses joined by a line, and no 1PI six-point diagram exists yet. At `λ³` the tree term supplies `−65λ³` (loop corrections on the two vertices and on the seven lines) and the triangle `−15λ³`. Nothing beyond the 1PI vertices and the full propagator is needed.

#### Exercises

**Exercise 3.19.** Derive `Γ⁗ = −W⁗/W″⁴ + 3W‴²/W″⁵`.

<details><summary>Answer</summary>

From `Γ‴ = −W‴ W″^{−3}`, differentiate with respect to `J` and divide by `φ′(J) = W″`: `Γ⁗ = [−W⁗W″^{−3} + 3W‴²W″^{−4}]/W″`.

</details>

**Exercise 3.20.** Solve `S′(x) = J` to order `λ²` and show that `W_tree(J) = J²/2 − λJ⁴/24 + λ²J⁶/72 + …`. Which coefficient of Example 3.16 does the last term reproduce?

<details><summary>Answer</summary>

Iterating `x = J − λx³/6`: `x = J − λJ³/6 + λ²J⁵/12 + O(λ³)`. Since `dW_tree/dJ = x_c`, integrating gives `J²/2 − λJ⁴/24 + λ²J⁶/72`. The `J⁶` coefficient times `6!` is `720/72 = 10`, the `10λ²` of the six-point function: two crosses joined by a line.

</details>

**Exercise 3.21.** Draw the λ² diagrams of the connected four-point function and say which are removed by amputation and which survive in `Γ⁽⁴⁾`.

<details><summary>Answer</summary>

Three bubbles (`s`, `t`, `u`), each `1/2`, survive; they are 1PI. Four leg tadpoles, each `1/2`, are removed: they are a first-order self-energy on one of the four legs and are absorbed by the full propagators. Hence `G_c^{(4)} = −λ + (3/2 + 2)λ²` and `Γ⁽⁴⁾ = λ − (3/2)λ²`.

</details>

### 3.3.3 Three Routes to the Same Coefficients

Every coefficient in this chapter has now been obtained in more than one way. This section puts the three independent routes side by side and asks what each can and cannot resolve.

#### Diagrams, Exact Series and Quadrature

The table collects the diagrams through second order, with the sign `(−1)ⁿ` of `n` vertices included in the coefficients and with the convention `Γ⁽ⁿ⁾ = −(1PI)` for `n = 4`:

| quantity | λ¹ | λ² |
|---|---|---|
| `W(0)` | figure-eight `−1/8` | dumbbell `1/16` + basketball `1/48` = `1/12` |
| `G_c^{(2)}` | tadpole `−1/2` | cactus `1/4` + double scoop `1/4` + sunset `1/6` = `2/3` |
| `G_c^{(4)}` | cross `−1` | bubbles `3·½` + leg tadpoles `4·½` = `7/2` |
| `Γ⁽²⁾ = 1 − Σ` | `+1/2` | `−`(double scoop `1/4` + sunset `1/6`) = `−5/12` |
| `Γ⁽⁴⁾` | `1` | `−3/2` (bubbles only) |

The three routes are independent. The first is the enumeration of the program: every Wick pairing, classified by graph algorithms into connected and 1PI diagrams. The second is `zero_dim_series`: the moments `⟨x^k e^{−λx⁴/24}⟩₀` as exact series, then logarithm, division and the Legendre relations `Γ⁽²⁾ = 1/G₂` and `Γ⁽⁴⁾ = −G₄/G₂⁴` in rational arithmetic. The third is numerical: `zero_dim_w` at eight couplings between 0.002 and 0.016, and a least-squares fit of a degree-5 polynomial to each quantity.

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

The first two columns agree exactly, fraction for fraction, and the quadrature fits agree with them to better than `10⁻⁴`. Perturbation theory has been checked three ways in a theory where it can be: by its own rules, by the integral it approximates, and by numbers that know nothing about either.

#### What a Fit Can Resolve

The fit extracts Taylor coefficients from function values, and a fit is a lens with a limited depth of field. Close to `λ = 0` the higher powers are invisible and the low coefficients are sharp; but the higher a coefficient, the more it is divided by small powers of `λ` and the more it amplifies the error. Far from `λ = 0`, powers beyond the fitted degree contaminate everything.

**Example 3.18** (What a polynomial fit can and cannot resolve). The program fits `W(λ)` on the narrow window of Example 3.17 and on one ten times wider, and compares the first four coefficients with the exact ones:

```text
--- Example 3.18: What a polynomial fit can and cannot resolve
lam^3 coefficient of W: exact -11/96 = -0.114583;  diagrams -11/96
  fit window          lam^1        lam^2        lam^3      lam^4
  [0.002, 0.016]  -0.1250000  +0.0833332  -0.11457  +0.234
  [0.020, 0.160]  -0.1249983  +0.0831941  -0.11046  +0.177
  exact           -0.1250000  +0.0833333  -0.11458  +0.236   (lam^4: 17/72)
```

On the narrow window the fit gives `−0.125` to seven digits, `1/12` to six, the third coefficient `−11/96` to four, and even the fourth, `17/72 = 0.236`, to two. On the wide window every coefficient is worse, the third by 4%. The neglected powers `λ⁶, λ⁷, …` carry coefficients that grow like `n!`, and at `λ = 0.16` they are no longer negligible. Widening the window and raising the degree does not help indefinitely: [§3.4.2](#342-the-series-is-asymptotic) shows that no polynomial of any degree converges to `W` at a fixed `λ`.

#### Exercises

**Exercise 3.22.** Extend the table to `λ³` for `W(0)`, and check the result against the quadrature fit.

<details><summary>Answer</summary>

The exact series gives `−11/96 = −0.114583`, and the fit `−0.1146`. In diagrams, the four connected three-vertex vacuum graphs have `1/S = 1/48` (a triangle with doubled edges), `1/48` (a triangle with a self-loop at each corner), `1/32` (a chain: self-loop, double line, double line, self-loop) and `1/24` (two vertices joined by three lines, whose remaining legs meet at a third vertex with a self-loop), summing to `11/96`, with the sign `(−1)³`. The program's enumeration finds the same sum.

</details>

**Exercise 3.23.** The fit gives the `λ²` coefficient of `G_c^{(4)}` as `3.499977`, worse than that of `W`. Why?

<details><summary>Answer</summary>

The four-point coefficients are much larger: `zero_dim_series(4)` gives `G₄ = −λ + 7λ²/2 − 149λ³/12 + 197λ⁴/4`, against `W = −λ/8 + λ²/12 − 11λ³/96 + 17λ⁴/72`. More diagrams contribute to each order, so the unfitted powers beyond `λ⁵` are larger in proportion and leak more into the low coefficients.

</details>

## 3.4 The Loop Expansion and the Limits of Perturbation Theory

The diagrams have been sorted by the power of the coupling. A second sorting, by the number of closed loops, turns out to be more physical: it is an expansion in `ħ` about classical physics, and it reorganizes the series of `Γ` into a compact closed form at each order. Neither sorting, however, produces a convergent series. This sub chapter derives the loop expansion, shows why the coupling series diverges, and traces the divergence to a saddle point of the action at negative coupling, the zero-dimensional ancestor of an instanton.

### 3.4.1 Loops Count Powers of ħ

Restoring `ħ` costs nothing in zero dimensions and makes the classical limit visible. This section shows that a diagram with `L` loops carries `ħ^L`, derives the first two orders of `Γ` in `ħ`, and checks them against the numerical Legendre transform.

#### Restoring ħ

With `ħ` restored the weight is `e^{−(S − Jx)/ħ}`, so

    Z(J) = ∫ dx/√(2πħ) e^{−(S(x) − Jx)/ħ},     W(J) = ħ ln Z(J),

with the normalization chosen so that `Z = 1` for the free theory at `J = 0`. The quadratic part of the exponent is `x²/(2ħ)`, so the propagator, its inverse, is `ħ`. Each vertex carries `−λ/ħ` and each source `J/ħ`. A connected diagram of `ln Z` with `I` internal lines, `V` vertices and `E` external lines ending on sources has `I + E` propagators and `V + E` factors of `1/ħ`, so it carries

    ħ^{(I + E) − (V + E)} = ħ^{I − V} = ħ^{L − 1},     L = I − V + 1.

`L` is the number of independent closed loops. A connected graph with `V` vertices needs `V − 1` lines to hang together as a tree; every further line closes one loop. Multiplying by the `ħ` in `W = ħ ln Z`, a diagram with `L` loops contributes `ħ^L` to `W`. Trees (`L = 0`) survive as `ħ → 0`: they are classical physics, the solution of the field equation with a source, as [§3.3.2](#332-one-particle-irreducibility) found. Each loop costs one power of `ħ` and is a quantum fluctuation.

**Example 3.19** (Loops count powers of ħ). The program lists the internal lines, vertices and loops of the diagrams of Example 3.4, and tests the prediction for the figure-eight, `W(0) = −λħ²/8 + …`, by evaluating `W` at shrinking `ħ` with `zero_dim_w(lam, 0.0, hbar)`:

```text
--- Example 3.19: Loops count powers of hbar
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

The cross is a tree and appears at `ħ⁰`; the tadpole and the bubbles are one-loop, `ħ¹`; the sunset, the double scoop and the cactus are two-loop. Loop counting and coupling counting are not the same thing in general. For vacuum diagrams of `φ⁴`, four legs per vertex give `4V = 2I`, so `L = V + 1`, and each extra vertex is an extra loop. With external legs, `4V = 2I + E` and `L = V − E/2 + 1`: the six-point tree of Example 3.16 has two vertices and no loop. At `J = 0` in zero dimensions the substitution `x = √ħ y` turns `S/ħ` into `y²/2 + ħλy⁴/24`, so there `ħ` and `λ` enter only through `λħ`; the program confirms `W(λ, ħ)/ħ = W(λħ, 1)`. The value `W/ħ²` approaches `−1/8 + ħ/12`, the figure-eight plus the three-loop dumbbell and basketball, and the remainder at `ħ = 0.1` is of the size of the four-loop term, `−(11/96)ħ²`.

The classical limit of the path integral is the stationary-phase limit of the advanced quantum mechanics book, §8.4.1, in its Euclidean form: as `ħ → 0` the integral is dominated by the classical path and the fluctuations around it are Gaussian, of width `√ħ`. The loop expansion is the systematic expansion of that statement.

#### The Saddle-Point Expansion of Γ

Expand `W(J)` about the classical solution `x_c(J)`, the solution of `S′(x_c) = J`. To second order, `S(x) − Jx ≈ S(x_c) − Jx_c + ½S″(x_c)(x − x_c)²`, and the Gaussian integral over `x − x_c` gives `√(2πħ/S″)`. Dividing by the normalization `√(2πħ)`,

    W(J) = J x_c − S(x_c) − (ħ/2) ln S″(x_c) + O(ħ²).

The tree term `Jx_c − S(x_c)` is the Legendre transform of `S`. Now Legendre-transform back. To first order in `ħ`, `Γ(φ) = max_J [Jφ − W(J)]`, and because the bracket is stationary in `J` at the maximum, a change of `W` by `ħW₁` changes `Γ` by `−ħW₁` evaluated at the classical source, where `x_c = φ`. Hence

    Γ(φ) = S(φ) + (ħ/2) ln S″(φ) + ħ² [S⁗/(8S″²) − S‴²/(12S″³)] + O(ħ³).

The one-loop term is half the logarithm of the fluctuation operator. In field theory `S″` is the operator `−∂² + V″(φ)`, and the term becomes `(ħ/2) Tr ln(−∂² + V″(φ))`, the Coleman–Weinberg effective potential of [Chapter 8](08-effective-potential.md). The two-loop term needs the expansion to the next order. Around the background `φ` the fluctuation `y = x − φ` has propagator `ħ/S″(φ)` and vertices `−S‴(φ)y³/3!` and `−S⁗(φ)y⁴/4!`. The two-loop vacuum diagrams of `W` are the figure-eight with a quartic vertex (`S = 8`), the sunset with two cubic vertices joined by three lines (`S = 12`), and the *barbell*: two cubic vertices, each with a self-loop, joined by one line (`S = 8`). The barbell is one-particle reducible and the Legendre transform removes it, just as it removed the cactus; the two 1PI diagrams survive, with the sign that `Γ` carries relative to `W`. That is the bracket above.

**Example 3.20** (The loop expansion of Γ by numerical Legendre transform). At `φ = λ = 1`, `S″ = 3/2`, `S‴ = λφ = 1` and `S⁗ = λ = 1`, so the two-loop coefficient is `1/18 − 1/40.5 = 5/162`. The program runs `zero_dim_effective_action(1.0, 1.0, hbar)` at four values of `ħ` and peels off the orders:

```text
--- Example 3.20: The loop expansion of Gamma by numerical Legendre transform
phi = 1, lam = 1: S = 0.54166667, one-loop (1/2) ln S'' = 0.20273255, two-loop coefficient 5/162 = 0.03086420
  hbar = 0.1000: Gamma = 0.56225511, (Gamma - S)/hbar = 0.205884, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03152
  hbar = 0.0500: Gamma = 0.55188132, (Gamma - S)/hbar = 0.204293, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03121
  hbar = 0.0250: Gamma = 0.54675438, (Gamma - S)/hbar = 0.203509, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03104
  hbar = 0.0125: Gamma = 0.54420566, (Gamma - S)/hbar = 0.203119, (Gamma - S - hbar/2 ln S'')/hbar^2 = 0.03095
  Richardson 2 c(0.0125) - c(0.025) = 0.030867
```

The ratio `(Γ − S)/ħ` approaches `½ ln S″ = 0.2027` as `ħ` halves, the deviation halving with it, as the next term `ħ·5/162` requires. The second ratio approaches `5/162 = 0.030864` linearly in `ħ`, and one step of Richardson extrapolation, `2c(ħ) − c(2ħ)`, which cancels the linear term (the computational-physics book, §1.3.2), gives `0.030867`, within `3 × 10⁻⁶`. The numerical Legendre transform knows nothing about diagrams; it finds a root and evaluates an integral. That it reproduces a two-loop coefficient is a check of the whole chain of this chapter.

#### One Loop Is a Sum of Rings

Expand the one-loop term in powers of the field. With `S″(φ) = 1 + λφ²/2`,

    ½ ln(1 + λφ²/2) = ½ Σ_{k ≥ 1} ((−1)^{k+1}/k) (λφ²/2)^k.

Each term is a closed loop of `k` vertices with two external legs at each vertex, a *ring*. Dressing the propagator with `λφ²/2` once is the tadpole's mass insertion; going round a loop through `k` of them is the ring. Count rings directly: distribute `2k` labelled legs over `k` vertices in pairs (`(2k)!/(2^k k!)` ways) and arrange the `k` vertices in a cycle (`(k − 1)!/2` ways, up to rotation and reflection). With vertex factor `−λ` and the sign convention `Γ⁽²ᵏ⁾ = −(1PI)`, the ring predicts `Γ⁽²ᵏ⁾ = (−1)^{k+1} λ^k (2k)!/(2^{k+1}k)` at one loop, for `k ≥ 3`. For `k = 1` and `k = 2` there is only one cyclic arrangement, but the diagram then has symmetry factor 2 (the tadpole's flippable loop, the bubble's double line), which supplies the same factor `1/2`, so the formula holds for every `k`.

**Example 3.21** (One loop is a sum of rings; two loops at φ = 0). The program compares the Taylor coefficients of `½ ln S″`, multiplied by `(2k)!`, with the ring count and with values found earlier: `Γ⁽²⁾` at order `λ` from `zero_dim_series`, `Γ⁽⁴⁾` at `λ²`, and the triangle of Example 3.16. It then expands the two-loop term to order `φ²`:

```text
--- Example 3.21: One loop is a sum of rings; two loops at phi = 0
  Gamma^(2k) at one loop: Taylor of (1/2) ln(1 + lam phi^2/2) | ring count (-1)^(k+1) (2k)!/(2^(k+1) k) | known
  2k = 2:    1/2 lam    |    1/2 lam    |    1/2 lam
  2k = 4:   -3/2 lam^2  |   -3/2 lam^2  |   -3/2 lam^2
  2k = 6:     15 lam^3  |     15 lam^3  |     15 lam^3
two loops: S''''/(8S''^2) - S'''^2/(12S''^3) = lam/8 + (-5/24) lam^2 phi^2 + ...  ->  Gamma2 at lam^2: 2! x -5/24 = -5/12
```

The tadpole (`λ/2`), the three bubbles (`−3λ²/2`) and the triangle (`15λ³`) are all one term of one function, `½ ln S″(φ)`. Not every coefficient of order `λ^k` is one-loop: the `λ²` term of `Γ⁽²⁾` comes from the two-loop bracket, whose `φ²` coefficient is `−(1/8 + 1/12)λ² = −5λ²/24`, and `2!·(−5/24) = −5/12`, the double scoop and the sunset. Its `φ⁰` term is `λ/8`, the figure-eight, which is `Γ(0) = −W(0)` at first order. The loop expansion therefore sums infinitely many orders of the coupling at once: at each order in `ħ` it gives a closed function of the background field, where the coupling expansion gives a polynomial.

#### Exercises

**Exercise 3.24.** Prove `L = I − V + 1` for a connected graph and derive `L = V − E/2 + 1` for `φ⁴` diagrams with `E` external legs.

<details><summary>Answer</summary>

Build the graph line by line. Start from `V` isolated vertices (`V` components, no loops). A line joining two components reduces the count of components by one; a line inside a component closes one independent loop. A connected graph needs `V − 1` joining lines, so the remaining `I − (V − 1)` lines each close a loop. Each vertex has four legs, and each internal line uses two legs and each external line one: `4V = 2I + E`. Substituting `I = 2V − E/2` gives `L = V − E/2 + 1`.

</details>

**Exercise 3.25.** Derive the one-loop term of `W` by Laplace's method, including the normalization, and show that the one-loop term of `Γ` is `+(ħ/2) ln S″(φ)`.

<details><summary>Answer</summary>

`∫dx/√(2πħ) e^{−[S(x_c) − Jx_c + ½S″(x − x_c)²]/ħ} = e^{−[S(x_c) − Jx_c]/ħ} S″(x_c)^{−1/2}`. Taking `ħ ln` gives `W = Jx_c − S(x_c) − (ħ/2) ln S″(x_c)`. In `Γ = Jφ − W` the tree terms reproduce `S(φ)` and the one-loop term changes sign: `+(ħ/2) ln S″(φ)`.

</details>

**Exercise 3.26.** At `λ = 1`, `Γ(0) = −ln Z(1) = 0.084557`. Compare with the loop expansion at `φ = 0`: the two-loop value `λ/8` and the three-loop value `λ/8 − λ²/12`. What do you conclude?

<details><summary>Answer</summary>

At `φ = 0`, `S = 0` and the one-loop term `½ ln 1` vanishes. Two loops give `0.125`, three loops `0.0417`, against `0.0846`. The successive orders overshoot alternately and do not settle: at `λ = 1` and `φ = 0` the loop expansion is an asymptotic series used far outside its useful range, the theme of the next section.

</details>

### 3.4.2 The Series Is Asymptotic

The coefficients of every series in this chapter grow with the order, and the partial sums first approach the exact value and then run away from it. This section measures the growth, finds the best place to stop, and proves why the error at that place is controlled.

#### Factorial Growth

The coefficients of `Z(λ)` are `c_n = (−1/24)ⁿ(4n − 1)!!/n!`. The ratio of successive ones follows from `(4n + 3)!!/(4n − 1)!! = (4n + 3)(4n + 1)`:

    |c_{n+1}/c_n| = (4n + 3)(4n + 1) / (24(n + 1)) → 2n/3.

In a convergent power series this ratio tends to a constant, the inverse radius of convergence. Here it grows without bound, so for any `λ ≠ 0` the terms `c_nλⁿ` eventually grow, and the radius of convergence is zero. Stirling's formula turns the ratio into a size, `|c_n| ≈ (2/3)ⁿ n!/(√2 π n)`. The quantum field theory book derived this estimate in its §5.4.2, and the quantum mechanics book found the same disease in the anharmonic oscillator in its §11.2.2 (Bender and Wu 1969). What grows is the number of diagrams: each diagram is worth about 1, and the number of pairings of `4n` legs is `(4n − 1)!!`.

**Example 3.22** (Factorial growth of the coefficients).

```text
--- Example 3.22: Factorial growth of the coefficients
   n    |c_n|              (2/3)^n n!/(sqrt2 pi n)   |c_(n+1)/c_n|   (4n+3)(4n+1)/(24(n+1))   2n/3
    5   6.852108e-01     7.113610e-01                 3.3542          3.3542                  3.3333
   10   1.390097e+03     1.416399e+03                 6.6780          6.6780                  6.6667
   20   8.157055e+12     8.233881e+12                13.3393         13.3393                 13.3333
  100   5.157017e+137     5.166696e+137                66.6679         66.6679                 66.6667
```

By `n = 100` the coefficient is `5 × 10¹³⁷`, and the ratio `66.6679` differs from `2n/3 = 66.6667` by only `0.0012`. The estimate approaches the exact values like `1 − 3/(16n)`. [§3.4.3](#343-instantons-and-large-orders) explains this correction: it is the first-order coefficient `c₁ = −1/8` of `Z` itself, reappearing in the large orders.

#### Optimal Truncation

A series is *asymptotic* to `Z` if, at fixed order `N`, the error of the partial sum `S_N = Σ_{n≤N} c_nλⁿ` vanishes faster than `λ^N` as `λ → 0`. Convergence would promise something else: that at fixed `λ` the error vanishes as `N → ∞`. An asymptotic series keeps the first promise and breaks the second. The terms `|c_n|λⁿ` shrink while their ratio `2nλ/3` is below 1 and grow afterwards, so the smallest term sits near

    N* ≈ 3/(2λ),

and stopping there, *optimal truncation*, leaves an error of the size of that term. With Stirling, `|c_{N*}|λ^{N*} ≈ e^{−N*}/√(πN*)`, which is `e^{−3/(2λ)}` up to a power of `λ`. The module's `zero_dim_partial_sums` returns all the `S_N`:

```python
def zero_dim_partial_sums(lam, nmax):
    vals, acc = [], 0.0
    for n in range(nmax + 1):
        dfact = float(np.prod(np.arange(4 * n - 1, 0, -2, dtype=float)))
        acc += (-lam / 24.0) ** n * dfact / math.factorial(n)
        vals.append(acc)
    return np.array(vals)
```

**Example 3.23** (Optimal truncation). The program compares the partial sums with the Bessel value at three couplings:

```text
--- Example 3.23: Optimal truncation
lam = 1: partial sums N = 0..6: 1.0000 0.8750 0.9661 0.8408 1.0954 0.4102 2.7085  (exact 0.9189)
lam = 1: best partial sum N = 1, 0.8750, relative error 4.8%
lam = 0.2: best N = 7 (3/(2 lam) = 7.5), error 5.52e-05 < next term 1.11e-04; e^(-3/(2 lam)) = 5.53e-04; N = 60 error 8.7e+26
  Z(0.2) = 0.97791537, S_7 = 0.97786016
lam = 0.1: best N = 15 (3/(2 lam) = 15.0), error 2.18e-08 < next term 4.43e-08; e^(-3/(2 lam)) = 3.06e-07; N = 60 error 6.8e+08
```

At `λ = 0.1` perturbation theory is excellent: optimal truncation at `N = 15` leaves an error of `2 × 10⁻⁸`, yet the 60th partial sum is off by `7 × 10⁸`. At `λ = 0.2` the best partial sum is `S₇ = 0.97786016` against `Z = 0.97791537`, consistent with `N* ≈ 7.5`. At `λ = 1` the best is the first-order one, `0.8750`, 4.8% low, and no partial sum is good to better than 4%. A navigator correcting a dead-reckoning fix with ever less reliable bearings improves the fix at first and then spoils it; the art is to stop at the right correction.

The printed values of `e^{−3/(2λ)}` sit ten to fourteen times above the actual errors. The power of `λ` in front, `1/√(πN*)`, accounts for a factor of 5 to 7, and the error at the best truncation is about half the next term, a fact the next topic explains.

#### Why the Error Is Below the First Omitted Term

In both cases the error at the best truncation is smaller than the first omitted term. That is not true of every alternating asymptotic series; it holds here because of a positivity property of `Z`. Substitute `t = x⁴/24` in the integral. Both signs of `x` give the same `t`, and `dx = 24^{1/4} t^{−3/4} dt/4`, so

    Z(λ) = ∫₀^∞ dt ρ(t) e^{−λt},     ρ(t) = (24^{1/4} / (2√(2π))) t^{−3/4} e^{−√(6t)} ≥ 0.

`Z` is the Laplace transform of a positive density; such a function is called *completely monotone*. Now Taylor's theorem with the Lagrange remainder says that for `u = λt ≥ 0`,

    e^{−u} − Σ_{k ≤ N} (−u)^k/k! = (−1)^{N+1} e^{−ξ} u^{N+1}/(N + 1)!,     0 ≤ ξ ≤ u,

which has the sign `(−1)^{N+1}` and is smaller in size than `u^{N+1}/(N + 1)!`, the first omitted term. Integrating against the positive weight `ρ(t)` preserves both properties. Hence `Z − S_N` has the sign `(−1)^{N+1}`, so the partial sums alternate around `Z`, and `|Z − S_N| < |c_{N+1}|λ^{N+1}`. (`Z` is in fact a Stieltjes function, `∫dμ(s)/(s + λ)` with a positive measure, because `ρ` is itself completely monotone, but the bound needs only `ρ ≥ 0`.)

**Example 3.24** (Why the error is below the first omitted term). The program checks the Laplace form at `λ = 1` by quadrature and then tests the alternation and the bound for every partial sum through `N = 20` at `λ = 0.2`:

```text
--- Example 3.24: Why the error is below the first omitted term
Laplace form: int_0^inf rho(t) e^(-t) dt = 0.9189189059;  Z(1) = 0.9189189059
lam = 0.2, N = 0..20: sign of S_N - Z alternates as (-1)^N: yes;  |S_N - Z| < |next term| for all N: yes
  |S_N - Z| / |next term| at N = 1, 7, 15: 0.800 0.499 0.328
```

The ratio of the error to the next term is 0.80 at `N = 1`, 0.50 at the optimal `N = 7`, and 0.33 at `N = 15`: always below 1, as proved. Near the optimum the next term and the one after are nearly equal and opposite, so the exact value sits about halfway between successive partial sums.

#### Exercises

**Exercise 3.27.** At `λ = 0.2`, which partial sum of `Z` is closest to the exact value?

<details><summary>Answer</summary>

`N = 7`, giving `0.97786016` against `Z(0.2) = 0.97791537`, an error of `5.5 × 10⁻⁵`. This is consistent with `N* ≈ 3/(2λ) = 7.5`.

</details>

**Exercise 3.28.** Show that `|c_{n+1}/c_n| = (4n + 3)(4n + 1)/(24(n + 1))`, and compare with `2n/3` at `n = 100`.

<details><summary>Answer</summary>

`(4n + 3)!!/(4n − 1)!! = (4n + 3)(4n + 1)`, `24^{n+1}/24ⁿ = 24` and `(n + 1)!/n! = n + 1`. At `n = 100` the ratio is `403·401/2424 = 66.6679`, against `2n/3 = 66.6667`. Expanding, `(16n² + 16n + 3)/(24(n + 1)) = 2n/3 + O(1/n)`.

</details>

**Exercise 3.29.** Estimate the smallest term at `λ = 0.1` from `e^{−N*}/√(πN*)` and compare with the exact one.

<details><summary>Answer</summary>

`N* = 15`: `e^{−15}/√(15π) = 4.456 × 10⁻⁸`. The exact `|c₁₅|(0.1)¹⁵ = 4.425 × 10⁻⁸`, within 0.7%. The optimal error of Example 3.23, `2.18 × 10⁻⁸`, is half of it.

</details>

### 3.4.3 Instantons and Large Orders

Why do the coefficients grow like `(2/3)ⁿ n!`, and why does the error stop at `e^{−3/(2λ)}`? Both numbers come from a single place: a saddle point of the action that exists only when the coupling is negative.

#### Dyson's Argument and the Negative-Coupling Saddle

Dyson (1952) gave the physical reason for the divergence without computing a single coefficient. If the series converged in a disc `|λ| < R`, then `Z` would be analytic there, also at small negative `λ`. But at `λ < 0` the integrand `e^{−x²/2 + |λ|x⁴/24}` grows without bound and the integral does not exist. The potential is a well with a rim, beyond which it falls forever; there is no stable ground state. So `Z` cannot be analytic at `λ = 0`. In quantum electrodynamics the same argument with `e² → −e²` says that if like charges attracted, the vacuum could lower its energy without limit by creating pairs and sorting them into clusters.

What does `Z` do at negative coupling? Write `λ = −g` with `g > 0`. The action `S(x) = x²/2 − gx⁴/24` has, besides the minimum at `x = 0`, two saddle points where `S′ = x − gx³/6 = 0`:

    x_s² = 6/g,     S(x_s) = 3/g − (g/24)(36/g²) = 3/(2g),     S″(x_s) = 1 − g x_s²/2 = −2.

These are the tops of the rim. The integral can be defined at negative `λ` by analytic continuation from positive `λ`, rotating the integration contour as `λ` rotates through the upper (or lower) half plane. The continued `Z(−g ± i0)` is complex, with an imaginary part that comes from the contour's passage over the saddles. Near each saddle the integrand is a Gaussian with negative curvature, along whose steepest-descent direction the contour runs; only half of that Gaussian lies on the rotated contour. The two saddles together give

    Im Z(−g + i0) ≈ −2 · ½ · (1/√(2π)) √(2π/|S″|) e^{−S(x_s)} = −e^{−3/(2g)}/√2.

In quantum mechanics the same imaginary part, for the energy of a metastable state, is half the decay rate by tunnelling through the barrier, and the saddle is the *bounce* or *instanton*, the path that tunnels (the advanced quantum mechanics book treated the double-well instanton in its §7.4.3). In zero dimensions the tunnelling is a contour that leaks over the rim.

The Bessel form makes the continuation exact. With `λ = −g + i0`, the argument `z = 3/(4λ)` becomes `w e^{−iπ}`, `w = 3/(4g)`, and the continuation formula of the Bessel function (NIST Digital Library of Mathematical Functions, §10.34), `K_ν(w e^{−iπ}) = e^{iπν}K_ν(w) + iπI_ν(w)`, gives, with `λ^{−1/2} = −i g^{−1/2}`,

    Im Z(−g + i0) = −(1/√2) √(3/(2πg)) e^{−3/(4g)} K_{1/4}(3/(4g)) = −Z(g) e^{−3/(2g)} / √2.

The imaginary part at negative coupling is the function at the opposite, positive coupling times the instanton factor: an exact identity, of which the saddle estimate is the first term.

**Example 3.25** (Negative coupling: the saddle and the imaginary part). The program evaluates the continued Bessel formula numerically just above the negative axis, `λ = g e^{i(π − 10⁻¹³)}`, and compares its imaginary part with the identity and with the saddle estimate:

```text
--- Example 3.25: Negative coupling: the saddle and the imaginary part
S(x) = x^2/2 - g x^4/24, g = 0.1: saddles at x = +-sqrt(6/g) = +-7.7460, S = 15.0000 = 3/(2g), S'' = -2
   g      Im Z(-g + i0), continued Bessel   -Z(g) e^(-3/(2g))/sqrt2   saddle -e^(-3/(2g))/sqrt2
   0.1   -2.13776215e-07                  -2.13776214e-07             -2.16305605e-07
   0.2   -3.82452639e-04                  -3.82452639e-04             -3.91089709e-04
   0.5   -3.35123523e-02                  -3.35123523e-02             -3.52047737e-02
   1.0   -1.44984130e-01                  -1.44984130e-01             -1.57776849e-01
```

The continued Bessel function and the identity agree to eight significant digits. The saddle estimate misses the factor `Z(g)`, which tends to 1 as `g → 0`: it is 1.2% high at `g = 0.1` and 8.8% at `g = 1`. The imaginary part is exponentially small, `2 × 10⁻⁷` at `g = 0.1`. Perturbation theory cannot see it at any order, because `e^{−3/(2g)}` has a Taylor series at `g = 0` whose every coefficient vanishes.

#### A Dispersion Relation for the Coefficients

The imaginary part on the negative axis determines every coefficient of the series. `Z(λ)` is analytic in the plane cut along the negative real axis, it vanishes like `λ^{−1/4}` as `|λ| → ∞`, and its asymptotic expansion holds uniformly up to the cut. Apply Cauchy's formula for `Z(λ)/λ^{n+1}` on a keyhole contour: a large circle, which contributes nothing; a small circle around the origin, which in the limit gives the coefficient `c_n` (the smaller the circle, the better the asymptotic series describes `Z` on it); and the two banks of the cut, which contribute the discontinuity `Z(−g + i0) − Z(−g − i0) = 2i Im Z(−g + i0)`. The result is exact:

    c_n = (1/π) ∫_{−∞}^0 dλ Im Z(λ + i0)/λ^{n+1} = ((−1)ⁿ / (π√2)) ∫₀^∞ dg Z(g) e^{−3/(2g)} g^{−n−1}.

At large `n` the integrand peaks at small `g ≈ 3/(2n)`, where `Z(g) ≈ 1`, and `∫₀^∞ g^{−n−1} e^{−3/(2g)} dg = (2/3)ⁿ (n − 1)!`. So

    c_n ≈ (−1)ⁿ (2/3)ⁿ (n − 1)! / (π√2),

which is the large-order estimate of [§3.4.2](#342-the-series-is-asymptotic): the `(2/3)ⁿ` is `1/S(x_s)` per order, and the `n!` is the Gamma function of the dispersion integral. Expanding `Z(g) = Σ_k c_k g^k` inside the integral gives the corrections, `c_n/c_n^{lead} ≈ Σ_k c_k (3/2)^k (n − 1 − k)!/(n − 1)!`. The low-order coefficients of the series reappear in the corrections to its high-order ones, a first glimpse of what is called *resurgence*.

**Example 3.26** (The coefficients from the discontinuity). The program evaluates the dispersion integral by quadrature, using SciPy's `kve` for `Z(g)` so that no exponential overflows, and compares with the exact coefficients and the leading estimate:

```text
--- Example 3.26: The coefficients from the discontinuity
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

The dispersion integral reproduces the exact fractions to ten digits at every order, from `c₁ = −1/8` to `c₂₀ = 8.2 × 10¹²`. The leading saddle term is 20% high at `n = 1` and 1% high at `n = 20`. The first correction, `1 − (1/8)(3/2)/(n − 1)`, is the figure-eight `c₁ = −1/8` at work, and adding the corrections from `c₂`, `c₃` and `c₄` reproduces the ratio `0.990670` to `2 × 10⁻⁶`. This makes Dyson's argument quantitative: the tunnelling rate out of the false vacuum at negative coupling, `∝ e^{−3/(2|λ|)}`, gives `Z` a branch cut along `λ < 0`, and a dispersion relation turns the discontinuity into coefficients growing like `(2/3)ⁿ n!`. The growth is fixed by the instanton action. In field theory the same reasoning, due to Lipatov and to Bender and Wu for the anharmonic oscillator, relates the large orders of perturbation theory to classical solutions of the Euclidean field equations at negative coupling (Zinn-Justin's book develops it in full); Chapter 11 meets the instantons of gauge theories.

#### What Perturbation Theory Cannot See

Two lessons follow. First, the best accuracy of the coupling series, about `e^{−3/(2λ)}`, is limited by exactly the effect the series cannot represent, the instanton. The limit is not numerical: the coefficients are exact, and no precision of arithmetic would push the optimal error below that level. Second, at strong coupling there is no useful truncation at all. At `λ = 1` no partial sum of `Z` is good to better than 4%, and `Γ` is not "`S` plus small corrections". It has to be computed another way: by an exact Legendre transform of the exact `W`, which keeps it convex ([Chapter 8](08-effective-potential.md)), or by Monte Carlo on a lattice ([Chapter 12](12-lattice-field-theory.md)).

The loop expansion fails more gracefully, and its failure is instructive. In a background `φ` the effective coupling of the fluctuations is not `λ` but the dimensionless ratio of the quartic vertex to the square of the curvature, `S⁗/S″² = λ/(1 + λφ²/2)²`, which is what the two-loop bracket is made of. A large background stiffens the fluctuations and weakens their interaction.

**Example 3.27** (Strong coupling: the loop expansion against the exact Γ). At `λ = 1` and `ħ = 1` the program compares the exact `Γ(φ)` with the classical action, the one-loop and the two-loop approximations:

```text
--- Example 3.27: Strong coupling: the loop expansion against the exact Gamma
lam = 1, hbar = 1:
   phi  exact Gamma           S   S + 1 loop  S + 1 + 2 loops   lam/S''^2
   0.0    0.084557    0.000000    0.000000     0.125000        1.0000
   1.0    0.777165    0.541667    0.744399     0.775263        0.4444
   2.0    3.218398    2.666667    3.215973     3.217516        0.1111
   4.0   19.764998   18.666667   19.765279    19.764993        0.0123
```

At `φ = 0`, where the effective coupling is 1, the loop expansion is poor: the one-loop term vanishes, and two loops give `0.125` against `0.0846`. At `φ = 1` two loops are within `0.002`, at `φ = 2` within `0.001`, and at `φ = 4`, where `λ/S″² = 0.012`, within `6 × 10⁻⁶`. The same theory at the same coupling is strongly coupled near the origin and weakly coupled far from it. That is the basis of [Chapter 8](08-effective-potential.md)'s use of the one-loop effective potential away from the origin, and the reason its failure near the origin, where it would predict a non-convex `Γ`, must be taken seriously.

#### Exercises

**Exercise 3.30.** Continue to `λ < 0`. Show that `S(x) = x²/2 − |λ|x⁴/24` has saddles at `x² = 6/|λ|` with `S = 3/(2|λ|)`, and explain why this fixes the large-order growth of the coefficients.

<details><summary>Answer</summary>

`S′ = x − |λ|x³/6 = 0` gives `x² = 6/|λ|`, and `S = 3/|λ| − (|λ|/24)(36/λ²) = 3/(2|λ|)`. The tunnelling rate out of the false vacuum at `x = 0` is `∝ e^{−3/(2|λ|)}`, so `Z(λ)` has a branch cut along `λ < 0` with a discontinuity `∝ e^{−3/(2|λ|)}`. The dispersion relation turns that discontinuity into coefficients `c_n ∝ (−1)ⁿ(2/3)ⁿ n!` at large `n`: the growth is fixed by the instanton action, `(2/3)ⁿ = (1/S(x_s))ⁿ` at `|λ| = 1`.

</details>

**Exercise 3.31.** Use the exact identity to compute `Im Z(−0.05 + i0)`, and compare its size with the optimal-truncation error at `λ = 0.05`.

<details><summary>Answer</summary>

`Z(0.05) = 0.99396`, so `Im Z = −0.99396·e^{−30}/√2 = −6.58 × 10⁻¹⁴`. The optimal truncation at `λ = 0.05` stops near `N* = 30`, with an error of order `e^{−30}/√(30π) ≈ 10⁻¹⁴`: the ambiguity of the series and the non-perturbative imaginary part are of the same size, as they must be.

</details>

**Exercise 3.32.** Explain why the loop expansion of Example 3.27 improves at large `φ`, while the coupling expansion of `Z` cannot be improved at `λ = 1` by any choice of truncation.

<details><summary>Answer</summary>

Each loop order of `Γ(φ)` resums all orders of `λ` at fixed `ħ` power, and the true expansion parameter of the fluctuations about `φ` is `S⁗/S″² = λ/(1 + λφ²/2)²`, which falls like `φ⁻⁴`. The series of `Z` at `φ = 0` has the fixed parameter `λ = 1`; its smallest term, about `e^{−3/2}/√π`, is of order 10%, so no partial sum can do better than a few per cent.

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
