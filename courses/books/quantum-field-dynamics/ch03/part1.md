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

@@3.1@@

The even moments `1, 3, 15, 105, 945` are the numbers of pairings: Wick's theorem for one variable, with no operators anywhere ([§1.2.2](01-path-integrals.md#122-moments-and-wicks-theorem) met the same counts).

#### Many Variables and the Free Field

For `N` variables with `S₀ = ½xᵀAx`, [§1.2.1](01-path-integrals.md#121-one-variable-then-many) found `Z₀[J] = (2π)^{N/2}(det A)^{−1/2} exp(½JᵀGJ)` with `G = A⁻¹`. Two derivatives leave `G_ij`; four leave `G_ijG_kl + G_ikG_jl + G_ilG_jk`, because the `J`'s enter the exponent in pairs and the derivatives are used up in pairs. For a field ([§1.3.1](01-path-integrals.md#131-the-propagator-is-the-inverse-of-the-kinetic-operator)), `i` becomes a point `x`, sums become integrals and `∂/∂J_i` becomes `δ/δJ(x)`:

    Z₀[J] = Z₀[0] exp(½ ∫dᵈx dᵈy J(x) G(x − y) J(y)),     G = (−∂² + m²)⁻¹.

**Example 3.2** (Two sites: Z₀[J] = Z₀[0] exp(JGJ/2) and Wick pairings). The smallest lattice field is two sites on a periodic chain. `free_field_kernel((2,), 1.0)` builds its `A`: each site is both neighbours of the other, so the off-diagonal entries are `−2` and the diagonal `2 + m² = 3`. The program compares `Z₀[J]/Z₀[0]` in closed form and on a grid, and three four-field moments on the grid with the pairings:

@@3.2@@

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

@@3.3@@

Written as `Σ_E (coefficient) J^E/E!`, the polynomial `J⁴ + 6J² + 3` says that at order `λ` the term with no source is `−λ/8`, the term with two is `−(λ/2)J²/2!`, the term with four is `−λJ⁴/4!`. Each is a diagram. The constant is the *figure-eight*, a vertex with its legs closed into two self-loops; the `J²` term is the *tadpole*, a line through a vertex with one self-loop; the `J⁴` term is the *cross*, four sources on one vertex. A `J` is a line ending on a source. The last line is the unnormalized two-point function at first order: of its 15 pairings, 12 give the tadpole (`12/24 = 1/2`) and 3 give a free line beside a disconnected figure-eight (`3/24 = 1/8`). In `d` dimensions each line carries `G(x − y)`, each vertex `−λ` and an integral over its position: the position-space Feynman rules, with the Euclidean vertex `−λ` in place of the Minkowski `−iλ`.

#### Symmetry Factors by Counting

At order `n` with `E` external points the prefactor is `(1/n!)(−λ/4!)ⁿ`, and the moment is a sum over pairings of `4n + E` fields. Relabelling the vertices and the legs at each vertex, `n!(4!)ⁿ` operations, maps a pairing to one with the same value. If each gave a new pairing, the prefactor would cancel exactly; but some give back the same pairing, such as flipping a self-loop. By the orbit–stabilizer theorem a diagram then arises from `n!(4!)ⁿ/S` pairings and carries

    (−λ)ⁿ / S × (product of propagators),     S = n! (4!)ⁿ / (number of pairings that give it),

where the *symmetry factor* `S` counts the relabellings that map the diagram onto itself with the external points fixed (the quantum field theory book, §5.3.2). By inspection: 2 for each self-loop, `k!` for `k` lines joining the same two vertices, and the vertex permutations that leave the picture unchanged. The program finds `S` by brute force instead. It enumerates the pairings with `qfd.wick_pairings`, reduces each to a canonical multigraph by trying every relabelling of the vertices, and counts. It also counts loops, `L = I − V + 1` (internal lines minus vertices plus one), and tests one-particle irreducibility, defined in [§3.3.2](#332-one-particle-irreducibility):

**Example 3.4** (Symmetry factors by counting contractions).

@@3.4@@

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

@@3.5@@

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

@@3.6@@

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
