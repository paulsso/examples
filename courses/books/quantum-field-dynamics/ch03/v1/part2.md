
## 3.2 Connected Diagrams and W = ln Z

The expansion of `Z` contains every diagram, including pieces that float free of the external points and products of unrelated pieces. Taking the logarithm removes them all at once. This sub chapter shows why, and reads `W = ln Z` as a cumulant generating function and a free energy.

### 3.2.1 Exponentiation and Vacuum Bubbles

A diagram in several pieces is the product of its pieces, and the sum over all such products is an exponential.

#### Disconnected Diagrams Are Products

Let `C₁, C₂, …` be the connected vacuum diagrams with their weights `(−λ)^{n_i}/S_i`. A general vacuum diagram has `k₁` copies of `C₁`, `k₂` of `C₂`, and so on, and its value is

    Π_i C_i^{k_i} / k_i!.

The product is clear: with no lines between pieces, everything factorizes. The `1/k_i!` comes from the labels. Distributing the `n` vertex labels among the pieces is a multinomial coefficient that turns the overall `1/n!` into the `1/n_i!` each piece needs; but swapping two identical copies as wholes produces no new pairing, an extra symmetry of size `k_i!`. Summing over all `k_i` independently,

    Z = Σ_{k₁, k₂, …} Π_i C_i^{k_i}/k_i! = exp(Σ_i C_i),     W ≡ ln Z = Σ connected vacuum diagrams.

With sources the same argument makes `W[J]` the sum of all connected diagrams, each external line ending on a `J`. Statistical mechanics knows the theorem as the *cluster expansion*: the logarithm of the partition function of a dilute gas is a sum over connected clusters, which is why the free energy is extensive.

**Example 3.6** (Z = exp(connected vacuum diagrams)). The program sums the connected vacuum diagrams only, exponentiates exactly, and compares with all vacuum diagrams (Example 3.5):

@@3.7@@

The connected diagrams give `W = −λ/8 + λ²/12 − 11λ³/96 + …`, and their exponential is `Z`. The disconnected part is the pair of figure-eights at second order, `(1/8)²/2!`, and at third order a figure-eight beside a dumbbell (`1/128`) or a basketball (`1/384`), plus three figure-eights (`1/3072`), together `−11/1024`. In `d` dimensions each connected vacuum diagram has one free overall position integral, so `W` is proportional to the volume while `Z` is exponential in it. `W` per volume is the vacuum energy density, or at finite temperature the free energy density; `Z` itself has no infinite-volume limit.

#### Bubbles Cancel in Normalized Correlators

A correlation function is a ratio, `⟨x²⟩ = ∫dx x² e^{−S}/∫dx e^{−S}`. Each diagram of the numerator is a part attached to the external points times vacuum pieces, and the vacuum pieces sum to `exp(Σ_i C_i) = Z` whatever the attached part. So the denominator cancels them:

    ⟨x₁⋯x_E⟩ = sum of all diagrams with no vacuum bubbles.

This is the job of the Gell-Mann–Low denominator in the operator language (the quantum field theory book, §5.3.3); here it follows in one line from exponentiation.

**Example 3.7** (Vacuum bubbles cancel in ⟨x²⟩). The program expands numerator and denominator as exact series, divides, and compares with the connected two-point diagrams:

@@3.8@@

The numerator starts `1 − 5λ/8`, the tadpole `1/2` plus the line beside a figure-eight `1/8` of Example 3.2. After division only the tadpole is left, and at second order the three connected diagrams of Example 3.3, `1/4 + 1/4 + 1/6 = 2/3`. The third coefficient, `−11/8`, sums ten diagrams (the quantum field theory book, §5.3.3). At `λ = 0.05` the series through `λ³` is `2.0 × 10⁻⁵` below quadrature, close to the next term `(34/9)λ⁴ = 2.4 × 10⁻⁵`. Not every surviving term is connected: the four-point function keeps `⟨x₁x₂⟩⟨x₃x₄⟩`. Only pieces with no external point cancel; removing products of lines needs the logarithm with sources on.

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

**Example 3.8** (Connected functions are derivatives of W). At `λ = 1` the program takes finite differences of `zero_dim_w(lam, J)` at seven sources spaced by `0.01` and compares them with the cumulants built from the moments `zero_dim_w(lam, moment=k)`:

@@3.9@@

The two routes agree to the `O(h²)` accuracy of the differences. The variance has dropped from 1 to 0.75, and `G_c^{(4)} = −0.193` has the sign of the cross, `−λ`: a repulsive `x⁴` penalizes large excursions, so the distribution has thinner tails and a flatter top than a Gaussian of the same variance.

#### W as a Free Energy

[Chapter 2](02-euclidean-lattice.md) identified the Euclidean path integral with a partition function. For a magnet in a field `h`, `Z(h) = Σ e^{−β(H − hM)}` and `ln Z = −βF`; differentiating with respect to `βh` brings down `M` as differentiating with respect to `J` brings down `x` (the computational-physics book made the same point in §10.1.1):

| field theory | statistical mechanics |
|---|---|
| source `J` | `βh` |
| `W = ln Z` | `−βF` |
| `⟨x⟩_J = W′(J)` | magnetization `⟨M⟩` |
| `G_c^{(2)} = W″` | `⟨M²⟩ − ⟨M⟩² = Tχ` |

The ratio `−G_c^{(4)}/G_c^{(2)2}` measures the *shape* of the distribution, not its width. The computational-physics book used it in §10.3.3 as the Binder cumulant, `U = 1 − ⟨M⁴⟩/(3⟨M²⟩²) = −G_c^{(4)}/(3G_c^{(2)2})` for a symmetric distribution.

**Example 3.9** (The shape of the distribution: −G4/G2² from Gaussian to Ising). The program follows the ratio from `λ = 0` to `10⁴` and compares with the pure quartic weight, for which `⟨x^{2k}⟩ ∝ Γ((2k + 1)/4)`, and with one Ising spin `s = ±1`, `Z = cosh J`:

@@3.10@@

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
