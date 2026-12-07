
## 7.3 Real-Space Renormalization

Kadanoff's idea was to coarse-grain the lattice itself: sum over some of the spins, and write the result as the same kind of model on a coarser lattice with new couplings. It is Wilson's RG of [§6.3.1](06-renormalization-group.md#631-integrating-out-a-momentum-shell) in position space, like reducing a photograph pixel block by pixel block and asking which features survive. In one dimension it is exact; in two it needs an approximation, which already shows how universality arises.

### 7.3.1 Exact Decimation of the Ising Chain

The chain is the one case where coarse-graining reproduces exactly the same model with a new coupling.

#### Summing Every Second Spin

In the zero-field chain `Z = Σ_{s} Π_i e^{K sᵢsᵢ₊₁}`, each even spin sits between neighbours `s₁` and `s₂`. Summing it out, **decimating** it, gives

    Σ_{s=±1} e^{Ks(s₁+s₂)} = 2 cosh(K(s₁ + s₂)),

which is `2 cosh 2K` for `s₁ = s₂` and 2 for `s₁ = −s₂`. Writing it as `A e^{K's₁s₂}` and matching both cases, `Ae^{K'} = 2 cosh 2K` and `Ae^{−K'} = 2`:

    e^{2K'} = cosh 2K,    A = 2√(cosh 2K),    tanh K' = tanh² K.

Decimating all even spins of an `N`-ring leaves an `N/2`-ring with coupling `K'`, `Z_N(K) = A^{N/2} Z_{N/2}(K')`, with nothing approximated. The module's `decimate_chain(K)` returns `(K', A)`.

**Example 7.16** (decimating an 8-spin ring). The program checks the identity for all `(s₁, s₂)`, then compares `Z₈(K)` from all 256 states (`ising_ring_partition_brute`), from the transfer matrix (`ising_ring_partition`, `(2 cosh K)^N + (2 sinh K)^N`) and from one decimation:

```text
@@7.16@@
```

Three routes, one number. The coarse chain is hotter: `K' = 0.6625 < 1`.

#### The Flow and the Correlation Length

In the chain `⟨s₀s_r⟩ = tanh^r K`, a bias compounded along `r` noisy links (the computational-physics book, §10.3.1), so `ξ = −1/ln tanh K`, the closed form of the transfer-matrix `ising_chain_correlation_length` of [§2.4.2](02-euclidean-lattice.md#242-partition-functions-and-the-ising-chain). Decimation preserves correlations exactly: spins `r` apart become `r/2` apart, and `tanh^r K = tanh^{r/2} K'`. In new lattice units the correlation length halves, `ξ(K') = ξ(K)/2`.

Every RG step with scale factor `b` has `ξ → ξ/b`, so a **fixed point** `K* = R(K*)` has `ξ = 0` or `ξ = ∞`. For the chain, `tanh K* = tanh² K*` gives `K* = 0` (infinite temperature) and `K* = ∞` (zero temperature). Every finite `K` flows to 0: no finite-temperature transition, the RG version of the domain-wall argument of [§7.2.3](07-critical-phenomena.md#723-where-mean-field-fails).

**Example 7.17** (the flow of the chain and its correlation length). From `K = 1`, with `ξ` from the closed form and from the transfer-matrix eigenvalues:

```text
@@7.17@@
```

The ratio is 0.5 at every step, and five steps leave nearly free spins. Near `K = ∞` the flow is slow, `K' ≈ K − ½ ln 2`: the zero-temperature fixed point is only marginally unstable, which is why `ξ ≈ ½e^{2K}` grows exponentially rather than as a power as `T → 0`.

#### The Free Energy from the Flow

The constant `A` carries the free energy of the spins summed out. With `g(K) = lim (1/N) ln Z_N`, the recursion reads

    g(K) = ½ ln A(K) + ½ g(K'),

so `g(K) = Σ_{n=0}^{M−1} 2^{−(n+1)} ln A(K_n) + 2^{−M} g(K_M)`, and `g(K_M) → ln 2` as `K_M → 0`. Each step books the free energy of half the remaining degrees of freedom, as Wilson's momentum-shell RG books a field-independent constant for each shell it integrates out.

**Example 7.18** (the free energy from the flow). From `K = 1`, against the exact `ln(2 cosh K)`:

```text
@@7.18@@
```

Eight steps give twelve digits, because the flow reaches `K ≈ 0` quickly and the remainder falls like `2^{−M} K_M²`.

#### Exercises

**Exercise 7.16.** A chain at `K = 2` has what correlation length? How many exact decimations bring `ξ` below one lattice spacing?

<details><summary>Answer</summary>

`ξ = −1/ln tanh 2 = 27.296`. Each step halves it, so `⌈log₂ 27.3⌉ = 5` decimations: `27.3 → 13.6 → 6.8 → 3.4 → 1.7 → 0.85`.

</details>

**Exercise 7.17.** Show that `K' = ½ ln cosh 2K` implies `tanh K' = tanh² K`, and that `K' < K` for `0 < K < ∞`.

<details><summary>Answer</summary>

`tanh K' = (e^{2K'} − 1)/(e^{2K'} + 1) = (cosh 2K − 1)/(cosh 2K + 1) = sinh² K/cosh² K`. Since `0 < tanh K < 1`, `tanh² K < tanh K`, so `K' < K`.

</details>

**Exercise 7.18.** Decimate two of every three spins (`b = 3`). Show that `tanh K' = tanh³ K` and that `ξ` shrinks by 3. Evaluate `K'` for `K = 1`.

<details><summary>Answer</summary>

Write each bond as `cosh K (1 + tanh K sᵢsⱼ)`; summing the two interior spins kills every term except `1 + tanh³K s₁s₂`. So `tanh K' = tanh³ K = 0.4417`, `K' = 0.474396`, and `ξ(K') = −1/(3 ln tanh K) = ξ(K)/3`.

</details>

**Exercise 7.19.** Show that `g(K) = ln(2 cosh K)` satisfies `g(K) = ½ ln A(K) + ½ g(K')`.

<details><summary>Answer</summary>

The claim is `cosh² K' = cosh⁴ K/c` with `c = cosh 2K`. From `e^{2K'} = c`, `cosh² K' = (c + 2 + 1/c)/4 = (c + 1)²/(4c)`, and `cosh² K = (c + 1)/2` gives the same.

</details>

### 7.3.2 The Migdal–Kadanoff Approximation

In two dimensions decimation does not close on nearest-neighbour couplings. The Migdal–Kadanoff approximation forces it to, at a price.

#### Couplings Proliferate in Two Dimensions

Decimate the square lattice on a checkerboard. A removed spin with neighbours `s₁ … s₄` contributes `2 cosh(KS)`, `S = Σsᵢ`, which takes three distinct values for `|S| = 4, 2, 0`, so it needs three parameters:

    2 cosh(KS) = exp[c + g Σ_{i<j} sᵢsⱼ + q s₁s₂s₃s₄].

The pair sum `(S² − 4)/2` is 6, 0, −2 and the four-spin product 1, −1, 1 for `|S| = 4, 2, 0`, so

    ln 2cosh 4K = c + 6g + q,    ln 2cosh 2K = c − q,    ln 2 = c − 2g + q,

with solution `g = ⅛ ln cosh 4K`, `q = ⅛ ln cosh 4K − ½ ln cosh 2K`, `c = ln 2 + ½ ln cosh 2K + ⅛ ln cosh 4K`. The remaining sites form a square lattice rotated by 45°, spacing `√2`. Adjacent corners border two removed sites and get a nearest-neighbour coupling `2g = ¼ ln cosh 4K`; diagonal corners get a next-nearest `g`; each square gets a four-spin `q`. The next step generates still more couplings: the flow lives in an infinite-dimensional space, as Wilson's RG generates every operator the symmetry allows ([§6.3.2](06-renormalization-group.md#632-relevant-irrelevant-and-marginal)).

**Example 7.19** (decimating one site of the square lattice). At `K = K_c` the program fits the three couplings to all 16 configurations by least squares:

```text
@@7.19@@
```

The residual is zero: for one site the three couplings are the complete answer. The next-nearest coupling is half the nearest, so a truncation to nearest neighbours discards a coupling half as large as the one it keeps.

#### Moving Bonds

Migdal and Kadanoff (Kadanoff 1976) keep one coupling by construction: **move bonds** until decimation is one-dimensional. For `b = 2`, shift the vertical bonds of every second column onto the neighbouring retained column, doubling them to `2K`; the emptied columns now sit on horizontal chains, and decimating them turns the horizontal bonds into `½ ln cosh 2K`. Repeat in the other direction: the horizontal bonds double to `ln cosh 2K`, and the vertical chains, whose bonds are `2K`, decimate to `½ ln cosh 4K`. One full step produces both orderings, one per direction:

    double, then decimate:  K' = ½ ln cosh 4K,
    decimate, then double:  K' = ln cosh 2K.

The usual simplification applies one map to both directions; `migdal_kadanoff_2d(K, bond_moving_first)` implements both. In `d` dimensions the doubling becomes `2^{d−1}`.

Bond moving costs nothing in an aligned state and matters little at high temperature; in between it is uncontrolled, with no small parameter. It is exact only on hierarchical ("diamond") lattices built for it. But the map has a nontrivial fixed point. For small `K`, `½ ln cosh 4K ≈ 4K² < K`: weak couplings die. For large `K`, `≈ 2K − ½ ln 2 > K`: strong couplings grow (in 1D it was `K − ½ ln 2`). In between a `K*` flows nowhere: the critical point.

**Example 7.20** (Migdal–Kadanoff fixed points). `rg_fixed_point_1d` finds `K*` by `brentq` and returns `ν = ln 2/ln R'(K*)` ([§7.3.3](07-critical-phenomena.md#733-fixed-points-and-universality)). As a check, the program iterates the inverse map `K = ¼ arccosh(e^{2K'})`, under which the repelling fixed point attracts:

```text
@@7.20@@
```

The two orderings put `T_c` at 3.28 and 1.64, either side of 2.27, with `ν = 1.34` against 1. Migdal–Kadanoff knows that the chain has no transition and the square lattice has one, which mean field does not, but it is not quantitative.

#### Duality of the Two Orderings

With `Dbl(K) = 2K` and `Dec(K) = ½ ln cosh 2K`, `R₁ = Dec ∘ Dbl` and `R₂ = Dbl ∘ Dec = Dbl ∘ R₁ ∘ Dbl⁻¹`. So `K₂* = 2K₁*`, and conjugate maps have the same slope at their fixed points: the same `ν`. More surprisingly, the Kramers–Wannier duality `D`, `tanh D(K) = e^{−2K}`, also conjugates them. With `sinh 2D(K) = 1/sinh 2K`, `cosh 2D(K) = coth 2K` and `tanh(ln y) = (y² − 1)/(y² + 1)`,

    tanh R₂(D(K)) = sinh² 2D/(cosh² 2D + 1) = 1/(cosh² 2K + sinh² 2K) = 1/cosh 4K = e^{−2R₁(K)},

so `D ∘ R₁ = R₂ ∘ D`, and `D` maps the fixed point of `R₁` to that of `R₂`. Hence `D(K*) = 2K*`, i.e. `tanh 2K* = e^{−2K*}`; with `x = e^{−2K*}` this is the cubic

    x³ + x² + x − 1 = 0.

`D` is decreasing and swaps `K*` and `2K*`, so its own fixed point, Onsager's self-dual `K_c`, lies between them. The bracketing is not luck.

**Example 7.21** (the two orderings are dual). The program solves the cubic, computes `R'(K*) = 2 tanh 4K* = 4x/(1 + x²)`, and checks `D ∘ R₁ = R₂ ∘ D`:

```text
@@7.21@@
```

The fixed point and `ν` follow in closed form, and the conjugation holds to ten digits.

#### Exercises

**Exercise 7.20.** Solve the three matching equations for `g`, `q` and `c`.

<details><summary>Answer</summary>

First minus third: `ln cosh 4K = 8g`. The second gives `c = ln 2cosh 2K + q`; in the third, `0 = ln cosh 2K + 2q − 2g`, so `q = g − ½ ln cosh 2K`, and then `c = ln 2 + ½ ln cosh 2K + ⅛ ln cosh 4K`.

</details>

**Exercise 7.21.** Show that `R₂(K) = 2R₁(K/2)`, and deduce `K₂* = 2K₁*` and `R₂'(K₂*) = R₁'(K₁*)`.

<details><summary>Answer</summary>

`2R₁(K/2) = ln cosh 2K = R₂(K)`. Then `R₂(2K₁*) = 2R₁(K₁*) = 2K₁*`, and differentiating, `R₂'(K) = R₁'(K/2)`.

</details>

**Exercise 7.22.** In three dimensions Migdal–Kadanoff gives `K' = ½ ln cosh 8K` or `K' = 2 ln cosh 2K`. Find both `T_c` and `ν`, and compare with the simple-cubic `T_c = 4.5115` and `ν = 0.630`.

<details><summary>Answer</summary>

`T_c = 15.32` and 3.83, related by `K₂* = 4K₁*`, and `ν = 1.065` for both. The bracket is a factor of four wide and `ν` 70% too large: moving more bonds further makes the approximation worse as `d` grows, and no self-duality pins the bracket in 3D.

</details>

### 7.3.3 Fixed Points and Universality

The exponents come from the flow near its fixed point, and only from there. That is the mechanism of universality.

#### Linearizing at the Fixed Point

Near `K*`, one step gives `δK' = λ δK` with `λ = R'(K*)`. For `λ > 1` the deviation grows: `K` is **relevant**. After `n` steps `δK_n = λⁿ δK₀` while the lattice spacing has grown by `bⁿ`; the flow leaves the fixed point when `δK_n ~ 1`, after `n* = ln(1/δK₀)/ln λ` steps, where `ξ` is a few spacings. In original units

    ξ ≈ b^{n*} = δK₀^{−ln b/ln λ},    ν = ln b/ln λ = 1/y_t,    y_t = ln λ/ln b,

with `δK₀ ∝ t`. The RG eigenvalue `y_t` is the one of [§6.4.1](06-renormalization-group.md#641-fixed-points-and-their-linearization), where the flow was continuous with `b = e^{−Δt}`. The scaling hypothesis follows too: near the fixed point `t → b^{y_t}t` and `h → b^{y_h}h`, while the free energy per site obeys `f_s(t, h) = b^{−d} f_s(b^{y_t}t, b^{y_h}h)`. Choosing `b = |t|^{−1/y_t}` gives Widom's form with `2 − α = d/y_t` and `Δ = y_h/y_t`. Hyperscaling is built in.

**Example 7.22** (deviations grow by `R'(K*)` per step). From `10⁻⁶` above the Migdal–Kadanoff fixed point:

```text
@@7.22@@
```

The ratio is `R'(K*) = 2^{1/ν}`, drifting only as `δK` grows and curvature enters. Linearization is exact as `δK → 0`, the limit in which exponents are defined.

#### A Two-Coupling Flow and Its Critical Line

Universality needs more than one coupling. Maris and Kadanoff (1978) kept the next-nearest coupling `L` of Example 7.19 and expanded to second order: `¼ ln cosh 4K ≈ 2K²`, `⅛ ln cosh 4K ≈ K²`, and an old next-nearest bond, along the diagonal of an old plaquette, already joins two new nearest neighbours, adding `L`. Dropping the four-spin term and what `L` itself generates, with `b = √2`,

    K' = 2K² + L,    L' = K².

The fixed point solves `K = 3K²`: `(K*, L*) = (1/3, 1/9)`. The linearized map `M = [[4K*, 1], [2K*, 0]]` has eigenvalues `(2 ± √10)/3 = 1.7208` and `−0.3874`. One direction is relevant, with `ν = ln √2/ln 1.7208 = 0.6385`; the other is **irrelevant** (`|λ| < 1`). The points that flow *into* the fixed point form the **critical line**. A model with `L = 0` is critical where the line crosses the `K` axis, one with `L = 0.05` elsewhere; both flow into the same fixed point and leave it, if slightly off the line, along the same relevant direction. So `T_c` depends on the microscopic couplings and `ν` does not.

**Example 7.23** (a two-coupling flow and its critical line). For three `L₀` the program finds `K_c(L₀)` by bisection on the fate of the flow and follows the critical point:

```text
@@7.23@@
```

Three different critical couplings, one destination: after 16 steps all sit on `(1/3, 1/9)`. For `L₀ = 0`, `T_c = 2.55` is closer to Onsager than either Migdal–Kadanoff bracket, but `ν = 0.64` is far from 1: the truncation gets the structure right and the numbers wrong. A systematic method is the subject of Section 7.4.

#### Exercises

**Exercise 7.23.** Derive `ν = ln b/ln λ` from `ξ(K) = b ξ(R(K))`, assuming `ξ ∝ |K − K*|^{−ν}`.

<details><summary>Answer</summary>

`|δK|^{−ν} = b|λδK|^{−ν}`, so `bλ^{−ν} = 1`. For the chain, `R'(0) = 0`: no fixed point at finite `K` is unstable, so no exponent arises.

</details>

**Exercise 7.24.** Show that the critical line passes through `(1/3, 1/9)` with slope `dK_c/dL₀ = −1/λ₁` there.

<details><summary>Answer</summary>

The fixed point flows to itself. Near it the critical line has no component along the relevant direction, measured by the left eigenvector `vᵀM = λ₁vᵀ`; its second column gives `v_K = λ₁v_L`, so the line is `λ₁δK + δL = 0`, slope `−1/λ₁ = −0.5811`. The program finds `K_c(1/9) = 0.333333` and the same slope by bisection.

</details>

**Exercise 7.25.** Evaluate `y₂ = ln|λ₂|/ln b` for `λ₂ = −0.3874`, and relate it to the corrections to scaling of Example 7.3.

<details><summary>Answer</summary>

`y₂ = −2.736`. A deviation along the irrelevant direction shrinks by `|λ₂|` per step, to `|λ₂|⁴ = 0.0225` after four (alternating in sign). A microscopic model starts with such a deviation, so observables carry relative corrections `∝ |t|^{ων}` with `ω = −y₂`: the drift of Yang's effective exponent.

</details>
