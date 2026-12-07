
## 7.4 Universality and the ε-Expansion

Real-space RG shows the mechanism but not the numbers. Wilson and Fisher (1972) treated the dimension as a continuous parameter and expanded about four dimensions, where the Gaussian fixed point is marginal and a new fixed point appears at small coupling.

### 7.4.1 Exponents from the Wilson–Fisher Point

[§6.4.2](06-renormalization-group.md#642-the-wilsonfisher-point-and-universality) found the fixed point and its stability matrix. Here its eigenvalues become exponents.

#### ν from the Thermal Eigenvalue

In `d = 4 − ε`, Euclidean, with `r = m²/μ²` and `u = λμ^{−ε}`, the one-loop flow of Chapter 6 is

    μ dr/dμ = (−2 + u/16π²) r,    μ du/dμ = −εu + 3u²/(16π²).

`−εu` is the engineering dimension `[u] = 4 − d` of Example 7.12, and `3u²/16π²` the one-loop β function of [§5.4.1](05-phi4-renormalization.md#541-the-β-function-from-the-bare-coupling). Their balance is the **Wilson–Fisher fixed point**

    (r*, u*) = (0, 16π²ε/3),

perturbative because `ε` is small. `r ∝ t` is the temperature, so `r* = 0` is the critical point. The stability matrix there is diagonal,

    M = diag(−2 + u*/16π², −ε + 6u*/16π²) = diag(−(2 − ε/3), +ε).

Flowing to the infrared lowers `μ`, so an eigenvalue `−y` is relevant with RG eigenvalue `y`: `r` is relevant with `y_t = 2 − ε/3`, and `u` irrelevant. As in [§7.3.3](07-critical-phenomena.md#733-fixed-points-and-universality), `ν = 1/y_t`:

    ν = 1/(2 − ε/3) = ½ + ε/12 + O(ε²).

The mass anomalous dimension `γ_m = u/16π²` makes the mass term less relevant than its engineering dimension 2, so `ξ` diverges faster than in mean field.

**Example 7.24** (ν from the thermal eigenvalue). `rg_stability_matrix` differentiates `phi4_beta_epsilon` numerically at `phi4_wilson_fisher_point(ε)`:

```text
@@7.24@@
```

At `ε = 1`, `1/y_t = 0.6` and the truncated series 0.5833. Both are right to `O(ε)`, and neither knows the `O(ε²)` term, to which two-loop terms of `β_r` contribute. The numerical slope `dν/dε → 1/12` checks the first-order coefficient independently.

#### η from the Anomalous Dimension

At a fixed point, `β(u*) = 0`, the Callan–Symanzik equation of [§6.1.1](06-renormalization-group.md#611-the-scale-nobody-chose) for `n = 2` reads `μ ∂Γ⁽²⁾/∂μ = 2γ* Γ⁽²⁾`, with `γ* = γ_φ(u*)`. Dimensional analysis gives `Γ⁽²⁾ = p² F(p/μ)`, and with `x = p/μ`, `μ∂/∂μ = −x d/dx`:

    −x F'(x) = 2γ* F(x)   ⟹   Γ⁽²⁾ ∝ p^{2−2γ*},   G(p) ∝ p^{−2+2γ*},

whose Fourier transform is `r^{−(d−2+2γ*)}`. So `η = 2γ_φ(u*)`. In `φ⁴` the one-loop self-energy is a momentum-independent tadpole, so `γ_φ` starts at two loops, `λ²/(12(16π²)²)` (`phi4_anomalous_dimension`). At `u*` it is `ε²/108`, and

    η = ε²/54,

small near four dimensions because it starts at second order.

**Example 7.25** (η from the two-loop anomalous dimension):

```text
@@7.25@@
```

At `ε = 1`, `γ_φ(u*) = 1/108` and `η = 1/54 = 0.018519`.

#### O(N) Exponents and Two Exact Checks

For `N` components with `(λ/4!)(φ·φ)²`, the β function becomes `(N + 8)λ²/(3·16π²)` (`phi4_beta_one_loop` with `n_components`), so `u* = 3·16π²ε/(N + 8)`, and `γ_m = (N + 2)u/(3·16π²)` gives `y_t = 2 − (N + 2)ε/(N + 8)`. To two loops (Wilson and Fisher 1972; Wilson and Kogut 1974),

    ν = ½ + (N+2)ε/(4(N+8)) + (N+2)(N²+23N+60)ε²/(8(N+8)³),
    η = (N+2)ε²/(2(N+8)²),

which for `N = 1` is `ν = ½ + ε/12 + 7ε²/162`. The module's `epsilon_expansion_exponents(eps, n_components, order)` returns `(ν, η)`. Two limits test it. As `N → ∞` the model becomes the exactly solvable spherical model, `ν = 1/(d − 2) = 1/(2 − ε) = ½ + ε/4 + ε²/8 + …` and `η = 0`; the coefficients do tend to `¼` and `⅛`. At `N = −2`, formally, every correction carries the factor `N + 2`, and to all orders the model has Gaussian exponents.

**Example 7.26** (O(N) exponents and two exact checks):

```text
@@7.26@@
```

The `N = −2` row is Gaussian and the large-`N` row reproduces `1/(2 − ε)`, whose truncation at `ε²` gives 0.875 against the exact 1 at `ε = 1`: truncating at `ε = 1` is not innocent. `ν` grows with `N`: more components, more soft directions, stronger fluctuations.

#### Exercises

**Exercise 7.26.** Derive `ν = ½ + ε/12 + O(ε²)` from `y_t = 2 − u*/16π²`, and explain why `1/y_t = 0.6` at `ε = 1` is no better than 0.5833.

<details><summary>Answer</summary>

`ν = 1/(2 − ε/3) = ½(1 − ε/6)⁻¹ = ½ + ε/12 + ε²/72 + …`. The `ε²/72` is incomplete: two-loop terms in `β_r` and the shift of `u*` contribute at the same order, and the full coefficient is `7/162`, three times larger.

</details>

**Exercise 7.27.** For `N → ∞` at `d = 3`, compare the `O(ε²)` series with the exact `ν = 1`. What does it suggest about the series at `ε = 1`?

<details><summary>Answer</summary>

`½ + ¼ + ⅛ = 0.875`, 12.5% low, with each later term half the previous. Here the series converges (radius `ε = 2`), but slowly at `ε = 1`; for finite `N` it is only asymptotic (next section), and adding terms cannot make the truncation error small.

</details>

**Exercise 7.28.** From hyperscaling, Fisher and Rushbrooke, show that to first order `α = (4 − N)ε/(2(N + 8))` and `β = ½ − 3ε/(2(N + 8))`.

<details><summary>Answer</summary>

`α = 2 − (4 − ε)(½ + (N+2)ε/(4(N+8))) = ε/2 − (N+2)ε/(N+8) = (4 − N)ε/(2(N+8))`. With `η = O(ε²)`, `γ = 2ν = 1 + (N+2)ε/(2(N+8))`, so `α + γ − 1 = 3ε/(N+8)` and `β = (2 − α − γ)/2 = ½ − 3ε/(2(N+8))`. For `N > 4`, `α < 0`. The program checks both for `N = 1, 2, 3`.

</details>

### 7.4.2 Universality Classes and the Limits of the Expansion

The exponents depend on `d`, `N` and the symmetry, and on nothing else that is short-ranged. We compare with three dimensions and ask how far the expansion can be trusted.

#### ε = 1 Against Three Dimensions

**Example 7.27** (ε = 1 against the three-dimensional Ising model). Against Pelissetto and Vicari (2002):

```text
@@7.27@@
```

At first order `ν` is 7% low; the `ε²` term brings it within 0.6% of 0.630. `η` is half its true value. For an expansion in a parameter equal to 1 this is remarkable.

Every system in three dimensions whose order parameter is one real number with an up–down symmetry and short-range forces flows to this `N = 1` fixed point: uniaxial magnets, the liquid–gas critical point (order parameter: density difference), binary alloys and liquid mixtures. They are different metals boiling alike. `N = 2` is the XY class, planar magnets and the superfluid transition of helium-4, whose order parameter is a complex wavefunction; isotropic magnets are `N = 3`; and polymers in a good solvent are `N = 0`, since de Gennes showed that self-avoiding walks are the `N → 0` limit of the `O(N)` model. Long-range forces, which change the propagator, change the class.

#### All Six Exponents

**Example 7.28** (all six exponents at first order in ε). The relations of [§7.1.2](07-critical-phenomena.md#712-critical-exponents-and-scaling-relations) give, for `N = 1`, `α = ε/6`, `β = ½ − ε/6`, `γ = 1 + ε/6`, `δ = 3 + ε`; the program checks the coefficients by applying the relations to `ν(ε)` at small `ε`:

```text
@@7.28@@
```

Every exponent moves from mean field in the right direction by roughly the right amount; `β = 1/3` is within 2% of 0.3265, while `α` and `δ` need higher orders.

#### An Asymptotic Series

For finite `N` the `ε`-expansion does not converge. Perturbative coefficients grow factorially, as for the zero-dimensional `φ⁴` integral of [§3.4.2](03-generating-functional.md#342-the-series-is-asymptotic), whose series has zero radius of convergence because at negative coupling the integral does not exist. An asymptotic series has an optimal truncation, and different truncations of it give different, equally justified numbers.

**Example 7.29** (two truncations of one series). With `ν = ½(1 + aε + bε²)`, `a = 1/6`, `b = 7/81`, expanding the inverse gives `1/ν = 2(1 − aε + (a² − b)ε²) = 2 − ε/3 − 19ε²/162`, equivalent to `O(ε²)`:

```text
@@7.29@@
```

The spread, 0.019, is three times the error of the `ν` series itself. Here the two bracket the truth, with no guarantee. Quantitative values need resummation (Borel transforms with conformal mapping, using the known large-order growth) or other methods: Monte Carlo with finite-size scaling, high-temperature series, and the conformal bootstrap, which constrains the operator dimensions of the fixed point as a conformal field theory and gives `ν = 0.62997` (Kos, Poland, Simmons-Duffin and Vichi).

#### Stability Above and Below Four Dimensions

The ε-expansion also gives the RG half of [§7.2.3](07-critical-phenomena.md#723-where-mean-field-fails): the `u` eigenvalue is `−ε` at the Gaussian point and `+ε` at Wilson–Fisher.

**Example 7.30** (stability of the Gaussian and Wilson–Fisher points). Relevant directions at `ε = 1` (`d = 3`) and `ε = −1` (`d = 5`):

```text
@@7.30@@
```

Below four dimensions the Gaussian point has two relevant directions, so it needs two parameters tuned; the Wilson–Fisher point has one, the temperature, and is reached by every model with `u > 0` once `T = T_c`. Above four the roles swap: Wilson–Fisher moves to `u* < 0`, where the potential is unbounded below, and the Gaussian point has one relevant direction, so mean field is exact. At `ε = 0` the points merge and `u` is marginal, the origin of the logarithms in four dimensions and of the triviality of `φ⁴₄` ([§6.2.3](06-renormalization-group.md#623-where-one-loop-fails)). Two fixed points passing through each other and exchanging stability is a transcritical bifurcation, like the fixed points 0 and `1 − 1/r` of the logistic map at `r = 1`.

#### Exercises

**Exercise 7.29.** Evaluate the `O(ε²)` exponents for `N = 2` (XY, superfluid helium) at `ε = 1`. The three-dimensional values are `ν ≈ 0.672` and `η ≈ 0.038`.

<details><summary>Answer</summary>

`ν = ½ + 1/10 + 11/200 = 0.6550` and `η = 4/200 = 0.0200`. `ν` is 2.5% low and `η` about half the truth, the pattern of `N = 1`.

</details>

**Exercise 7.30.** For `N = 0` (self-avoiding walks) evaluate `ν` at `ε = 1`, and compare with Flory's `3/(d + 2) = 3/5` and the Monte Carlo 0.5876.

<details><summary>Answer</summary>

`ν = ½ + 1/16 + 15/512 = 0.5918`, 0.7% high; Flory's 0.6 is 2% high. A polymer of `n` monomers has radius `∝ n^{0.588}`, between a random walk (`n^{1/2}`) and a rod (`n`).

</details>

**Exercise 7.31.** Compare `ν` for `N = 3` at `O(ε²)` with the Heisenberg value 0.711. Why does the truncation get worse as `N` grows, even though `N → ∞` is solvable?

<details><summary>Answer</summary>

`ν = 0.6784`, 4.6% low. The true `ν` moves toward 1 as `N` grows, while the `O(ε²)` truncation cannot exceed 0.875, so its error grows with the distance of `ν` from ½. A `1/N` expansion about the spherical model is the complementary tool.

</details>

## Further reading

- K. G. Wilson and M. E. Fisher, *Critical exponents in 3.99 dimensions*, Physical Review Letters, 1972.
- K. G. Wilson and J. Kogut, *The renormalization group and the ε expansion*, Physics Reports, 1974.
- L. P. Kadanoff, *Notes on Migdal's recursion formulas*, Annals of Physics, 1976.
- H. J. Maris and L. P. Kadanoff, *Teaching the renormalization group*, American Journal of Physics, 1978.
- A. Pelissetto and E. Vicari, *Critical phenomena and renormalization-group theory*, Physics Reports, 2002.
- J. Cardy, *Scaling and Renormalization in Statistical Physics*, Cambridge University Press, 1996.
- M. Kardar, *Statistical Physics of Fields*, Cambridge University Press, 2007.
- N. Goldenfeld, *Lectures on Phase Transitions and the Renormalization Group*, Addison-Wesley, 1992.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
