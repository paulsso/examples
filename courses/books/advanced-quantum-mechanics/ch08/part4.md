
## 8.4 Stationary Phase and the Limits of the Path Integral

Two questions remain. How does classical mechanics come out of a sum over all paths, and with what corrections (Section 8.4.1)? And what, mathematically, is that sum, given that its paths are wild and its "measure" does not exist (Section 8.4.2)?

### 8.4.1 The Classical Limit

#### Stationary Phase

For large `λ`, in `I(λ) = ∫ g(x) e^{iλf(x)} dx` the contributions cancel wherever `f′ ≠ 0`. Near a point `x₀` with `f′(x₀) = 0`, expand `f ≈ f(x₀) + ½f″(x₀)(x − x₀)²` and use the Fresnel integral of Example 8.2:

    I(λ) ≈ Σ_{x₀} g(x₀) √(2π/(λ|f″(x₀)|)) e^{iλf(x₀) ± iπ/4},

with `+` where `f″ > 0` and `−` where `f″ < 0`. This is the **method of stationary phase**. Applied to the path integral with `λ = 1/ħ` and `f = S`, the stationary "points" are the paths with `δS = 0`, the classical ones.

**Example 8.20** (Stationary phase for a Bessel function). `J₀(λ) = (1/2π)∫₀^{2π} e^{iλ cos θ}dθ` has stationary points at `θ = 0` (a maximum of `cos θ`, phase `−π/4`) and `θ = π` (a minimum, phase `+π/4`), each with `|f″| = 1`. Their sum is `√(2/(πλ)) cos(λ − π/4)`. The last column is the next term of the asymptotic series, `√(2/(πλ)) sin(λ − π/4)/(8λ)`:

```text
--- Example 8.20: Stationary phase for a Bessel function
J_0(lam) = (1/2 pi) integral of exp(i lam cos theta) over theta
    lam      J_0 (scipy)      stationary phase   difference    next term
      10   -0.24593576     -0.24676089        +8.25e-04     +6.58e-04
     100   +0.01998585     +0.02008251        -9.67e-05     -9.65e-05
    1000   +0.02478669     +0.02478610        +5.88e-07     +5.90e-07
```

Two stationary points give `J₀` to `10⁻³` at `λ = 10` and to `6 × 10⁻⁷` at `λ = 1000`; the difference is the next term of the series, of relative order `1/λ`. In the path integral `1/λ` is `ħ/S`: the semiclassical approximation is good when actions are large compared with `ħ`.

#### The Van Vleck Determinant

Apply stationary phase to the path integral. The classical paths from `x_a` to `x_b` are the stationary points, and the Gaussian integral over fluctuations around each gives a prefactor. The result is the **semiclassical** or Van Vleck propagator,

    K(x_b, t; x_a, 0) ≈ Σ_cl √(|∂²S_cl/∂x_a∂x_b|/(2πħ)) e^{iS_cl/ħ − iπ/4 − iπν/2}.

Since `−∂S_cl/∂x_a = p_a`, the prefactor is `|∂p_a/∂x_b|`: a large value means that a wide fan of initial momenta lands in a small interval of `x_b`, and the amplitude there is large. At a focal point the whole fan lands at one `x_b`, `∂x_b/∂p_a = 0`, and the prefactor diverges: the caustic. WKB is the same approximation at fixed energy instead of fixed time. For quadratic Lagrangians the expansion of `S` stops at second order (Exercise 8.12), so the Van Vleck propagator is exact.

**Example 8.21** (The Van Vleck determinant rebuilds the kernel). The program differentiates `oscillator_classical_action` numerically, builds the Van Vleck propagator from `S_cl` alone, and compares it with `mehler_kernel` before and after the first focal point:

```text
--- Example 8.21: The Van Vleck determinant rebuilds the kernel
   t    d2S/dx_a dx_b     -1/sin t       |K_vV - K_Mehler|
  1.0   -1.188395        -1.188395       2.8e-11
  4.0   +1.321349        +1.321349       1.3e-10
t = 1: |S_ab|/(2 pi) = 0.18914 = |K|^2 = 0.18914
```

`∂²S_cl/∂x_a∂x_b = −1/sin 1 = −1.18840`, and `|S_ab|/(2π) = 0.18914 = |K|²`. The kernel rebuilt from the classical action agrees with Mehler's, at `t = 4` too, where `ν = 1`.

#### Exercises

**Exercise 8.23.** Derive the `±π/4` rule of stationary phase from the Fresnel integral of Example 8.2.

<details><summary>Answer</summary>

Near `x₀`, `I ≈ g(x₀)e^{iλf(x₀)}∫e^{iay²}dy` with `a = λf″(x₀)/2`. The Fresnel integral is `√(iπ/a)`, which is `√(2π/(λ|f″|))e^{+iπ/4}` for `f″ > 0` and `√(2π/(λ|f″|))e^{−iπ/4}` for `f″ < 0`. For `J₀`, `θ = 0` is a maximum of `cos θ` and `θ = π` a minimum, giving `e^{iλ − iπ/4} + e^{−iλ + iπ/4} = 2 cos(λ − π/4)`.

</details>

**Exercise 8.24.** Show that the Van Vleck formula is exact for the free particle.

<details><summary>Answer</summary>

`S_cl = m(x_b − x_a)²/(2t)`, so `∂²S_cl/∂x_a∂x_b = −m/t`, and the formula gives `√(m/(2πħt)) e^{iS_cl/ħ − iπ/4} = √(m/(2πiħt)) e^{im(x_b − x_a)²/(2ħt)} = K₀`. There is one classical path and no focal point (`ν = 0`), and the fluctuation integral is Gaussian, so nothing is neglected.

</details>

### 8.4.2 Where the Path Integral Fails

#### Typical Paths Are Rough

For the Euclidean path integral there is a measure on the space of paths: the free part of `e^{−S_E}` is the Wiener measure of Brownian motion, and the Feynman–Kac formula is a theorem. For the real-time path integral there is none. Cameron (1960) proved that no countably additive measure realizes the oscillating "Feynman measure". The real-time `∫Dx` is defined only as the limit of its finite-dimensional time slices, which is how this chapter has used it throughout.

The paths that matter are also not the smooth curves one draws. In a slice of length `ε`, the Gaussian `e^{−m(Δx)²/(2ħε)}` (or its oscillating cousin) sets the typical step to `Δx ~ √(ħε/m)`. The velocity `Δx/ε ~ √(ħ/(mε))` diverges as `ε → 0`: the paths are continuous but nowhere differentiable. The sum `Σ(Δx)²` stays finite, of order `ħt/m`, while the kinetic action `Σm(Δx)²/(2ε)` grows like `N`.

**Example 8.22** (Typical paths are rough). The program samples 4000 Euclidean free paths pinned at 0 at `τ = 0` and `τ = 1` (Brownian bridges, seed 2026) and measures the means of `Σ(Δx)²`, of the discrete kinetic action, and of the speed `|Δx|/ε`. For a bridge each step has variance `ε(1 − 1/N)`, so `⟨Σ(Δx)²⟩ = (N − 1)/N`:

```text
--- Example 8.22: Typical paths are rough
Brownian bridges from 0 to 0 in tau = 1, 4000 samples, seed 2026
     N    sum (dx)^2          (N-1)/N   sum (dx)^2/(2 eps)   (N-1)/2   |dx|/eps
     10    0.8982 +- 0.0066   0.9000         4.49              4.5      2.4
    100    0.9914 +- 0.0022   0.9900        49.57             49.5      7.9
   1000    0.9989 +- 0.0007   0.9990       499.43            499.5     25.2
```

`Σ(Δx)²` tends to `ħt/m = 1`, the kinetic action grows as `(N − 1)/2`, and the mean speed as `√N`. A smooth path has `Σ(Δx)² → 0` and a finite action; the paths that carry the weight have infinite action, like a coastline that grows longer the finer the ruler.

#### Midpoint Against Prepoint

Because `(Δx)²` is of order `ε`, not `ε²`, terms quadratic in `Δx` survive the limit, and the point inside a slice at which a function is evaluated matters. For the scalar potential it does not: `V(x_k)` and `V(x_{k+1})` differ by `O(Δx)`, multiplied by `ε`, which gives `O(ε^{3/2})` per slice and vanishes in total (Exercise 8.25). For a vector potential the coupling is `qA(x)ẋ`, which becomes `qA(x̄)Δx` in a slice, and here the choice of `x̄` matters. At the prepoint,

    λx Δx = λx̄ Δx − λ(Δx)²/2,

with `x̄` the midpoint. The extra `−λ(Δx)²/2` is `O(ε)` per slice, and summed over `N` slices it is `O(1)`. The correct rule is the midpoint, which follows from the Hermitian ordering of `(p − qA)²` (Schulman 1981). This is the same distinction as between the Itô and Stratonovich forms of stochastic calculus.

In one dimension `A = λx` is a pure gauge, `λxẋ = d(λx²/2)/dt`, so the exact kernel is the free one times the phase `e^{iλ(x_b² − x_a²)/2}`. The midpoint rule gives `λx̄(y − x) = λ(y² − x²)/2` exactly, a total difference whose phases telescope. The prepoint rule turns each slice into a free slice of mass `1 − λε` with the normalization of mass 1, and composing `N` slices multiplies the modulus by `(1 − λε)^{−(N−1)/2} → e^{λt/2}`.

**Example 8.23** (Midpoint against prepoint for A = lambda x). With `λ = t = 1` the program uses the `gauge_slope` and `rule` arguments of `time_sliced_kernel`:

```text
--- Example 8.23: Midpoint against prepoint for A = lambda x
lambda = 1, t = 1: exact kernel e^{i lambda (x_b^2 - x_a^2)/2} K0
      N    |K_mid/K - 1|    |K_pre/K|    (1 - lambda eps)^(-(N-1)/2)
     10    below 1e-10      1.60660      1.60660
    100    below 1e-10      1.64459      1.64459
   1000    below 1e-10      1.64831      1.64831
N -> infinity: e^(lambda t/2) = 1.64872
```

The midpoint rule is exact for every `N`. The prepoint rule is off by a factor that does not go away, `1.64831` at `N = 1000`, tending to `e^{1/2} = 1.64872`; it even breaks unitarity.

#### Exercises

**Exercise 8.25.** Show that evaluating the scalar potential at the prepoint, `εV(x_k)` instead of `ε(V(x_k) + V(x_{k+1}))/2`, changes nothing in the limit.

<details><summary>Answer</summary>

The difference per slice is `ε[V(x_{k+1}) − V(x_k)]/2 ≈ εV′(x_k)Δx/2`. With `Δx ~ √ε` this is `O(ε^{3/2})`, and its average is smaller still because `Δx` has random sign. Summed over `N = t/ε` slices the total is at most `O(ε^{1/2}) → 0`. The vector potential is different because its term is `qAΔx`, of order `√ε` per slice, so its correction `(Δx)² ~ ε` survives the sum.

</details>

**Exercise 8.26.** Evaluate the prepoint factor `(1 − λε)^{−(N−1)/2}` at `λ = t = 1` for `N = 10` and `100`, and show that it tends to `e^{λt/2}`.

<details><summary>Answer</summary>

`0.9^{−4.5} = 1.6066` and `0.99^{−49.5} = 1.6446`. In general `ln[(1 − λε)^{−(N−1)/2}] = −((N − 1)/2) ln(1 − λt/N) → λt/2`, so the factor tends to `e^{λt/2} = 1.64872`. These are the `N = 10` and `N = 100` rows of Example 8.23.

</details>

## Further reading

- R. P. Feynman, *Space-time approach to non-relativistic quantum mechanics*, Reviews of Modern Physics, 1948.
- R. P. Feynman and A. R. Hibbs, *Quantum Mechanics and Path Integrals*, McGraw-Hill, 1965.
- P. A. M. Dirac, *The Lagrangian in quantum mechanics*, Physikalische Zeitschrift der Sowjetunion, 1933.
- J. H. Van Vleck, *The correspondence principle in the statistical interpretation of quantum mechanics*, Proceedings of the National Academy of Sciences, 1928.
- M. Kac, *On distributions of certain Wiener functionals*, Transactions of the American Mathematical Society, 1949.
- R. H. Cameron, *A family of integrals serving to connect the Wiener and Feynman integrals*, Journal of Mathematics and Physics, 1960.
- M. Creutz and B. Freedman, *A statistical approach to quantum mechanics*, Annals of Physics, 1981.
- L. S. Schulman, *Techniques and Applications of Path Integration*, Wiley, 1981.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
