
## 7.2 Mean-Field Theory and Its Failure

Mean-field theory replaces the fluctuating neighbours of a spin by their average. It predicts a transition with the right qualitative features, and below four dimensions its exponents are wrong. Seeing exactly why is the first step toward the renormalization group.

### 7.2.1 The Curie–Weiss Equation

We derive the self-consistency equation for `m` and read off `β`, `γ` and `δ`.

#### The Self-Consistent Field

Write each spin as its average plus a fluctuation, `sᵢ = m + δsᵢ`. Then

    sᵢsⱼ = m² + m(δsᵢ + δsⱼ) + δsᵢδsⱼ = −m² + m(sᵢ + sⱼ) + δsᵢδsⱼ.

**Mean-field theory** drops `δsᵢδsⱼ`, the product of two fluctuations. Summing over the `Nz/2` bonds,

    H_MF = NzJm²/2 − (zJm + h) Σᵢ sᵢ.

The spins are now independent, each in an effective field `zJm + h`, the external field plus the average pull of its neighbours. A single spin in that field has `⟨s⟩ = tanh((zJm + h)/T)`, and consistency demands that this be the `m` we assumed:

    m = tanh((zJm + h)/T).

This **Curie–Weiss equation** is a fixed-point condition, like a crowd in which each person does what they believe the average person does. At `h = 0` the curve `tanh(zJm/T)` has slope `zJ/T` at the origin and bends below its tangent. For `zJ/T < 1` it meets the line `y = m` only at 0; for `zJ/T > 1` it starts above the line and must cross it again at `±m₀`. The transition is at `T_c^MF = zJ`, 4 on the square lattice. The module's `curie_weiss_magnetization` finds the root by

```python
f = lambda m: m - np.tanh((z * J * m + h) / tt)
if h == 0.0 and tt >= z * J:
    return 0.0
lo = 1e-300 if h == 0.0 else -1.0
return optimize.brentq(f, lo, 1.0, xtol=1e-15, rtol=2e-15, maxiter=500)
```

The lower bracket `1e-300` excludes the root `m = 0`, which below `T_c` is a maximum of the free energy ([§7.2.2](07-critical-phenomena.md#722-landau-theory-and-the-gaussian-fixed-point)).

**Example 7.6** (solving the Curie–Weiss equation). Independently, iterate `m → tanh(4m/T)` from `m = 1`; below `T_c` its slope at the nonzero root is less than 1, so it converges there:

```text
@@7.6@@
```

The methods agree to ten digits. Order appears sharply at `T = 4`: 0.025% below it, `m` is already 0.027.

#### The Order Parameter and β = ½

Near `T_c`, expand `tanh x = x − x³/3`. With `x = T_c m/T` at `h = 0`,

    m = (T_c/T) m − (T_c/T)³ m³/3   ⟹   m² = 3 (T_c − T) T²/T_c³ ≈ 3(−t),

so **β = ½**. The square root is generic for a free energy analytic in `m`: a quadratic term changing sign, balanced by a positive quartic one, puts the minimum at `m² ∝ −t`.

**Example 7.7** (the mean-field exponent β):

```text
@@7.7@@
```

The fit gives 0.49999 and the amplitude is 1 to five digits. Ten per cent below `T_c` the leading form is off by 4%, the mean-field version of the corrections to scaling of Example 7.3.

#### Response: γ = 1 and δ = 3

Above `T_c`, linearizing gives `m = (zJm + h)/T`, so `χ = 1/(T − T_c)`: the **Curie–Weiss law**, `γ = 1`. Below `T_c`, differentiating the full equation in `h` gives

    χ = (1 − m²)/(T − zJ(1 − m²)) ≈ 1/(2(T_c − T)),

using `m² ≈ 3(−t)`. The exponent is the same on both sides, and the **amplitude ratio** `χ₊/χ₋` at equal `|t|` is 2: in the ordered phase the field must fight the stiffness of existing order.

**Example 7.8** (the mean-field susceptibility on both sides of `T_c`). The program applies `h = 10⁻⁹`:

```text
@@7.8@@
```

`χ|T − T_c|` tends to 1 above and ½ below, the fitted `γ` is 1, and `χ(4.1) = 10 = 1/(T − zJ)`. The small discrepancy at `T = 3.999` is the nonlinear response to the finite field, which grows as `χ` diverges.

At `T = T_c`, `m = tanh(m + h/T_c)`. With `x = m + h/T_c`, `m = x − x³/3`, so `h/T_c = x³/3 ≈ m³/3` and

    m = (3h/T_c)^{1/3},     δ = 3.

**Example 7.9** (the critical isotherm). The module returns the root with the sign of `h`:

```text
@@7.9@@
```

The slope is `1/δ = 1/3`, and the amplitude agrees up to `O(h^{2/3})` corrections. Widom's relation holds: `γ = β(δ − 1) = ½ × 2 = 1`.

#### Exercises

**Exercise 7.7.** Derive `χ₊/χ₋ = 2` from the expansion `m = (T_c/T)(m + h/T_c) − (T_c/T)³(m + h/T_c)³/3`.

<details><summary>Answer</summary>

Differentiate at `h = 0` to leading order: `χ = (T_c/T)(χ + 1/T_c) − (T_c/T)³m²(χ + 1/T_c)`. Above `T_c`, `m = 0`: `χ(1 − T_c/T) = 1/T`, so `χ₊ = 1/(T − T_c)`. Below, `m² ≈ 3(−t)` and `T_c/T ≈ 1 − t`: `χ(t − 3t) ≈ 1/T_c`, so `χ₋ = 1/(2(T_c − T))`.

</details>

**Exercise 7.8.** Show that `m = tanh(zJm/T)` has no nonzero root for `T ≥ zJ`, and that `dm/dT` is infinite as `T → T_c⁻`.

<details><summary>Answer</summary>

For `m > 0`, `tanh y < y`, so `tanh(zJm/T) < zJm/T ≤ m` when `T ≥ zJ`. Below `T_c`, `m ∝ (T_c − T)^{1/2}`, whose derivative diverges at `T_c`: `m` leaves zero vertically, as any `β < 1` requires.

</details>

**Exercise 7.9.** Compare mean field and Yang on the square lattice at `T = 2`, and at 1% below each theory's own `T_c`. What does the second comparison show?

<details><summary>Answer</summary>

At `T = 2`: 0.9575 against 0.9113, close because both are near saturation. At `0.99 T_c`: mean field `m(3.96) = 0.1725 ≈ √0.03`, Yang `M(0.99 × 2.2692) = 0.6859`. The exponent decides the shape near `T_c`: `0.01^{1/8} = 0.56` is not small, `0.01^{1/2} = 0.1` is.

</details>

### 7.2.2 Landau Theory and the Gaussian Fixed Point

The Curie–Weiss solution minimizes a free energy. Expanded in `m` it is Landau's theory, and with gradients it is the classical action of Euclidean `φ⁴` theory.

#### The Landau Free Energy

`H_MF` factorizes, `Z_MF = e^{−NzJm²/(2T)} [2 cosh((zJm + h)/T)]^N`, so the free energy per spin at trial magnetization `m` is

    f(m) = zJm²/2 − T ln[2 cosh((zJm + h)/T)],

and `∂f/∂m = 0` is the Curie–Weiss equation. (By the Bogoliubov inequality `f(m)` bounds the true free energy from above, so minimizing it is variational.) With `ln cosh y = y²/2 − y⁴/12 + y⁶/45 − …`, at `h = 0`,

    f(m) = −T ln 2 + a m² + b m⁴ + O(m⁶),    a = (zJ/2)(1 − zJ/T),    b = (zJ)⁴/(12T³).

`a` changes sign at `T_c`; `b` stays positive. The landscape deforms from a bowl into a double well with minima at `m² = −a/(2b)`, the potential with the spontaneously broken `φ → −φ` of the quantum field theory book, §12.1.1. Landau's insight was that this form does not depend on Ising details: for any system with an up–down symmetry whose free energy is *analytic* in `m` and `T`, it must begin `a(T)m² + bm⁴ − hm` with `a ∝ t`. All the mean-field exponents follow: `β = ½` from the minimum, `γ = 1` from `χ⁻¹ = 2a`, `δ = 3` from `h = 4bm³` at `a = 0`, and `α = 0` with a jump (Exercise 7.12). That is a universality, but the wrong one: fluctuations make the true free energy non-analytic at `T_c`.

**Example 7.10** (Landau coefficients of the mean-field free energy). At `T = 3.8` the program minimizes `f(m)` and checks that `f(m) − f(0) − am² − bm⁴` is the next term, `−T(zm/T)⁶/45`:

```text
@@7.10@@
```

The minimizer is the Curie–Weiss root, and the remainder over `m⁶` approaches −0.11488. The quartic minimum, 0.3679, is 3% below the true 0.3795 because `−t = 0.05` is not yet small.

#### Ornstein–Zernike Correlations

To describe correlations, let the order parameter vary and pay for gradients. The **Landau–Ginzburg** free energy

    F[φ] = ∫ dᵈx [ ½(∂φ)² + ½ r φ² + (u/4!) φ⁴ − hφ ],    r ∝ t,

is the Euclidean `φ⁴` action of [Chapter 2](02-euclidean-lattice.md), the continuum limit of the soft-spin action of [§7.1.1](07-critical-phenomena.md#711-the-ising-model-as-a-lattice-field-theory). Above `T_c`, Gaussian fluctuations about `φ = 0` have the free propagator

    G(k) = 1/(k² + ξ⁻²),    ξ⁻² = r ∝ t,

the **Ornstein–Zernike** form. In position space `G(r) = (2π)^{−d/2} (ξr)^{1−d/2} K_{d/2−1}(r/ξ)`, with `K_ν` a modified Bessel function; in three dimensions `G = e^{−r/ξ}/(4πr)`. So `ξ ∝ t^{−1/2}`, **ν = ½**, and at `r = 0` the Coulomb law `G ∝ r^{−(d−2)}` gives **η = 0**. Below `T_c` the curvature at the minimum `φ₀² = −6r/u` is `r + uφ₀²/2 = −2r`, so `ξ` is shorter by `√2` at equal `|t|`.

**Example 7.11** (Ornstein–Zernike decay of the 3D lattice propagator). The module's `lattice_propagator_fourier` evaluates `G(x) = V⁻¹ Σ_p e^{ip·x}/(m² + Σ_μ 4 sin²(p_μ/2))` by FFT; the program looks along an axis of a `128³` lattice with `m = 0.2`:

```text
@@7.11@@
```

The prefactor `4πr G e^{m̂r}` tends to 1 and the decay rate to `m̂ = 2 arcsinh(m/2)`, so `G → e^{−r/ξ}/(4πr)` with `ξ = 1/m̂ = 5.008`. The decay rate is the lattice mass of [§2.3.3](02-euclidean-lattice.md#233-where-it-fails-the-lattice-mass-is-not-the-bare-mass), not the bare `m`.

#### Mean Field as the Gaussian Fixed Point

In field-theory language mean field is the **saddle point** of the path integral, the tree level of the loop expansion of [§3.4.1](03-generating-functional.md#341-loops-count-powers-of-ħ), where `Γ[φ] = S[φ] + O(ħ)`. The Landau free energy is the classical potential and Ornstein–Zernike the tree propagator. Gaussian fluctuations change amplitudes, not exponents. The exponents are **engineering dimensions**: `[φ] = (d − 2)/2` and `[r] = 2`, so `ξ = r^{−1/2}` and `G ∝ r^{−(d−2)}`. In the language of [§6.4.1](06-renormalization-group.md#641-fixed-points-and-their-linearization) these are the scaling dimensions at the **Gaussian fixed point** `r = u = 0`: `y_t = [r] = 2` gives `ν = 1/y_t = ½`, and `η = 0`. Mean field is right exactly when that fixed point controls the critical behaviour, which the dimension of `u` decides.

**Example 7.12** (scaling dimensions at the Gaussian fixed point). `operator_coupling_dimension(n, k, d)` returns `d − n(d − 2)/2 − k` for the coupling of `∂ᵏφⁿ`:

```text
@@7.12@@
```

`[r] = 2` in every `d`, so mean field gives `ν = ½` everywhere. `[u] = 4 − d`: below four dimensions an infinitesimal `u` grows toward long distances, the Gaussian point is unstable, and another fixed point sets the exponents. Above four, `u` dies away and the Gaussian exponents are exact.

#### Exercises

**Exercise 7.10.** Derive `a` and `b`, and show that `m² = −a/(2b)` equals `3(T_c − T)T²/T_c³`.

<details><summary>Answer</summary>

With `y = zJm/T`, `−T ln 2cosh y = −T ln 2 − (zJ)²m²/(2T) + (zJ)⁴m⁴/(12T³) + …`; adding `zJm²/2` gives `a`. Then `−a/(2b) = (zJ/2)(zJ/T − 1) · 6T³/(zJ)⁴ = 3T²(zJ − T)/(zJ)³`.

</details>

**Exercise 7.11.** Show that the three-dimensional Fourier transform of `1/(k² + m²)` is `e^{−mr}/(4πr)`.

<details><summary>Answer</summary>

The angular integral gives `(1/(2π²r)) ∫₀^∞ k sin(kr)/(k² + m²) dk`. Write it as `(1/(4π²r)) Im ∫_{−∞}^{∞} k e^{ikr}/(k² + m²) dk` and close in the upper half plane around `k = im`: the integral is `iπe^{−mr}`, giving `e^{−mr}/(4πr)`. The program checks the Bessel form against it at `d = 3`.

</details>

**Exercise 7.12.** With `u = −(zJ/2)m²` per spin at `h = 0`, show that the mean-field specific heat jumps from 0 above `T_c` to `3/2` below it.

<details><summary>Answer</summary>

Above, `m = 0` and `C = 0`. Below, `m² ≈ 3(T_c − T)/T_c` and `zJ = T_c`, so `u ≈ −(3/2)(T_c − T)` and `C = du/dT = 3/2`. The program finds 1.4999 by differencing the module's root. The Landau minimum `−a²/(4b)` with `a ≈ (T − T_c)/2`, `b ≈ T_c/12` gives the same.

</details>

### 7.2.3 Where Mean Field Fails

Mean field drops `δsᵢδsⱼ`. We now estimate when that matters, and find that below four dimensions it always does, close enough to `T_c`.

#### The Ginzburg Criterion

Mean field is consistent if the fluctuation of the order parameter is small compared with the order parameter, both taken over a correlation volume `V = ξᵈ`, the size of the regions that move together:

    ⟨(δm̄)²⟩ = V⁻² ∫_V ∫_V dᵈx dᵈy G(x − y) ≈ V⁻¹ ∫_{|r|<ξ} dᵈr G(r).

With `G(r) = ξ^{2−d} g(r/ξ)` and `r = ξx`, the integral is `ξ²` times a number, so `⟨(δm̄)²⟩ ∝ ξ^{2−d}`, while `m² ∝ |t| ∝ ξ⁻²`. The **Ginzburg ratio**

    R = ⟨(δm̄)²⟩/m² ∝ ξ^{4−d} ∝ |t|^{(d−4)/2}

vanishes as `t → 0` for `d > 4` and diverges for `d < 4`: however good mean field is far from `T_c`, inside a **Ginzburg temperature** `t_G` fluctuations dominate. The exponent is universal; `t_G` is not. In a conventional superconductor, rigid over hundreds of nanometres, `t_G` is unmeasurably small and Ginzburg–Landau mean field works; in a magnet or fluid it is of order 1.

**Example 7.13** (the Ginzburg criterion: fluctuations against order). With unit gradient coefficient, `ξ = (−t)^{−1/2}` and `m² = 3(−t)`, the program averages the `d`-dimensional Ornstein–Zernike propagator over a ball of radius `ξ`:

```text
@@7.13@@
```

The slopes are `(d − 4)/2`, and the last column checks `∫dᵈr G = ξ² = χ`. In three dimensions `R` passes 1 at `−t_G = 4.4 × 10⁻⁴`; in two it is already 4 at `−t = 0.01`; in four it never changes.

#### Wrong Temperatures and Wrong Exponents

Mean field always puts `T_c` too high. A spin's neighbours are correlated with it, so the field it sees is partly an echo of its own value; treating that echo as external overcounts the tendency to order. In one dimension the failure is total. A domain wall costs `2J` and can sit at any of `N` places, so its free energy `2J − T ln N` is negative at any `T > 0`: walls proliferate and the chain never orders, with finite `ξ = −1/ln tanh K` ([§2.4.2](02-euclidean-lattice.md#242-partition-functions-and-the-ising-chain)).

**Example 7.14** (mean field in one and two dimensions):

```text
@@7.14@@
```

Mean field claims 78% magnetization at `T = 1.5` on a chain whose correlations die within two spacings. On the square lattice `T_c` is 76% high and `β` four times too large. At `T = 2`, deep in the ordered phase, the two agree to about 5%, because fluctuations are rare there.

#### The Upper Critical Dimension

Mean-field exponents do not depend on `d`, so hyperscaling `2 − α = dν` can hold in only one dimension: `2 = d/2`, `d = 4`. This **upper critical dimension** `d_c = 4` is also where `u` is marginal (Example 7.12) and the Ginzburg ratio is constant (Example 7.13): three arguments, one number.

**Example 7.15** (hyperscaling with mean-field exponents):

```text
@@7.15@@
```

Below four dimensions the mean-field `ν` is too small (the truth is 1 in two dimensions and 0.630 in three). Above four the mean-field exponents are right, a statement Aizenman (1981) began to prove rigorously for the Ising model, and hyperscaling fails. The blob argument of [§7.1.2](07-critical-phenomena.md#712-critical-exponents-and-scaling-relations) assumed `ξ` is the only length, but the ordered free energy `−a²/(4b)` depends on `u ∝ b`, which flows to zero: a *dangerously irrelevant* variable that sets a second scale. At `d = 4` mean field holds with logarithmic corrections, and Aizenman and Duminil-Copin (2021) proved the scaling limit Gaussian.

#### Exercises

**Exercise 7.13.** Why can a one-dimensional chain with short-range couplings not order at `T > 0`, and why does the argument fail in two dimensions?

<details><summary>Answer</summary>

In 1D a wall is one broken bond, energy `2J`, at any of `N` places: `ΔF = 2J − T ln N < 0` for large `N`. In 2D a wall around a domain of size `L` costs about `2JL`, and the number of such contours grows like `μ^L`, so `ΔF ≈ L(2J − T ln μ) > 0` at low `T`: large domains are suppressed and order survives (Peierls' argument).

</details>

**Exercise 7.14.** Mean field on the simple cubic lattice gives `T_c = 6J`. Compare with the Monte Carlo value `4.5115 J/k_B` (Pelissetto and Vicari 2002). Why is mean field better in 3D than in 2D?

<details><summary>Answer</summary>

The ratio is `6/4.5115 = 1.330`, against 1.763 in 2D. More neighbours average out the field each spin sees, and the Ginzburg ratio `∝ |t|^{(d−4)/2}` diverges more slowly at `d = 3`: the fluctuation region shrinks as `d` grows. The program confirms that `curie_weiss_magnetization(T, z=6)` orders just below 6.

</details>

**Exercise 7.15.** In the units of Example 7.13, find the three-dimensional `t_G`, and explain why it depends on the units while the exponent does not.

<details><summary>Answer</summary>

`R = 0.2103 (−t/10⁻²)^{−1/2}`, so `R = 1` at `−t_G = 10⁻² × 0.2103² = 4.42 × 10⁻⁴`. The prefactor depends on the gradient coefficient and `u`, set here to convenient values; a larger bare correlation length `ξ₀` lowers `t_G` like `ξ₀^{−2d/(4−d)} = ξ₀^{−6}` in three dimensions. The exponent comes from dimensional analysis alone.

</details>
