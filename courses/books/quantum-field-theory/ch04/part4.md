## 4.4 One Mode, Three Prescriptions, Numerically

The contour arguments of Sub chapter 4.3 take `ε → 0` at the end. This sub chapter keeps `ε` finite, where everything is exact, and then checks the contour results by the bluntest method available: integrating along the real `k₀` axis, where there is no contour at all and only the position of the `iε` in the integrand can make a difference.

### 4.4.1 Exact Results at Finite ε

At finite `ε` the poles are off the axis and the integrals are ordinary. Each prescription has a closed form, which `qft.mode_propagator(t, omega, eps, kind)` evaluates.

#### Where the Poles Sit

For Feynman's prescription the poles of `1/(k₀² − ω² + iε)` are at `k₀ = ±ω′` with `ω′² = ω² − iε`. Writing `ω′ = a − ib` and matching real and imaginary parts gives `a² − b² = ω²` and `2ab = ε`, so

    ω′ = √((|ω² − iε| + ω²)/2) − i √((|ω² − iε| − ω²)/2) ≈ ω − iε/(2ω) + ε²/(8ω³).

Note the units. In the Feynman prescription `ε` is added to `k₀² − ω²` and has units of frequency squared; the decay rate it produces is `ε/(2ω)`. In the retarded and advanced prescriptions it is added to `k₀` and has units of frequency; the decay rate is `ε` itself. Equal numbers for `ε` are therefore not equal amounts of friction.

**Example 4.26** (Where the Feynman poles sit). For `ω = 1` and `ε = 0.1`:

```text
--- Example 4.26: Where the Feynman poles sit
omega = 1, eps = 0.1: poles of 1/(k0^2 - omega^2 + i eps) at k0 = +-omega'
omega' = sqrt(omega^2 - i eps) = 1.0012461 -0.0499378i
-sqrt((|1 - 0.1i| - 1)/2) = -0.0499378
first order: omega - i eps/(2 omega) = 1 - 0.05i; second order: real part 1 + eps^2/(8 omega^3) = 1.0012500
```

The pole at `+ω′` sits just below the axis and the one at `−ω′` just above, by `0.0499`. The first-order shift is purely imaginary; the real part moves only at second order.

#### Residues and Decay Rates

At finite `ε` the residue calculation of [§4.3.2](#432-retarded-feynman-and-advanced) is exact:

    G_F(t) = e^{−iω′|t|}/(2ω′),     G_R(t) = −iθ(t) e^{−εt} sin(ωt)/ω,     G_A(t) = +iθ(−t) e^{εt} sin(ωt)/ω.

**Example 4.27** (Residues by a contour integral). As an independent check of the residues, the program computes each one by integrating numerically round a small circle about the pole, and assembles `G(2)`:

```text
--- Example 4.27: Residues by a contour integral
t = +2: close below (clockwise), G = -2 pi i x (sum of residues of e^{-ik0 t} G~(k0)/(2 pi));
each residue by a numerical integral round a circle of radius 0.02 about the pole
  feynman   t = +2: contour -0.1681953 -0.4188412i   closed form -0.1681953 -0.4188412i
  retarded  t = +2: contour +0.0000000 -0.7444698i   closed form +0.0000000 -0.7444698i
  retarded check: -i e^(-0.2) sin 2 = +0.0000000 -0.7444698i
  decay rates: |G_F| ~ e^(-0.0499|t|)   G_R envelope ~ e^(-0.1 t)
```

The circle integrals reproduce the closed forms: `G_F(±2) = −0.1681953 − 0.4188412i` and `G_R(2) = −0.7444698i`. With the same `ε = 0.1`, the Feynman function decays half as fast as the retarded one, as the units argument predicts.

#### Approaching ε → 0

As `ε → 0`, `G_F(t) → e^{−iω|t|}/(2ω)`, and the approach is linear in `ε` with a slope given by the chain rule: `dω′/dε = −i/(2ω′)` and `dG_F/dω′ = G_F(−i|t| − 1/ω′)`, so at `ε = 0`

    dG_F/dε = (e^{−iω|t|}/(2ω)) (−i|t| − 1/ω) (−i/(2ω)).

**Example 4.28** (Approaching ε → 0). At `t = 2`:

```text
--- Example 4.28: Approaching eps -> 0
G_F(2) - e^(-2i)/2 against eps dG/deps, dG/deps = (e^(-2i)/2)(-2i - 1)(-i/2) = +0.4353978 +0.3506120i
  eps = 0.1    G_F(2) = -0.1681953 -0.4188412i   (G_F - e^(-2i)/2)/eps = +0.39878 +0.35808i
  eps = 0.01   G_F(2) = -0.2037561 -0.4511329i   (G_F - e^(-2i)/2)/eps = +0.43173 +0.35158i
  eps = 0.001  G_F(2) = -0.2076384 -0.4542980i   (G_F - e^(-2i)/2)/eps = +0.43503 +0.35071i
  eps -> 0   G_F(2) = -0.2080734 -0.4546487i   e^(-2i)/2 = -0.2080734 -0.4546487i
```

The limit is `e^{−2i}/2`, with real part `cos(2)/2 = −0.2080734183`. The slope term grows with `|t|`: the `iε` damps long times most, so at fixed `ε` the Feynman function is accurate only for `|t| ≪ 2ω/ε`. That is the price of a regulator, and the reason `ε → 0` must be taken at the end of a calculation, not the beginning.

#### Exercises

**Exercise 4.28.** For `ω = 3` and `ε = 0.1`, compute `ω′` and compare its imaginary part with `ε/(2ω)`. Which mode is damped more by the same `ε`, `ω = 1` or `ω = 3`?

<details><summary>Answer</summary>

`ω′ = 3.0001389 − 0.0166659i`, against `ε/(2ω) = 0.0166667`. The higher mode is damped three times less. In the field, every momentum gets the same `ε`, so high-energy modes are damped least: the regulator does nothing to tame the ultraviolet, which is not its job.

</details>

**Exercise 4.29.** Show that `G_F = e^{−iω′|t|}/(2ω′)` satisfies `(d²/dt² + ω′²)G_F = −iδ(t)` exactly. What equation does it satisfy with `ω²` in place of `ω′²`?

<details><summary>Answer</summary>

Away from `t = 0`, `d²G_F/dt² = −ω′²G_F`. The slope jumps from `+iω′/(2ω′) = i/2` to `−i/2`, a jump of `−i`. So `(d²/dt² + ω² − iε)G_F = −iδ(t)`, or `(d²/dt² + ω²)G_F = −iδ(t) + iεG_F`: the `iε` acts as a weak absorptive term proportional to the propagator itself.

</details>

### 4.4.2 Integrating Along the Real Axis

The contour arguments are elegant but they hide what the numbers are. The bluntest test is to integrate `∫ dk₀/(2π) e^{−ik₀t} G̃(k₀)` along the real axis, at finite `ε`, with no contour deformation at all.

#### No Contour, Only an Integrand

On the real axis the three prescriptions differ only in where `iε` sits in the integrand, and the integrand has narrow peaks of width about `ε` near `k₀ = ±ω`. The tails decay only like `1/k₀²`, with an oscillating factor. `qft.mode_propagator_numeric` handles the two difficulties separately: QUADPACK's adaptive routine on a finite interval `[−K, K]`, with `K = 4ω + 10` and the near-poles flagged as break points, and the Fourier-weighted routine for the tails beyond `K`:

```python
mid, _ = integrate.quad(lambda k: g(k) * trig(k * t), -cut, cut, points=[-omega, omega],
                        limit=500, epsabs=1e-13, epsrel=1e-12)
right = integrate.quad(g, cut, np.inf, weight=w, wvar=abs(t))[0]
```

The integrand is split into its real and imaginary parts and its cosine and sine transforms, so that every call to QUADPACK sees a real function.

**Example 4.29** (No contour: integrating along the real k0 axis).

```text
--- Example 4.29: No contour: integrating along the real k0 axis
omega = 1, eps = 0.1: G(t) = int dk0/(2 pi) e^{-i k0 t} G~(k0) on the real k0 axis
  prescription     t     numeric                       closed form
  feynman      +2.0   -0.1681953 -0.4188412i   -0.1681953 -0.4188412i
  feynman      -2.0   -0.1681953 -0.4188412i   -0.1681953 -0.4188412i
  retarded     +2.0   +0.0000000 -0.7444698i   +0.0000000 -0.7444698i
  retarded     -2.0   +0.0000000 +0.0000000i   +0.0000000 +0.0000000i
  advanced     +2.0   +0.0000000 +0.0000000i   +0.0000000 +0.0000000i
  advanced     -2.0   +0.0000000 -0.7444698i   +0.0000000 -0.7444698i
```

Every entry agrees to `10⁻⁹`. On the real axis there is no contour: where the `iε` sits decides. Added to `k₀² − ω²`, it gives the time-symmetric `e^{−iω′|t|}/(2ω′)`; added to `k₀` itself, its sign picks a response only after `t = 0` (retarded) or only before it (advanced). The zeros are not small numbers that happen to round to zero: the retarded integrand is analytic in the upper half-plane, and for `t < 0` its integral cancels exactly.

#### The Sign of ε Picks the Arrow of Time

Flip the sign of `ε` in Feynman's prescription. Now the pole at `+ω` is above the axis and the one at `−ω` below, and closing the contours gives the *anti-Feynman* function, `G(t) = −e^{iω̄′|t|}/(2ω̄′) = −G_F(t)*`, where `ω̄′ = √(ω² + i|ε|)` is the complex conjugate of the `ω′` of positive `ε`, and `G_F` is taken at `+|ε|`. It is minus the anti-time-ordered product: positive frequencies now run backward. The `iε` is the arrow; reversing it reverses time.

A warning about the closed form. `mode_propagator(t, omega, eps, "feynman")` returns `e^{−iω′|t|}/(2ω′)` with `ω′ = √(ω² − iε)`, the principal square root. For `ε > 0` that root has `Im ω′ < 0` and the formula is the integral. For `ε < 0` the principal root has `Im ω′ > 0`, and the same formula grows like `e^{|Im ω′||t|}`. It no longer equals any contour integral. The general rule is to take the root of `ω′² = ω² − iε` whose imaginary part is negative; for `ε < 0` that is `−ω̄′`, and `e^{−iω′|t|}/(2ω′)` with this root is the anti-Feynman function.

**Example 4.30** (The sign of ε picks the arrow of time). With `ε = −0.1`:

```text
--- Example 4.30: The sign of eps picks the arrow of time
Feynman form with eps = -0.1 (anti-Feynman), omega = 1:
  t = +2.0: real-axis integral +0.1681953 -0.4188412i   -conj G_F(eps = +0.1) +0.1681953 -0.4188412i
             mode_propagator(eps = -0.1) -0.2552546 -0.4884719i  (|e^(-i omega' |t|)| = 1.10503: grows)
  t = -2.0: real-axis integral +0.1681953 -0.4188412i   -conj G_F(eps = +0.1) +0.1681953 -0.4188412i
             mode_propagator(eps = -0.1) -0.2552546 -0.4884719i  (|e^(-i omega' |t|)| = 1.10503: grows)
```

The real-axis integral, which knows nothing about roots, gives the anti-Feynman value `−G_F(t)*`. The closed form evaluated blindly at `ε < 0` gives a different, growing function. So making `ε` negative in `mode_propagator`, as the notebook invites, shows the growing branch rather than the backward-running propagator; `mode_propagator_numeric` is the reliable guide.

#### Exercises

**Exercise 4.30.** Why does `mode_propagator_numeric` need a separate routine for the tails? Estimate the error of simply truncating the integral at `|k₀| = K`.

<details><summary>Answer</summary>

Beyond the poles the integrand behaves like `i e^{−ik₀t}/k₀²`. The truncated tail `∫_K^∞ e^{−ik₀t}/k₀² dk₀` is of order `1/(K²|t|)` after one integration by parts; with the `1/(2π)` that is about `4 × 10⁻⁴` for `K = 14` and `|t| = 2`, far above the `10⁻⁹` target. The Fourier-weighted routine integrates the oscillation analytically and leaves a smooth, monotonic `1/k₀²` envelope.

</details>

**Exercise 4.31.** Show that the anti-Feynman function equals `−⟨0|T̄ x(t)x(0)|0⟩`, where `T̄` puts the *earlier* operator on the left.

<details><summary>Answer</summary>

For `t > 0`, `⟨0|x(t)x(0)|0⟩* = ⟨0|x(0)x(t)|0⟩`, which is the anti-time-ordered product. So `−G_F(t)* = −⟨0|T̄ x(t)x(0)|0⟩`, and likewise for `t < 0`. In the `ε → 0` limit this is `−e^{iω|t|}/(2ω)`: negative frequencies forward in time.

</details>

**Exercise 4.32.** Implement the rule "take the root with negative imaginary part" and check that `e^{−iw|t|}/(2w)` with `w² = 1 + 0.1i`, `Im w < 0`, reproduces the real-axis integral `0.1681953 − 0.4188412i` at `t = 2`.

<details><summary>Answer</summary>

The principal root is `ω̄′ = 1.0012461 + 0.0499378i`; the one with negative imaginary part is `w = −ω̄′`. Then `e^{−iw·2}/(2w) = −e^{2iω̄′}/(2ω̄′) = 0.1681953 − 0.4188412i`, as the program confirms. Choosing the sign by `Im w < 0` makes one formula correct for both signs of `ε`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- P. Jordan and W. Pauli, *Zur Quantenelektrodynamik ladungsfreier Felder*, Zeitschrift für Physik, 1928.
- R. P. Feynman, *The Theory of Positrons*, Physical Review, 1949.
- G. C. Hegerfeldt, *Remark on causality and particle localization*, Physical Review D, 1974.
- G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed., Cambridge University Press, 1944.
