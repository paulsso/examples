## 4.2 The Commutator and Microcausality

The correlator tells us what the vacuum looks like; the commutator tells us what can influence what. This sub chapter shows that the commutator of two free fields is an ordinary number, that it vanishes at spacelike separation for a reason of pure geometry, and that inside the light cone it is the Pauli–Jordan function, built from a Bessel function `J₁` and a δ-function on the cone itself.

### 4.2.1 A c-Number Commutator

The commutator of two fields at different points could have been an operator, as complicated as the fields themselves. For a free field it is not, and that makes the causality question a question about one function.

#### Two Orderings, One Function

Write out `[φ(x), φ(y)]` with the mode expansion. The `aa` and `a†a†` terms cancel between the two orderings, and the mixed terms leave only the commutators `[a_p, a_q†] = (2π)³δ³(p − q)`:

    [φ(x), φ(y)] = ∫ d³p/((2π)³ 2E_p) ( e^{−ip·(x−y)} − e^{ip·(x−y)} ) = D(x − y) − D(y − x).

The right side contains no operators. The commutator is a *c-number*, a multiple of the identity, so its expectation value is the same in every state, and `⟨0|[φ(x), φ(y)]|0⟩` tells the whole story. The correlator, by contrast, depends on the state: in a state with particles present, the field fluctuates more.

The same is true of a single oscillator, where it is the familiar `[x(t), x(0)] = −i sin(ωt)/ω`, obtained from `x(t) = x cos ωt + (p/ω) sin ωt` and `[x, p] = i`. Picture a pendulum: how much it is swinging depends on how it was prepared, but how a nudge now changes its position later, the response, depends only on its frequency.

**Example 4.9** (The same commutator in every state). On the finite-difference oscillator of Example 4.1, the program evaluates `⟨n|x(t)x(0)|n⟩` and the commutator in the ground state and the first excited state at `t = 1`:

```text
--- Example 4.9: The same commutator in every state
oscillator, omega = 1, t = 1 (grid):
  <0|x(t)x(0)|0> = +0.27016 -0.42070i     <1|x(t)x(0)|1> = +0.81049 -0.42063i
  <0|[x(t),x(0)]|0> = +0.00000 -0.84140i  <1|[x(t),x(0)]|1> = +0.00000 -0.84126i
  -i sin(omega t)/omega = +0.00000 -0.84147i
```

The correlators differ: in `|1⟩` the real part is three times larger, `(3 cos 1)/2 = 0.81045` against `(cos 1)/2 = 0.27015`, because the excited oscillator swings more (Exercise 4.12). The commutators agree with each other and with `−i sin 1` to the grid's accuracy, a few parts in `10⁴`.

#### A Rotation That Reverses a Spacelike Interval

Now the geometry. Suppose `x − y` is spacelike. Since `D` is Lorentz invariant under proper orthochronous transformations, `D(y − x) = D(Λ(x − y))` for any such `Λ` that maps `x − y` to `−(x − y)`. If such a `Λ` exists, the two terms of the commutator are equal and

    [φ(x), φ(y)] = 0     for (x − y)² < 0.

It does exist. Boost to the frame in which `x − y = (0, r)` is purely spatial. A rotation by `π` about any axis perpendicular to `r` takes `(0, r)` to `(0, −r)`, and boosting back gives `−(x − y)`. Each step can be built up continuously from the identity, so the product is proper and orthochronous. This is *microcausality*: field operators at spacelike separation commute, and by Exercise 4.8 no measurement at one point can affect the statistics at the other.

**Example 4.10** (The rotation that reverses a spacelike interval). For `x − y = (1, 2, 0, 0)` the program builds `Λ = B(η) R_z(π) B(−η)` from `qft.boost_matrix` and `qft.rotation_matrix`, with `tanh η = 1/2`:

```text
--- Example 4.10: The rotation that reverses a spacelike interval
Lambda = B(+0.549306) R_z(pi) B(-0.549306)
Lambda (1, 2, 0, 0) = (-1.000000, -2.000000, +0.000000, +0.000000)
Lorentz: True   det = +1.000000   Lambda^0_0 = 1.666667
```

The matrix preserves the metric, has determinant `+1` and `Λ⁰₀ = 5/3 > 0`, so it is proper and orthochronous, and it reverses the interval exactly. Notice what it does physically: in the original frame `x` was *later* than `y` by one unit of time; after `Λ`, the separation is `(−1, −2)`, so in the new frame the same two events have the opposite time order. That is the whole point. Two spacelike events have no invariant time order, so if one could influence the other, some observer would see the effect before the cause.

#### No Such Map for a Timelike Interval

Inside the light cone the argument fails, and it must. A proper orthochronous `Λ` has `Λ⁰₀ ≥ 1` and, by `ΛᵀgΛ = g`, `(Λ⁰₀)² − Σ_i (Λ⁰_i)² = 1`. For a timelike vector `x = (t, x)` with `t > |x|`,

    t′ = Λ⁰₀ t + Σ_i Λ⁰_i x^i ≥ Λ⁰₀ t − √((Λ⁰₀)² − 1) |x| > 0,

by the Cauchy–Schwarz inequality. No continuous transformation can reverse the time order of timelike events, so `D(x)` and `D(−x)` need not be equal, and the commutator can be nonzero. That is as it should be: a disturbance at `y` *can* affect a later point `x` inside its future cone.

**Example 4.11** (No continuous map reverses a timelike interval). The program draws 2000 random proper orthochronous transformations (seed 11), each a product of three random boosts and rotations, and applies them to a timelike and a spacelike interval:

```text
--- Example 4.11: No continuous map reverses a timelike interval
2000 random proper orthochronous transformations (three boosts and rotations each):
  timelike (2, 1, 0, 0): time component negative in 0 of 2000; min t' = 1.7982 >= sigma = 1.7321
  spacelike (1, 2, 0, 0): time component negative in 465 of 2000
```

The timelike interval never changes its time order, and its time component never falls below the proper time `σ = √(t² − r²) = √3`, which is reached only in the rest frame of the interval. The spacelike interval reverses its time order in almost a quarter of the frames.

#### Exercises

**Exercise 4.10.** Show that at equal times `∂_t ⟨0|[φ(t, x), φ(0)]|0⟩ |_{t=0} = −iδ³(x)`, and explain why this is just the canonical commutator of Chapter 3.

<details><summary>Answer</summary>

Differentiate `D(x) − D(−x)` under the integral: at `t = 0` it gives `∫ d³p/((2π)³ 2E_p)(−iE_p − iE_p) e^{ip·x} = −i ∫ d³p/(2π)³ e^{ip·x} = −iδ³(x)`. Since `∂_t φ = π`, this is `[π(0, x), φ(0)] = −iδ³(x)`, the equal-time commutator `[φ(x), π(y)] = iδ³(x − y)` with the order reversed. The commutator vanishes at `t = 0, x ≠ 0`, while its time derivative is a δ-function: the commutator "switches on" exactly at the tip of the light cone.

</details>

**Exercise 4.11.** For the transformation of Example 4.10, show by hand that `Λ⁰₀ = (1 + v²)/(1 − v²) = 5/3` with `v = 1/2`. Then find the velocity of a single boost along `x` that turns `(1, 2)` into `(−1, 2)`, so that the two events occur in the opposite order.

<details><summary>Answer</summary>

`B(−η)` maps `(1, 2)` to `(0, √3)`; the rotation sends it to `(0, −√3)`; `B(η)` gives `(−γv√3, −γ√3) = (−1, −2)` with `γ = 2/√3`. The 00 element of the product is `γ²(1 + v²) = (4/3)(5/4) = 5/3`. For a single boost, `t′ = γ(1 − 2v) = −1` gives `1 − 4v + 4v² = 1 − v²`, so `v = 4/5` and `γ = 5/3`; then `x′ = γ(2 − v) = 2`. The velocity `4/5` is the relativistic sum of `1/2` and `1/2`, and indeed `Λ = R_z(π) B(−2η)`: conjugating a boost along `x` by a rotation through `π` about `z` reverses it.

</details>

**Exercise 4.12.** For the oscillator state `|n⟩`, show that `⟨n|x(t)x(0)|n⟩ = ((n + 1)e^{−iωt} + n e^{iωt})/(2ω)`, and that the commutator is `−i sin(ωt)/ω` for every `n`.

<details><summary>Answer</summary>

`x|n⟩` has components on `|n + 1⟩` with `|⟨n+1|x|n⟩|² = (n + 1)/(2ω)` and on `|n − 1⟩` with `|⟨n−1|x|n⟩|² = n/(2ω)`. The intermediate state `|n ± 1⟩` contributes the phase `e^{∓iωt}`. Subtracting the other ordering (replace `t` by `−t`) leaves `((n + 1) − n)(e^{−iωt} − e^{iωt})/(2ω) = −i sin(ωt)/ω`. For `n = 1` and `t = 1` the correlator is `(e^{i} + 2e^{−i})/2 = 0.81045 − 0.42074i`, as Example 4.9 found on the grid.

</details>

### 4.2.2 Particles, Antiparticles and a Cancellation

The geometric proof is complete, but it hides the physics. For a complex field the two terms of the commutator are different processes, a particle going one way and an antiparticle going the other, and what the proof shows is that outside the light cone their amplitudes are equal.

#### The Complex Field

A complex scalar field (Chapter 2) has two kinds of quanta, created by `a_p†` and `b_p†`, with opposite charge:

    φ(x) = ∫ d³p/(2π)³ (1/√(2E_p)) ( a_p e^{−ip·x} + b_p† e^{ip·x} ).

`φ` annihilates a particle or creates an antiparticle; `φ†` does the reverse. The commutator that matters for causality is

    [φ(x), φ†(y)] = ∫ d³p/((2π)³ 2E_p) ( e^{−ip·(x−y)} − e^{ip·(x−y)} ) = D(x − y) − D(y − x).

The first exponential comes from `[a_p, a_q†]` and the second from `[b_p†, b_q] = −(2π)³δ³(p − q)`. The first term, `⟨0|φ(x)φ†(y)|0⟩ = D(x − y)`, is a *particle* created at `y` and absorbed at `x`. The second, `⟨0|φ†(y)φ(x)|0⟩ = D(y − x)`, is an *antiparticle* created at `x` and absorbed at `y`; it enters with a minus sign because `[b†, b] = −[b, b†]`. Outside the light cone, the particle's leak from `y` to `x` is exactly cancelled by the antiparticle's leak from `x` to `y`. A theory with particles but no antiparticles could not be causal: the leak of Chapter 1 would have nothing to cancel against. For a real field the particle is its own antiparticle, and the two terms are the two time orderings of the same quantum.

**Example 4.12** (Particle and antiparticle terms). The program evaluates both terms at the spacelike point `(1, 2)` and at the timelike point `(2, 1)`, using `qft.wightman_function` at `t − iε` with `ε = 10⁻¹⁰`:

```text
--- Example 4.12: Particle and antiparticle terms
spacelike (t, r) = (1, 2): D(x) = +0.0029298 +0.0000000i   D(-x) = +0.0029298 +0.0000000i
                           D(x) - D(-x) = +0.0000000 +0.0000000i
timelike  (t, r) = (2, 1): D(x) = -0.0060867 +0.0133104i   D(-x) = -0.0060867 -0.0133104i
                           D(x) - D(-x) = +0.0000000 +0.0266208i
```

At the spacelike point both terms are real and equal, `2.93 × 10⁻³`, and they cancel. At the timelike point they are complex conjugates, so their real parts cancel and their imaginary parts add to `0.0266i`. Neither process is suppressed outside the cone; they just come with opposite signs and equal size.

#### A Cancellation, Not a Zero

The cancellation can be watched happening. Regulate the commutator as the module does, with a factor `e^{−εE_p}` in the momentum integral, the same Abel damping as in [§4.1.2](#412-the-equal-time-correlator). It multiplies the particle term `e^{−iE_p t}` and the antiparticle term `e^{+iE_p t}` alike, which turns `t` into `t − iε` in the first and `−t` into `−t − iε` in the second:

    C_ε(t, r) = D(t − iε, r) − D(−t − iε, r).

At a spacelike point, `D(t, r)` is an even function of `t` (it depends on `r² − t²`), so `∂_t D` is odd, and expanding to first order in `ε`,

    C_ε ≈ −iε [∂_t D(t, r) − ∂_t D(−t, r)] = −2iε ∂_t D(t, r) = −ε U(t, r),

with `U = 2i ∂_t D` the leaking amplitude of [§4.1.3](#413-where-it-fails-the-amplitude-outside-the-light-cone). The regulated commutator vanishes linearly in `ε`, and its slope is the Chapter 1 amplitude: the residue of an imperfect cancellation between two leaks of size `U`.

**Example 4.13** (A cancellation, not a zero). At the spacelike point `(1, 2)`:

```text
--- Example 4.13: A cancellation, not a zero
regulated commutator C = D(t - i eps, r) - D(-t - i eps, r) at the spacelike point (1, 2):
    eps        C                C/eps
   0.30   -1.74872e-03i    -0.0058291i
   0.10   -6.49818e-04i    -0.0064982i
   0.03   -1.97458e-04i    -0.0065819i
   0.01   -6.58938e-05i    -0.0065894i
  eps -> 0 slope: -U(1, 2) = -0.0065903i
```

`C/ε` converges to `−U(1, 2) = −0.0065903i`, the number of Example 4.7. At `ε = 0.03` the commutator is `−1.97 × 10⁻⁴i`, while `D` itself is `2.93 × 10⁻³`, fifteen times larger, and it keeps shrinking as `ε` does while `D` stays put.

#### Exercises

**Exercise 4.13.** Write `[φ(x), φ†(y)]` for the complex field as a particle term minus an antiparticle term, and show that they cancel at spacelike separation. What are `[φ(x), φ(y)]` and `[φ†(x), φ†(y)]`?

<details><summary>Answer</summary>

`φ(x)φ†(y)` contains `a_p a_q† e^{−ip·x + iq·y}` and `b_p† b_q e^{ip·x − iq·y}`; with `[a_p, a_q†] = [b_p, b_q†] = (2π)³δ³(p − q)` the commutator is `∫ d³p/((2π)³2E_p)(e^{−ip·(x−y)} − e^{ip·(x−y)}) = D(x − y) − D(y − x)`. The first term is from `a, a†` (particles) and the second from `b, b†` (antiparticles). They are equal at spacelike separation by the rotation argument of [§4.2.1](#421-a-c-number-commutator). `[φ(x), φ(y)] = 0` everywhere, because `φ` contains `a` and `b†`, which commute with each other.

</details>

**Exercise 4.14.** Derive `C_ε ≈ −εU` at spacelike separation, and use the table of Example 4.13 to estimate the size of the `ε²` correction.

<details><summary>Answer</summary>

`D(±t − iε, r) = D(±t, r) − iε ∂_t D(±t, r) + O(ε²)`, and `∂_t D` is odd at spacelike points, so the difference is `−2iε ∂_t D(t, r) = −εU`. Since `D(t − iε) − D(−t − iε)` changes sign when `ε → −ε` and `t → −t` together, and `D` is even in `t`, the correction is odd in `ε`: it is `O(ε³)`, and `C/ε − (−U)` should scale as `ε²`. From the table, `C/ε + U` is `7.6 × 10⁻⁴` at `ε = 0.3` and `8.4 × 10⁻⁶` at `ε = 0.03`, a ratio of 90 for a factor 10 in `ε`, close to the expected 100.

</details>

**Exercise 4.15.** A real scalar field has no separate antiparticle. Which term of `[φ(x), φ(y)]` plays the role of the antiparticle, and why does the cancellation still work?

<details><summary>Answer</summary>

`D(y − x) = ⟨0|φ(y)φ(x)|0⟩` is the amplitude for a quantum created at `x` to be absorbed at `y`, the same particle going the other way. For a real field the particle is its own antiparticle, and the commutator subtracts the two directions of travel. They have equal amplitudes at spacelike separation because no observer can say which direction is "forward" in time there.

</details>

### 4.2.3 Inside the Light Cone: The Pauli–Jordan Function

Outside the cone the commutator vanishes. Inside, it is a definite function, which Jordan and Pauli (1928) found for the photon field. It follows from the same formula, continued in `t`.

#### Analytic in the Lower Half-Plane

Treat `D(t, r) = m K₁(ms)/(4π²s)`, `s = √(r² − t²)`, as a function of complex `t`. The momentum integral `∫ d³p/((2π)³2E_p) e^{−iE_p t + ip·x}` converges whenever `Im t < 0`, because `|e^{−iE_p t}| = e^{E_p Im t}` decays. So `D(t − iε, r)` is an analytic function of `t` in the lower half-plane, and the closed form, with the principal square root, is that function. `qft.wightman_function` accepts complex `t` for exactly this reason. The commutator regulated by `e^{−εE}` is

    C_ε = D(t − iε, r) − D(−t − iε, r),

and `qft.pauli_jordan_numeric` computes it directly by momentum integration.

The two terms approach the real axis from below. Follow `s² = r² − (t − iε)² = r² − t² + ε² + 2iεt`:

- outside the cone, `r² > t²`, `s²` approaches the positive real axis from either side, `s → √(r² − t²)` for both terms, and they become equal;
- inside the cone, `t² > r²`, `s²` approaches the negative real axis, from above for the first term (`t > 0`) and from below for the second. The square roots land on opposite sides: `s → +iσ` and `s → −iσ`, with `σ = √(t² − r²)` the proper time.

One analytic function, two boundary values: equal outside the cone, different inside.

**Example 4.14** (The regulated commutator by k-integration). The program integrates the regulated commutator over momenta with `qft.pauli_jordan_numeric` at three values of `ε` and compares each with the `K₁` form; the last column is `qft.pauli_jordan`, the `ε → 0` limit:

```text
--- Example 4.14: The regulated commutator by k-integration
C = <0|[phi(t, x), phi(0)]|0> regulated by e^{-eps E}, m = 1:
  (t, r)      eps = 0.3      eps = 0.1      eps = 0.03     eps -> 0
  (1, 2)   -1.74872e-03i -6.49818e-04i -1.97458e-04i   +0.00000e+00i
  (2, 1)   +1.52475e-02i +2.25930e-02i +2.54022e-02i   +2.66208e-02i
every k-integral agrees with D(t - i eps, r) - D(-t - i eps, r) to 1e-11
```

At the spacelike point the commutator goes to zero linearly, as Example 4.13 showed. At the timelike point it converges to `0.02662i`. The momentum integral needs a cutoff `p_max = 45/ε`, so the work grows like `1/ε`: one cannot simply set `ε = 0` in the numerics, which is why the limit is taken analytically.

#### From K₁ to J₁

Inside the cone the two boundary values are `K₁(±imσ)`, Bessel functions of imaginary argument. These are Hankel functions: for real `x > 0`,

    K₁(ix) = −(π/2) H₁⁽²⁾(x),     K₁(−ix) = −(π/2) H₁⁽¹⁾(x),

and since `H₁⁽¹⁾ + H₁⁽²⁾ = 2J₁`, their sum is `−πJ₁(x)`. For `t > 0`,

    C = (m/(4π²)) [ K₁(imσ)/(iσ) − K₁(−imσ)/(−iσ) ] = (m/(4π² iσ)) (−π J₁(mσ)) = i m J₁(mσ)/(4πσ).

For `t < 0` the two terms swap roles and the sign flips. Together with the result outside the cone,

    ⟨0|[φ(t, x), φ(0)]|0⟩ = i sgn(t) m J₁(mσ)/(4πσ)   inside the cone,   0   outside,

plus a δ-function on the cone itself, which the next topic finds. `qft.pauli_jordan` returns exactly this, without the δ-function. The Hankel functions are outgoing and incoming waves in proper time; their sum, the standing wave `J₁`, oscillates inside the cone instead of decaying like `K₁` outside it.

**Example 4.15** (From K₁ to J₁). The program checks the two Hankel identities and their sum at `x = mσ = √3`, the timelike point `(2, 1)`:

```text
--- Example 4.15: From K1 to J1
x = m sigma = sqrt 3 = 1.732051
K1(+ix) = -0.9101452 -0.4162010i   -(pi/2) H1^(2)(x) = -0.9101452 -0.4162010i
K1(-ix) = -0.9101452 +0.4162010i   -(pi/2) H1^(1)(x) = -0.9101452 +0.4162010i
K1(+ix) + K1(-ix) = -1.8202904 +0.0000000i   -pi J1(x) = -1.8202904
pauli_jordan(2, 1, 1) = 0.0266207522 i = i m J1(m sigma)/(4 pi sigma)
```

The imaginary parts, the Neumann function `Y₁`, cancel in the sum, and `−πJ₁(√3)` is left. The commutator `0.02662075225i` at `(2, 1)` is the limit of the `ε` sequence in Example 4.14.

#### The Light-Cone Delta Function

On the cone, `s → 0`, and `K₁(ms)/s ≈ 1/(ms²)` blows up: the short-distance, massless part of `D` lives there. For `m = 0`, `D(t − iε, r) = 1/(4π²(r² − (t − iε)²))`, and with `u = t² − r²`,

    C = (1/4π²) [ 1/(−u + iε′) − 1/(−u − iε′) ] = −(1/4π²) [ 1/(u − iε′) − 1/(u + iε′) ],     ε′ = 2εt.

The Sokhotski–Plemelj formula, `1/(u ∓ iε′) = P(1/u) ± iπδ(u)`, turns the bracket into `2πi sgn(t) δ(u)`, so

    ⟨0|[φ(x), φ(0)]|0⟩_{m=0} = −(i/2π) sgn(t) δ(t² − r²).

A massless disturbance travels exactly on the light cone, like a flash of light; a massive one also fills the inside of the cone, with the `J₁` tail, because its components travel at all speeds below `c`. The massive commutator has the same δ-function term, since its short-distance behaviour is massless.

**Example 4.16** (The light-cone delta function). The δ-function is visible only through integrals. At `r = 1`, `δ(t² − r²) = δ(t − r)/(2r)` for `t > 0`, so the integral of the commutator over `0 < t < ∞` should be `−i/(4πr)`. The program integrates the regulated massless commutator numerically:

```text
--- Example 4.16: The light-cone delta function
massless commutator, regulated: (1/(4 pi^2)) [1/(r^2 - (t - i eps)^2) - 1/(r^2 - (t + i eps)^2)], r = 1
integrated over 0 < t < infinity, against -i/(4 pi r) from -(i/2 pi) delta(t^2 - r^2):
  eps = 0.05   integral = -0.0770465i  closed form -1/(4 pi r) + atan(eps/r)/(2 pi^2 r) = -0.0770465
  eps = 0.01   integral = -0.0790709i  closed form -1/(4 pi r) + atan(eps/r)/(2 pi^2 r) = -0.0790709
  eps = 0.002  integral = -0.0794762i  closed form -1/(4 pi r) + atan(eps/r)/(2 pi^2 r) = -0.0794762
  eps -> 0:      -1/(4 pi r) = -0.0795775i
```

At finite `ε` the spike has width about `ε` and the integral is exactly `−1/(4πr) + arctan(ε/r)/(2π²r)` (Exercise 4.18), which tends to the δ-function weight as `ε → 0`.

#### Exercises

**Exercise 4.16.** Show that just inside the cone, `σ → 0`, the massive commutator tends to `i sgn(t) m²/(8π)`, and evaluate it for `m = 1`.

<details><summary>Answer</summary>

`J₁(z) ≈ z/2` for small `z`, so `m J₁(mσ)/(4πσ) → m²/(8π) = 0.0397887` for `m = 1`. The `J₁` part is finite on the cone; the singular part is the δ-function. As `σ` grows, `J₁(mσ)/σ` oscillates and decays like `σ^{−3/2}`.

</details>

**Exercise 4.17.** Show that `⟨0|[φ(t, x), φ(0)]|0⟩` is odd in `t` and purely imaginary for real `(t, r)`, and explain why both properties follow from `φ` being Hermitian.

<details><summary>Answer</summary>

Swapping the order of a commutator flips its sign, and `[φ(x), φ(0)] = −[φ(0), φ(x)]`; by translation invariance the latter is `−[φ(−x), φ(0)]`, and since `D` depends only on `r` and `t`, this is the commutator at `−t`. So it is odd. For Hermitian `A, B`, `[A, B]† = [B, A] = −[A, B]`, so the commutator is anti-Hermitian; a c-number that is anti-Hermitian is imaginary.

</details>

**Exercise 4.18.** Derive the finite-`ε` integral of Example 4.16, `−1/(4πr) + arctan(ε/r)/(2π²r)`.

<details><summary>Answer</summary>

For real `t` the second term is the conjugate of the first, so the integrand is `(2i/4π²) Im[1/(r² − z²)]` with `z = t − iε`. An antiderivative of `1/(r² − z²)` is `(1/2r) ln((r + z)/(r − z))`. At `t → ∞`, `(r + z)/(r − z) → −1` from below the real axis, so the logarithm tends to `−iπ`; at `t = 0`, `z = −iε` and the logarithm is `ln((r − iε)/(r + iε)) = −2i arctan(ε/r)`. The integral is `(1/2r)(−iπ + 2i arctan(ε/r))`, and multiplying by `2/(4π²)` and taking the coefficient of `i` gives the result.

</details>

