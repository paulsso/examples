
## 5.2 The One-Loop Four-Point Function

The four-point vertex is where the coupling lives, so its divergence is the one that matters for the running of `λ`. This sub chapter computes it: the three channels and their combinatorics, then the bubble integral by Feynman parameters, in closed form, and continued to physical energies.

### 5.2.1 Three Channels and Their Weights

At order `λ²` four external lines can be joined through two vertices in three ways, according to which pair of external lines meets at the same vertex. Each way is a *channel*.

#### The 1PI Vertex at One Loop

The 1PI four-point vertex `Γ⁽⁴⁾` is the fourth derivative of the effective action `Γ[φ]` of Chapter 3. At tree level it is `λ`, the coefficient of `φ⁴/4!` in the action, so `Γ⁽⁴⁾` is literally the *effective quartic coupling*: the strength with which four field quanta interact once all loop corrections are included. At one loop each channel contributes a bubble: two propagators forming a closed loop between the two vertices. The loop momentum `k` runs through one propagator and `k + p` through the other, where `p` is the total momentum entering the vertex pair. Each bubble carries symmetry factor ½, because swapping its two internal lines gives the same diagram:

    Γ⁽⁴⁾(s, t, u) = λ − (λ²/2) [B(s) + B(t) + B(u)] + δ_λ,
    B(p²) = μ^ε ∫ dᵈk/(2π)ᵈ 1/[(k² + m²)((k + p)² + m²)].

The sign follows from the Euclidean weight. Two vertices give `(−λ)²/2!` from expanding `e^{−S_int}`, the combinatorics turn the `1/2!` and the two `1/4!` into the factor ½ per channel, and the vertex is read off with the opposite sign of the amputated four-point function, so the loop enters `Γ⁽⁴⁾` with a minus sign. Read physically, the interaction comes out weaker at small momentum, which is long distance, and stronger at large momentum: the pattern of the screened electric charge in QED. The same sign gives a positive β function in §5.4.

Each bubble has `D = 4 − 2·2 = 0`, a logarithmic divergence, and the divergence is the same constant in every channel because it comes from the region `k → ∞` where the external momentum is negligible. One counterterm `δ_λ` therefore removes all three: that is renormalizability at work, as Example 5.1 promised.

**Example 5.7** (Counting the contractions of the bubble). The factor ½ is easy to get wrong, so the program counts it by brute force. The order-`λ²` term of the four-point function is `(1/2!)(1/4!)²⟨φ₁φ₂φ₃φ₄ φ_x⁴ φ_y⁴⟩`, a Gaussian moment of twelve fields. `qfd.wick_pairings(12)` lists all its Wick pairings, and the program sorts them by the diagram they draw:

```text
--- Example 5.7: Counting the contractions of the bubble
<phi1 phi2 phi3 phi4 (phi_x^4)(phi_y^4)>: 10395 Wick pairings of 12 fields
  s-channel bubble: 576, t: 576, u: 576
  times 1/(2! 4!^2) = 0.5000 per channel
  tadpole on an external leg: 2304 pairings, weight 2.0000
```

The count `576 = 2 × 12 × 12 × 2` has a direct reading: choose which vertex receives lines 1 and 2 (2 ways), attach them to two of its four legs (`4 × 3 = 12`), attach lines 3 and 4 at the other vertex (12), and join the two leftover legs of each vertex crosswise (2 ways). Divided by `2!·4!² = 1152` it is ½. The other pairings are disconnected, or put a tadpole on an external line. Those 2304 pairings make four diagrams of weight ½ each. They correct a propagator rather than the vertex, so they are not 1PI and are dropped when the external lines are amputated. The quantum field theory book, §5.3.2, counted symmetry factors as relabellings of a diagram; the brute-force count is the same answer reached without any cleverness.

#### Euclidean Channel Momenta

Take all four external momenta incoming, `p₁ + p₂ + p₃ + p₄ = 0`, and define the squared momenta flowing through the three channels,

    s = (p₁ + p₂)²,     t = (p₁ + p₃)²,     u = (p₁ + p₄)².

In Euclidean space all three are non-negative. Expanding, `s + t + u = 3p₁² + p₂² + p₃² + p₄² + 2p₁·(p₂ + p₃ + p₄)`, and momentum conservation turns the last term into `−2p₁²`. So

    s + t + u = p₁² + p₂² + p₃² + p₄²,

the Euclidean form of the Minkowski identity `s + t + u = Σm²` for on-shell particles. The *symmetric point* `s = t = u = μ²` is a convenient place to define a coupling (§5.3.2), and the identity shows it needs `Σp_i² = 3μ²`, for instance `p_i² = 3μ²/4` for each line. Geometrically this is a pretty object: the four momenta have equal lengths and must satisfy `p_i·p_j = −μ²/4` for every pair, which makes the cosine of the angle between any two of them `−1/3`. That is the angle between the lines from the centre of a regular tetrahedron to its corners.

**Example 5.8** (The symmetric point as a tetrahedron). The four alternate corners of a cube, `(1, 1, 1)`, `(1, −1, −1)`, `(−1, 1, −1)` and `(−1, −1, 1)`, form a regular tetrahedron centred at the origin. Scaled by `μ/2` and given a fourth component zero, they are a set of external momenta:

```text
--- Example 5.8: The symmetric point as a tetrahedron
p_i = (mu/2) x vertices of a cube's inscribed tetrahedron (fourth component 0):
  p_i^2 = 0.7500, 0.7500, 0.7500, 0.7500   sum p_i = 0.0
  s = 1.0000, t = 1.0000, u = 1.0000   (mu = 1)
  cos(angle between p_1 and p_2) = -0.333333
  random momenta (seed 55): s + t + u = 31.60582109, sum p_i^2 = 31.60582109
```

The last line checks the identity on random momenta. The symmetric point is not on shell, and need not be: a renormalization condition only has to be a well-defined number, and Euclidean momenta keep every quantity real (§5.2.2 shows what happens otherwise).

#### Exercises

**Exercise 5.7.** Explain the symmetry factor ½ of the bubble as the order of the diagram's automorphism group, and say why the three channels are distinct diagrams and not one diagram counted three times.

<details><summary>Answer</summary>

With the external lines labelled and fixed, the only relabelling of the internal structure that leaves the diagram unchanged is the swap of the two internal propagators. The group has order 2, so the factor is ½. The channels are distinct because the external labels are fixed: in the `s` channel lines 1 and 2 share a vertex, in the `t` channel lines 1 and 3 do, and no relabelling of internal lines maps one onto the other. They also depend on different momenta, `s`, `t` and `u`.

</details>

**Exercise 5.8.** For `N` real fields with interaction `(λ/4!)(φ·φ)²` the vertex is `(λ/3)T_abcd` with `T_abcd = δ_abδ_cd + δ_acδ_bd + δ_adδ_bc`. Show that the three channels together carry the group factor `(N + 8)/9` relative to `N = 1`, so that the one-loop β function becomes `(N + 8)λ²/(3·16π²)`. Evaluate the coefficient for `N = 4`, the Higgs doublet, and translate it to the normalization `λ_H(H†H)²`.

<details><summary>Answer</summary>

The `s`-channel loop contracts two vertices on the internal indices: `Σ_ef T_abef T_efcd = (N + 4)δ_abδ_cd + 2δ_acδ_bd + 2δ_adδ_bc`. Adding the `t` and `u` channels, obtained by permuting `b, c, d`, gives `(N + 8)T_abcd`. For `N = 1`, `T = 3` and the sum is `9T`. With the factor `(λ/3)²` per loop against `λ/3` at tree level, the coefficient `3/(16π²)` becomes `(N + 8)/(3·16π²)`. For `N = 4` it is `12/(48π²) = 1/(4π²) = 0.025330` (the program verifies the tensor identity for `N = 1…4` and calls `qfd.phi4_beta_one_loop(λ, n_components=4)`). With `H†H = ½φ·φ`, `λ_H(H†H)² = (λ/4!)(φ·φ)²` means `λ = 6λ_H`, and `β_{λ_H} = 24λ_H²/(16π²)`, the familiar leading term of the Standard Model Higgs quartic.

</details>

**Exercise 5.9.** Show that at the symmetric point every pair of external momenta has `p_i·p_j = −μ²/4`, and that this is consistent with momentum conservation.

<details><summary>Answer</summary>

`s = (p₁ + p₂)² = p₁² + p₂² + 2p₁·p₂ = 3μ²/2 + 2p₁·p₂ = μ²` gives `p₁·p₂ = −μ²/4`, and the same for every pair by symmetry. Then `p₁·(p₁ + p₂ + p₃ + p₄) = 3μ²/4 − 3μ²/4 = 0`, as conservation requires.

</details>

### 5.2.2 Feynman Parameters and the Closed Form

The bubble has two different denominators. Feynman's trick turns them into one, after which the `d`-dimensional master integral of Chapter 4 does the rest.

#### Combining Denominators

The identity `1/(AB) = ∫₀¹ dx [xA + (1 − x)B]⁻²` (check it by doing the `x` integral) combines the two propagators of the bubble. With `A = (k + p)² + m²` and `B = k² + m²`, the combined denominator is

    x(k + p)² + (1 − x)k² + m² = k² + 2x k·p + x p² + m² = (k + xp)² + m² + x(1 − x)p².

Shift the loop momentum, `ℓ = k + xp`. In dimensional regularization the shift is legitimate because the integral is defined for every `d` where it converges and continued from there. The bubble becomes a single master integral,

    B(p²) = μ^ε ∫₀¹ dx ∫ dᵈℓ/(2π)ᵈ 1/(ℓ² + Δ)²,     Δ = m² + x(1 − x)p².

The quantity `Δ` plays the role of an effective mass squared: the external momentum has been traded for an `x`-dependent mass. Each value of `x` is a weighted average of the two propagators, and the trick is to average first and integrate the loop second.

**Example 5.9** (Feynman parameters checked in three dimensions). In `d = 3` the bubble converges, and it is known in closed form, `B₃(p) = arctan(p/2m)/(4πp)`. The program computes it three ways: by Feynman parameters with `qfd.loop_integral_dimreg(3, 2, Δ)` integrated over `x`; directly in three-dimensional spherical coordinates, with the angular integral done exactly and the radial one by quadrature; and from the closed form:

```text
--- Example 5.9: Feynman parameters checked in three dimensions
B_3(p) = int d^3k/(2pi)^3 1/((k^2+m^2)((k+p)^2+m^2)), m = 1:
  p =  0.5: Feynman parameter 0.0389895652   direct 0.0389895652   arctan form 0.0389895652
  p =  2.0: Feynman parameter 0.0312500000   direct 0.0312500000   arctan form 0.0312500000
  p = 10.0: Feynman parameter 0.0109291760   direct 0.0109291760   arctan form 0.0109291760
```

Ten digits agree in every row. Three dimensions is the right testing ground: everything converges, so the trick and the shift can be checked as ordinary calculus before they are trusted in the divergent case.

#### The Pole and the MS-bar Remainder

Now set `d = 4 − ε`. The master integral with `n = 2` is `Γ(2 − d/2)Δ^{d/2−2}/(4π)^{d/2} = Γ(ε/2)Δ^{−ε/2}/(4π)^{2−ε/2}`. Three expansions finish the job: `Γ(ε/2) = 2/ε − γ_E + O(ε)`, `(4π)^{ε/2} = 1 + (ε/2) ln 4π + …` and `(μ²/Δ)^{ε/2} = 1 + (ε/2) ln(μ²/Δ) + …`. Multiplying,

    B(p²) = (1/16π²) [ 2/ε − γ_E + ln 4π − ∫₀¹ dx ln((m² + x(1 − x)p²)/μ²) ] + O(ε).

The pole `2/ε` is the logarithmic divergence of the bubble, the same `ln Λ²` that Chapter 4 found with a cutoff, now dressed in its standard companions `−γ_E + ln 4π`. Everything that depends on the momentum is finite. In MS-bar the counterterm removes the bracket's first three terms, and what remains is the finite part

    B̄(p²) = −(1/16π²) ∫₀¹ dx ln[(m² + x(1 − x)p²)/μ²],

computed by `qfd.phi4_bubble_msbar(p2, m, mu)`. It is a function of two ratios, `p²/m²` and `μ²/m²`, and the dependence on `μ` is a pure additive constant, `ln(μ²/m²)/16π²`. Changing `μ` slides the curve up or down without changing its shape.

#### The Closed Form J

The Feynman-parameter integral can be done exactly. Write `a = p²/m²` and `f(x) = 1 + a x(1 − x)`, and define `J(p²) = ∫₀¹ dx ln f(x)`, so that at `μ = m`, `B̄ = −J/16π²`. Integrate by parts with `x − ½` as the antiderivative of 1, which kills the boundary terms because `ln f` vanishes at both ends:

    J = −∫₀¹ (x − ½) f′/f dx = ∫₀¹ a(1 − 2x)²/(2f) dx.

Since `a(1 − 2x)² = a − 4a x(1 − x) = a + 4 − 4f`, this is `J = −2 + ((a + 4)/2) ∫₀¹ dx/f`. The remaining integral has a quadratic denominator with roots `x± = (1 ± r)/2`, `r = √(1 + 4/a)`, and partial fractions give `∫₀¹ dx/f = (2/(ar)) ln((r + 1)/(r − 1))`. Since `(a + 4)/a = r²`,

    J(p²) = −2 + r ln[(r + 1)/(r − 1)],     r = √(1 + 4m²/p²).

Its two limits are worth knowing. For `p² ≪ m²`, `ln f ≈ a x(1 − x)` and `J ≈ p²/(6m²) − p⁴/(60m⁴)`: the bubble is analytic and tiny, because a heavy loop cannot resolve a soft probe. For `p² ≫ m²`, `J ≈ ln(p²/m²) − 2 + 2(ln(p²/m²) + 1)m²/p²`: the logarithm that makes the coupling run.

**Example 5.10** (The closed form of the MS-bar bubble). The program compares the module's quadrature with `−J` and with the appropriate limit:

```text
--- Example 5.10: The closed form of the MS-bar bubble
16 pi^2 Bbar(p^2), m = mu = 1: module quadrature against -J(p^2) and the limits
  p^2 =      0.01: 16pi^2 Bbar = -0.00166500   -J = -0.00166500   small-p: -0.00166500
  p^2 =       100: 16pi^2 Bbar = -2.71646729   -J = -2.71646729   large-p: -2.71727359
  p^2 =     1e+06: 16pi^2 Bbar = -11.81554019   -J = -11.81554019   large-p: -11.81554019
```

Quadrature and closed form agree to every digit. The large-momentum form is already good to `3 × 10⁻⁴` at `p² = 100` and exact to eight digits at `10⁶`. The QED vacuum polarization of the quantum field theory book, §11.3.2, is the same integral with an extra weight `x(1 − x)` from the fermion loop's numerator; its logarithm is what makes `α` run, and this one makes `λ` run.

#### Crossing the Threshold

Everything so far is Euclidean, where `p² ≥ 0` and `f(x) ≥ 1`. Physical scattering has Minkowski invariant `s = −p_E²`, and then `f(x) = 1 − x(1 − x)s/m²` can vanish. For `0 < s < 4m²` it stays positive, `r` becomes imaginary, and the closed form turns into an arctangent, `J = −2 + 2y arctan(1/y)` with `y = √(4m²/s − 1)`. At `s = 4m²` the minimum `f(½) = 1 − s/(4m²)` touches zero: this is the threshold `√s = 2m` for producing two real particles. Above it, `f` is negative on an interval of `x` of length `β = √(1 − 4m²/s)`, the velocity of either particle in the centre-of-mass frame. The Feynman prescription `m² → m² − i0` of the quantum field theory book makes `ln(−|f| − i0) = ln|f| − iπ` there, so

    J(s) = −2 + β ln[(1 + β)/(1 − β)] − iπβ,     s > 4m².

The real part continues the Euclidean function, and the imaginary part switches on at threshold.

**Example 5.11** (Crossing the threshold). The program integrates `ln|f|` piecewise between its zeros and adds `−π` times the length of the negative interval, then compares with the closed forms:

```text
--- Example 5.11: Crossing the threshold
J(s) = int_0^1 dx ln(1 - x(1-x)s/m^2 - i0) at Minkowski s = -p_E^2, m = 1:
  s =   2.0: quadrature -0.42920367 +0.00000000i   closed form -0.42920367 +0.00000000i
  s =   4.0: quadrature -2.00000000 +0.00000000i   closed form -2.00000000 +0.00000000i
  s =   5.0: quadrature -1.56959106 -1.40496295i   closed form -1.56959106 -1.40496295i
  s =  10.0: quadrature -0.40166852 -2.43346721i   closed form -0.40166852 -2.43346721i
  s = 100.0: quadrature +2.49223029 -3.07811959i   closed form +2.49223029 -3.07811959i
  s = 10, lambda = 1: Im M = (lambda^2/32pi^2) pi beta = 0.00770506;  2 sqrt(s) |p| sigma = 0.00770506
```

The imaginary part is not an accident of the prescription. The Minkowski amplitude is `M = −Γ⁽⁴⁾` continued (tree level `M = −λ`), so the `s`-channel bubble gives `Im M = (λ²/2)(πβ/16π²) = λ²β/(32π)`. The last line compares it with `2√s|p|σ`, the right side of the optical theorem, using the tree-level cross section `σ = λ²/(32πs)`. They agree exactly. This is the calculation of the quantum field theory book, §6.1.3 (Example 6.7), seen from the renormalized vertex: the imaginary part of the loop is the probability of actually producing the two particles that the loop only borrowed. Renormalization touches only the real part. A counterterm is a real constant, and no counterterm could ever fake an imaginary part that is fixed by unitarity.

This is also why §5.3 defines couplings at Euclidean momenta. Below threshold the vertex is real, and a coupling defined there is a single real number.

#### Exercises

**Exercise 5.10.** Derive the partial-fraction integral `∫₀¹ dx/(1 + a x(1 − x)) = (2/(ar)) ln((r + 1)/(r − 1))`, and evaluate `16π²B̄` at the Euclidean point `p² = 4m²` with `μ = m`.

<details><summary>Answer</summary>

`1 + ax(1 − x) = a(x₊ − x)(x − x₋)` with `x₊ − x₋ = r`, so `1/f = (1/(ar))[1/(x₊ − x) + 1/(x − x₋)]`. Integrating from 0 to 1 gives `(1/(ar))[ln(x₊/(x₊ − 1)) + ln((1 − x₋)/(−x₋))]`, and both logarithms equal `ln((r + 1)/(r − 1))`. At `p² = 4m²`, `r = √2` and `J = −2 + √2 ln((√2 + 1)/(√2 − 1)) = −2 + 2√2 ln(1 + √2)`, so `16π²B̄ = −J = −0.49290096`, as `qfd.phi4_bubble_msbar(4.0)` gives. Note that Euclidean `p² = 4m²` is far from the threshold, which sits at Euclidean `p² = −4m²`.

</details>

**Exercise 5.11.** Use the closed form of Example 5.9 to evaluate the three-dimensional bubble at `p = 2m`, and explain why its large-`p` behaviour `1/(8p)` contains no logarithm.

<details><summary>Answer</summary>

`B₃(2m) = arctan(1)/(8πm) = (π/4)/(8πm) = 1/(32m)`; the Feynman-parameter quadrature gives `0.03125` at `m = 1`. For `p ≫ m`, `arctan → π/2` and `B₃ → 1/(8p)`, a power. In `d = 3` the coupling has dimension one, so the natural expansion parameter is `λ/p`, which falls with momentum: the theory is super-renormalizable and free at high momentum, and there is no logarithm because there is no divergence to leave one.

</details>

**Exercise 5.12.** Where, as a function of complex `s`, is `J(s)` non-analytic? Why is a coupling defined at Euclidean momenta always real?

<details><summary>Answer</summary>

`J` has a branch cut along real `s > 4m²`, starting at the two-particle threshold; elsewhere it is analytic. Euclidean momenta are `s = −p_E² ≤ 0`, far from the cut, where `f(x) ≥ 1` and the logarithm is real. The cut is the analytic signature of real intermediate states, which only exist at timelike momenta above threshold.

</details>
