
## 6.3 Partial Waves

For a central potential, angular momentum is conserved. Sorting the incident wave by angular momentum splits the scattering problem into independent one-dimensional problems, one for each `l`, and each is solved by a single real number. This is the exact method, and it is the natural language for low energies.

### 6.3.1 Phase Shifts

A plane wave contains every angular momentum. This section takes it apart, shows what a central potential can do to each piece, and computes the result with the course's Numerov solver.

#### Concentric Rings: The Plane Wave by Angular Momentum

A plane wave along `z` is symmetric about the `z` axis, so it can be expanded in the `m = 0` spherical harmonics, which are proportional to the Legendre polynomials `P_l(cos θ)` (the quantum mechanics book, §9.2.2). The radial factors must solve the free radial equation and be regular at the origin, which makes them spherical Bessel functions `j_l(kr)`. The coefficients follow from orthogonality, and the result is **Rayleigh's expansion**:

    e^{ikz} = e^{ikr cos θ} = Σ_{l=0}^∞ (2l+1) i^l j_l(kr) P_l(cos θ).

Two facts about `j_l` carry the physics. Near the origin `j_l(x) ≈ x^l/(2l+1)!!`, tiny for `x ≪ l`. Far away `j_l(x) → sin(x − lπ/2)/x`. The first says that the `l`-th partial wave hardly penetrates inside `r ≈ l/k`, the classical distance of closest approach of a free particle with angular momentum `ħl` and momentum `ħk`. Classically `L = ħkb` with `b` the impact parameter, so `l ≈ kb`.

Picture the target as an archery target of concentric rings. The ring between `b = l/k` and `(l+1)/k` has area `π(2l+1)/k²` and corresponds to partial wave `l`. A potential of range `R` can only affect the rings it covers, `l ≲ kR`. At low energy only the bull's-eye, `l = 0`, matters. At high energy many rings do, and the sum over `l` becomes the sum over impact parameters of classical mechanics.

**Example 6.14** (The plane wave as a sum of partial waves). The program sums Rayleigh's series at `kr = 5` and compares it with `e^{ikr cos θ}`:

```text
--- Example 6.14: The plane wave as a sum of partial waves
e^(ikr cos theta) = sum (2l+1) i^l j_l(kr) P_l(cos theta) at kr = 5, theta = 0.7:
  l <=  2: |sum - exact| = 5.28e-01
  l <=  5: |sum - exact| = 2.14e-01
  l <=  8: |sum - exact| = 8.98e-03
  l <= 12: |sum - exact| = 1.93e-05
  l <= 20: |sum - exact| = 8.01e-13
```

Up to `l ≈ kr = 5` the error stays of order 1. Beyond it the error collapses faster than exponentially, because `j_l(5)` for `l ≫ 5` is already in its `x^l/(2l+1)!!` regime. A point at radius `r` sees only partial waves with `l ≲ kr`, the rings that reach it.

#### The Phase Shift and the Amplitude

Far away each partial wave is a superposition of an incoming and an outgoing spherical wave of equal strength:

    j_l(kr) → [e^{i(kr − lπ/2)} − e^{−i(kr − lπ/2)}]/(2ikr).

What can a central potential do to it? It cannot change `l`, because angular momentum is conserved. It cannot change the incoming part, which is fixed by the beam. And it cannot change the size of the outgoing part either: probability flowing in through a large sphere in the `l`-th wave must flow out in the same wave. The only freedom left is a phase. The potential multiplies the outgoing wave by `S_l = e^{2iδ_l}`, which defines the **phase shift** `δ_l`. The radial function beyond the potential is then, up to normalization,

    R_l(r) ∝ cos δ_l j_l(kr) − sin δ_l y_l(kr) → sin(kr − lπ/2 + δ_l)/(kr),

with `y_l` the irregular spherical Bessel function, which is allowed outside the potential because the origin is excluded there. The wave is shifted by `δ_l` relative to the free wave: forward (pulled in) for an attractive potential, which speeds the particle up inside, and backward (pushed out) for a repulsive one.

Subtracting the incident wave leaves only outgoing waves, `(2l+1) i^l P_l (S_l − 1) e^{i(kr − lπ/2)}/(2ikr)`, and since `i^l e^{−ilπ/2} = 1` this is `(2l+1)P_l (e^{2iδ_l} − 1)/(2ik) · e^{ikr}/r`. With `(e^{2iδ} − 1)/(2i) = e^{iδ} sin δ`,

    f(θ) = (1/k) Σ_{l=0}^∞ (2l+1) e^{iδ_l} sin δ_l P_l(cos θ),      σ = (4π/k²) Σ_{l=0}^∞ (2l+1) sin²δ_l.

The total cross section follows from `∫P_l P_{l′} dΩ = 4πδ_{ll′}/(2l+1)`: partial waves do not interfere in `σ`, though they do in `dσ/dΩ`. The course functions `partial_wave_amplitude(deltas, k, theta)` and `partial_wave_cross_section(deltas, k)` evaluate the two sums. Compare the one-dimensional problem of the quantum mechanics book, §6.2–§6.3: there a reflection amplitude and a transmission amplitude described scattering, constrained by `R + T = 1`. Here an infinite set of phases describes it, each automatically consistent with probability conservation because `|S_l| = 1`.

The phase shift is fixed by integrating the radial equation for `u_l = rR_l`,

    u_l″ = [l(l+1)/r² + 2mV/ħ² − k²] u_l,      u_l(0) = 0,

outwards from the origin and matching to `cos δ j_l − sin δ y_l` beyond the potential (the quantum mechanics book, §9.3.1–§9.3.2, for the radial equation and the centrifugal term).

**Example 6.15** (Square well: Numerov against the closed forms). For the attractive well `V = −ħ²K₀²/(2m)` inside `R`, the s-wave solution inside is `sin(k′r)` with `k′² = k² + K₀²`. Matching the logarithmic derivative `k′cot(k′R) = k cot(kR + δ₀)` at `R` gives

    tan(kR + δ₀) = (k/k′) tan(k′R),

which the course function `square_well_phase_shift` evaluates. For `l = 1` the inside solution is `j₁(k′r)` and the matching uses `j₁`, `y₁` and their derivatives (Exercise 6.16). The program compares both with `radial_phase_shifts` at `K₀R = kR = 1`:

```text
--- Example 6.15: Square well: Numerov against the closed forms
square well K0 R = 1, kR = 1, Numerov h = 0.002: delta_0 = 0.3511300, delta_1 = 0.0218660
  closed forms: delta_0 = 0.3511299  (tan(kR + delta) = (k/k') tan k'R),  delta_1 = 0.0218659
  delta_2 = 5.977e-04, delta_3 = 9.460e-06
```

The agreement is to about `10⁻⁷`. Both phase shifts are positive, as expected for an attraction too weak to bind, and they fall steeply with `l`: at `kR = 1` only the s and p waves reach the well, while `δ₃` is already `10⁻⁵`.

#### Numerov on the Radial Equation

`radial_phase_shifts(potential, k, l_max)` integrates the radial equation for all `l` at once with Numerov's method, the fourth-order three-term recursion of the computational-physics book, §11.3. For `u″ = w(r)u` on a grid of spacing `h` it reads

    (1 − h²w_{n+1}/12) u_{n+1} = 2(1 + 5h²w_n/12) u_n − (1 − h²w_{n−1}/12) u_{n−1}.

The integration starts from the regular solution `u ≈ r^{l+1}`, rescales every 64 steps any column that has grown above 1, so that the steep large-`l` solutions under the centrifugal barrier cannot overflow, and stores `u` at a radius `r₁` forty steps before the end `r₂ = r_max`. Beyond the potential `u = r[j_l(kr) cos δ − y_l(kr) sin δ]` up to a constant, so the ratio `ρ = u(r₂)/u(r₁)` fixes `tan δ`:

```python
r1, r2 = r[i1], r[n_points]
rho = u_curr / u_match
j1, j2 = special.spherical_jn(ls, k * r1), special.spherical_jn(ls, k * r2)
y1, y2 = special.spherical_yn(ls, k * r1), special.spherical_yn(ls, k * r2)
tan_delta = (r2 * j2 - rho * r1 * j1) / (r2 * y2 - rho * r1 * y1)
return np.arctan(tan_delta)
```

Matching to the exact free solutions at two points, instead of to a value and a derivative, avoids a numerical derivative and works for every `l`. The arctangent returns `δ_l` only modulo `π`, in `(−π/2, π/2]`. Since `e^{iδ} sin δ` is unchanged by `δ → δ + π`, the cross sections do not care, but Levinson's theorem in Section 6.3.3 does.

**Example 6.16** (How fast Numerov converges). Numerov's method is fourth order for smooth `w`. The square well has a step at `R`, and the program measures what that costs, using the closed form of Example 6.15 as reference:

```text
--- Example 6.16: How fast Numerov converges
square well K0 R = 1, kR = 1: error of delta_0 against the closed form (r_max = 20)
      h        error          ratio
  0.0080   1.279e-06
  0.0040   4.434e-07      2.89
  0.0020   1.266e-07      3.50
  0.0010   3.230e-08      3.92
Yukawa g = -1 (no step): h = 0.008 -> 0.004 cuts the error 7.8x
```

Halving `h` cuts the error by a factor approaching 4: the step degrades the method to second order, even with the potential set to its average value on the grid node at `R`. A smooth potential does better. For the Yukawa potential the error falls by 7.8 per halving, between the fourth-order 16 and the second-order 4, because of the `1/r` singularity at the origin. The default `h = 0.002` keeps phase shifts good to about `10⁻⁷` in both cases, well beyond what the chapter's figures need.

#### Exercises

**Exercise 6.15.** How many partial waves must Rayleigh's series keep at `kr = 5` for an error below `10⁻⁴`? State a rule for general `kr`.

<details><summary>Answer</summary>

Example 6.14 shows `|error| = 0.21` with `l ≤ 5` and `1.9 × 10⁻⁵` with `l ≤ 12`, so about 12 terms. The rule is `l_max ≈ kr + C(kr)^{1/3}` plus a few, because `j_l(x)` turns from oscillating to decaying across a transition zone of width `∝ l^{1/3}` around `l ≈ x`. The course's hard-sphere sums use `l ≤ ka + 3(ka)^{1/3} + 15` for this reason.

</details>

**Exercise 6.16.** Derive the p-wave matching condition for the square well: with `β = k′R j₁′(k′R)/j₁(k′R)` the logarithmic derivative inside, show that

    tan δ₁ = [kR j₁′(kR) − β j₁(kR)] / [kR y₁′(kR) − β y₁(kR)].

<details><summary>Answer</summary>

Inside, `R₁ ∝ j₁(k′r)`; outside, `R₁ ∝ j₁(kr) − tan δ₁ y₁(kr)`. Continuity of `R₁` and `R₁′` at `R` is equivalent to continuity of `rR₁′/R₁`. Equate `β` with `kR[j₁′ − tan δ₁ y₁′]/[j₁ − tan δ₁ y₁]` (all at `kR`) and solve the linear equation for `tan δ₁`. The program uses this form (multiplied through by `k′/k`) for the closed-form `δ₁` of Example 6.15 and for Exercise 6.23.

</details>

**Exercise 6.17.** Predict the signs of `δ₀` and `δ₁` for a repulsive Yukawa potential `g = +0.1` at `k = μ = 1`, and compare with `radial_phase_shifts`.

<details><summary>Answer</summary>

A repulsive potential slows the particle and pushes the wave out, so all phase shifts are negative. To first order they are the negatives of the attractive Born values of Example 6.19, `−0.080472` and `−0.020708`. The solver gives `δ₀ = −0.077659` and `δ₁ = −0.020416`, slightly smaller in size, while the attractive values (0.083418, 0.021010) are slightly larger: the second-order correction has the same sign for both, as expected from a term in `g²`.

</details>

### 6.3.2 Unitarity and the Optical Theorem

The phase-shift form has probability conservation built in. Two consequences follow: an upper bound on how much each partial wave can scatter, and a relation between the forward amplitude and the total cross section.

#### The Unitarity Bound and the Impact Parameter

Since `sin²δ_l ≤ 1`, each partial wave contributes at most

    σ_l ≤ 4π(2l+1)/k².

This is the **unitarity bound**, named after the unitarity of the S-matrix, here `|S_l| = 1`. It is reached when `δ_l = π/2`, a *resonance* in that partial wave. Compare it with the ring of the archery target: the ring of partial wave `l` has area `π(2l+1)/k²`, and the bound is four times that. A partial wave can scatter more than the area it geometrically occupies, because scattering is interference, and the scattered wave from a ring can be twice as large as the incident wave in that ring (`|S_l − 1| ≤ 2`), carrying four times the flux. At low energy this factor of 4 is exactly what makes the hard sphere's cross section `4πa²` (Sub chapter 6.4).

**Example 6.17** (Partial waves of the Yukawa potential). The program lists the phase shifts at `k = μ = 1` and the partial cross sections, with the unitarity bound beside them:

```text
--- Example 6.17: Partial waves of the Yukawa potential
k = mu = 1: phase shifts and partial cross sections sigma_l = (4 pi/k^2)(2l+1) sin^2 delta_l
   l    g = -0.1: delta_l   sigma_l       g = -1: delta_l   sigma_l     bound 4 pi (2l+1)
   0     0.083418     0.087242         1.092446      9.903683     12.5664
   1     0.021010     0.016639         0.243026      2.183081     37.6991
   2     0.006394     0.002569         0.067587      0.286577     62.8319
   3     0.002091     0.000385         0.021375      0.040184     87.9646
   4     0.000710     0.000057         0.007165      0.005806     113.0973
   5     0.000247     0.000008         0.002477      0.000848     138.2301
  sum over l <= 25: 0.106901 (g = -0.1), 12.420324 (g = -1)
```

The phase shifts fall by a factor of about 3 per unit of `l`, because the Yukawa potential decays exponentially and higher waves reach it only through their `(kr)^l` tails. At `g = −1` the s wave has `δ₀ = 1.09`, close to the resonant `π/2`, and uses 79% of its unitarity bound. It carries 80% of the total cross section. The sum over `l ≤ 25` is converged to all printed digits.

#### The Optical Theorem

At `θ = 0` every `P_l = 1`, so

    Im f(0) = (1/k) Σ (2l+1) sin²δ_l = kσ/(4π).

This is the **optical theorem**: the imaginary part of the forward amplitude fixes the total cross section. It holds for any potential, not only central ones (Exercise 6.20), because it expresses conservation of probability. The flux the target removes from the beam must show up somewhere, and the only place the beam "knows" about it is in the forward direction, where the scattered wave `f(0)e^{ikr}/r` interferes with the incident `e^{ikz}`. Behind an obstacle the two cancel partially, producing a shadow, and the missing flux in the shadow equals the flux scattered into all directions.

An analogy: a boat anchored in a stream leaves a calm wake behind it. Measuring how much the wake is calmed tells you how much the boat disturbs the stream as a whole, without looking anywhere else. In optics the same theorem relates the extinction of a beam passing through a medium to the imaginary part of the forward scattering amplitude, that is, to the absorptive part of the refractive index.

**Example 6.18** (The optical theorem). For the Yukawa amplitudes of Example 6.17, the program compares `integrated_cross_section`, which integrates `|f|²` over angles with Gauss–Legendre quadrature in `cos θ`, with `(4π/k) Im f(0)`, and adds the Born cross section:

```text
--- Example 6.18: The optical theorem
     g     sigma = int |f|^2 dOmega   (4 pi/k) Im f(0)   Born sigma 16 pi g^2/(mu^2(mu^2 + 4k^2))
   -0.1      0.106901               0.106901           0.100531
   -1.0      12.420324               12.420324           10.053096
```

The two exact columns agree to round-off, at weak and strong coupling alike: two entirely different computations (an integral over all angles, a single forward value) give one number. Born's total is 6% low at `g = −0.1` and 19% low at `g = −1`, and the Born amplitude itself cannot satisfy the theorem at all, as the next topic shows.

#### Born Phase Shifts

The Born approximation also has a partial-wave form. Expand both plane waves in `⟨k′|V|k⟩` with Rayleigh's formula. The angular integrals project onto single partial waves and give

    f_B = (1/k) Σ (2l+1) δ_l^B P_l(cos θ),      δ_l^B = −(2mk/ħ²) ∫₀^∞ V(r) j_l(kr)² r² dr.

Comparing with the exact series shows what Born does: it replaces `e^{iδ_l} sin δ_l` by `δ_l`, the first term of its expansion in small `δ`. Since `e^{iδ} sin δ = δ + iδ² + O(δ³)`, the Born amplitude is *real* for a real potential, and it misses the `iδ²` that carries `Im f(0)`. Born is first order in `V`, while the cross section is second order, so the optical theorem can only balance at second order: the second Born term supplies the missing imaginary part (Exercise 6.18).

**Example 6.19** (Born phase shifts). For the Yukawa potential the radial integral has a closed form in terms of the Legendre functions of the second kind, `∫₀^∞ e^{−μr} j_l(kr)² r dr = Q_l(1 + μ²/(2k²))/(2k²)`, so `δ_l^B = −(mg/ħ²k) Q_l(1 + μ²/(2k²))`. The program computes `Q_l` from Neumann's integral `Q_l(z) = ½∫P_l(t)/(z − t)dt`, compares with direct quadrature, and resums the Born phase shifts into `f_B`:

```text
--- Example 6.19: Born phase shifts
g = -0.1, k = mu = 1: delta_l^B = -(2mk/hbar^2) int V j_l^2 r^2 dr = -(m g/(hbar^2 k)) Q_l(1 + mu^2/2k^2)
   l    exact delta_l   Born (quadrature)   Born (Q_l)
   0    0.083418       0.080472            0.080472
   1    0.021010       0.020708            0.020708
   2    0.006394       0.006357            0.006357
   3    0.002091       0.002087            0.002087
  (1/k) sum (2l+1) delta_l^B P_l(cos theta) at theta = 0, 1, pi: 0.200000, 0.104199, 0.040000  (closed f_B: 0.200000, 0.104199, 0.040000)
```

For the s wave, `Q₀(3/2) = ½ ln 5`, so `δ₀^B = (|g|/2) ln 5 = 0.0805`, 3.5% below the exact 0.0834. For higher `l` Born is better: 1.4% at `l = 1`, 0.2% at `l = 3`. High partial waves feel only the weak tail of the potential, where first-order perturbation theory is excellent. The resummed Born phase shifts reproduce `−2mg/(ħ²(μ² + q²))` at three angles, confirming that the two forms of the Born amplitude are one.

#### Exercises

**Exercise 6.18.** Show that the Born amplitude of any real potential is real, so that the optical theorem fails at first order. With exact phase shifts, compare `Im f(0)` with `kσ_B/(4π)` for the Yukawa potential at `k = μ = 1` and `g = −0.1`, `−0.01`.

<details><summary>Answer</summary>

`f_B(q) = −(2m/ħ²q)∫rV sin(qr) dr` is real when `V` is, while `kσ/(4π)` is positive and of order `V²`. The order-`V²` part of `Im f(0)` comes from the second Born term, `−(m/2πħ²)(2π)³⟨k|VG₀⁺V|k⟩`. Write `G₀⁺ = P(E − H₀)⁻¹ − iπδ(E − H₀)`. The principal part gives a real contribution; the delta function puts the intermediate plane waves on the energy shell, and its contribution to `Im f(0)` is `k/(4π)` times `∫|f_B|²dΩ`, that is, exactly `kσ_B/(4π)`. The exact ratio `Im f(0)/(kσ_B/4π)` is **1.0634** at `g = −0.1` and **1.0063** at `g = −0.01`: the deviation shrinks tenfold when `g` does, so the correction is of order `g`, as a third-order term in `V` relative to a second-order one must be.

</details>

**Exercise 6.19.** What is the largest s-wave cross section possible at `k = 1` (`ħ = m = 1`)? How close does the `g = −1` Yukawa potential come?

<details><summary>Answer</summary>

`σ₀ ≤ 4π/k² = 12.5664`, reached at `δ₀ = π/2`. The `g = −1` potential has `δ₀ = 1.0924` and `σ₀ = 4π sin²(1.0924) = 9.9037`, 79% of the bound. As `k → 0` the bound `4π/k²` grows without limit, and a potential with a bound state very close to zero energy can approach it: that is the regime of the large scattering lengths of Section 6.3.3.

</details>

**Exercise 6.20.** Prove the optical theorem without partial waves. Use the current of `ψ = e^{ikz} + f e^{ikr}/r` through a large sphere and require that the net outward flux vanish.

<details><summary>Answer</summary>

The net flux is the sum of three terms: the incident wave alone (zero net flux through a closed surface), the scattered wave alone (`(ħk/m)σ`, outwards), and the cross terms. The cross terms contain `e^{ikr(1 − cos θ)}`. Integrated over `cos θ` at large `r`, everything except the forward endpoint `θ = 0` leaves terms that oscillate like `e^{2ikr}` and average to zero, and the forward region gives, by an integration by parts in `cos θ`, `−(ħ/m)(4π) Im f(0)`. Conservation of probability requires the sum to vanish: `(ħk/m)σ = (4πħ/m) Im f(0)`, which is the theorem. The forward interference term is the shadow.

</details>

### 6.3.3 Low Energy and the Scattering Length

At low energy the partial-wave series collapses to its first term, and the whole interaction is summarized by one length. This simplicity is why slow neutrons, cold atoms and nucleon pairs can all be described without knowing the details of their forces.

#### The Threshold Law

At small `k`, the free `j_l(kr) ≈ (kr)^l/(2l+1)!!` is tiny inside the potential for `l ≥ 1`. The centrifugal barrier keeps slow particles with angular momentum away from the target, as a skater with outstretched arms cannot pass close to a post (the quantum mechanics book, §9.3.2). The Born integral gives the scaling at once: `δ_l^B ∝ k ∫V j_l² r² dr ∝ k · k^{2l}`. The exact statement, for any potential that falls faster than every power, is the **threshold law**

    δ_l ∝ k^{2l+1},      k → 0.

The s wave dominates, `σ_l ∝ k^{4l}`, and the low-energy cross section is isotropic.

**Example 6.20** (The threshold law). For the square well with `K₀R = 1` the program follows `δ₀/(kR)` and `δ₁/(kR)³` towards `k = 0` using the closed-form matching of Example 6.15 and Exercise 6.16. Expanding that matching at small `k` (with `j₁ ≈ x/3` and `y₁ ≈ −1/x²`) gives the p-wave limit `(1 − x cot x)/x² − 1/3` at `x = K₀R`:

```text
--- Example 6.20: The threshold law
square well K0 R = 1 (closed-form matching): delta_0/k and delta_1/k^3 as k -> 0
      kR       delta_0/(kR)     delta_1/(kR)^3
     0.4     0.509991        0.024152
     0.2     0.544714        0.024469
     0.1     0.554176        0.024548
    0.01     0.557375        0.024574
  limits: -a/R = 0.557408;  (1 - x cot x)/x^2 - 1/3 at x = K0 R = 1: 0.024574
```

Both ratios settle to constants, the s wave like `−ka` with `a = −0.5574R` and the p wave like `0.0246(kR)³`. At `kR = 0.01` the p-wave phase is `2.5 × 10⁻⁸` while the s-wave phase is `0.0056`, so the cross section is pure s wave.

#### The Scattering Length

Write the s-wave limit as

    δ₀ → −ka,      f → −a,      σ → 4πa².

This defines the **scattering length** `a`. It has a geometric meaning. At zero energy the radial equation outside the potential is `u″ = 0`, so `u = c(r − a)`: the scattering length is where the straight-line continuation of the outer wave function crosses zero. For a hard sphere of radius `R` the wave function vanishes at `R`, and `a = R`. A repulsive potential pushes the wave out and gives `a > 0`. A weak attraction pulls the wave in, so the line crosses zero at negative `r`, and `a < 0`. Matching the square-well condition `tan(kR + δ₀) = (k/k′)tan(k′R)` as `k → 0`, with `k′ → K₀`, gives `kR + δ₀ ≈ (k/K₀)tan(K₀R)` and

    a = R[1 − tan(K₀R)/(K₀R)],

the course function `square_well_scattering_length`. The Born value, from Exercise 6.9, is `a_B = (2m/ħ²)∫Vr²dr = −K₀²R³/3`.

**Example 6.21** (Scattering lengths: exact, numerical and Born). The program compares the closed form with `−tan(δ₀)/k` from the Numerov solver at `kR = 0.001` and with Born:

```text
--- Example 6.21: Scattering lengths: exact, numerical and Born
square-well scattering length a/R: closed form, -tan(delta_0)/k at kR = 0.001, Born -K0^2 R^2/3
  K0 R = 0.1:  -0.003347   -0.003347   -0.003333
  K0 R = 1.0:  -0.557408   -0.557408   -0.333333
  K0 R = 1.5:  -8.400947   -8.400924   -0.750000
  Born at threshold K0 R = pi/2: -pi^2/12 = -0.822467
```

The solver agrees with the closed form to `3 × 10⁻⁶` relative (the residual at `K₀R = 1.5` is the `k`-dependence of `δ₀` at `kR = 0.001`). Born is excellent for the shallow well, 40% off at `K₀R = 1`, and absurd at `K₀R = 1.5`, where the exact `a = −8.40R` is eleven times Born's `−0.75R`. At `K₀R = π/2` the exact length diverges, `tan(K₀R) → ∞`, while Born's stays at `−π²R/12`. This is the low-energy face of the failure seen in Example 6.13: near a bound-state threshold the interaction is strong in a way no perturbation series can capture.

#### Bound States at Threshold and Levinson's Theorem

At `K₀R = π/2` the well acquires its first s bound state, at zero energy. The inside solution `sin(K₀r)` then reaches `r = R` with zero slope, the outer solution is flat, and `a = ∞`. Just past the threshold `a` is large and positive, and the shallow bound state has

    E_b ≈ −ħ²/(2ma²).

The reason is the same straight line. The bound state outside the well is `e^{−κr} ≈ 1 − κr` for `κr ≪ 1`, which crosses zero at `r = 1/κ`. The zero-energy scattering solution crosses zero at `a`. When the bound state is shallow the two are nearly the same function, so `κ ≈ 1/a`. A large scattering length is the signature of a bound state (for `a > 0`) or of a state that just fails to bind, a *virtual state* (for `a < 0`). The physics is universal: it does not depend on the shape of the potential, only on `a`.

Following `δ₀(k)` continuously, instead of modulo `π`, reveals a second theorem. As `k → ∞` every phase shift tends to zero, because a fast particle hardly notices the potential. **Levinson's theorem** states that

    δ₀(0) − δ₀(∞) = n_b π,

where `n_b` is the number of s-wave bound states (barring a bound state exactly at zero energy). Each bound state "uses up" one node of the low-energy scattering wave function: an attractive well pulls one more half wavelength inside the well for every state it binds.

**Example 6.22** (Levinson's theorem). The program evaluates the square-well phase in the continuous form `kR + δ₀ = arg(k′cos k′R + ik sin k′R)`, unwraps it from `kR = 200` down to `kR = 0.001`, and compares with the number of bound states, `K₀R > (2n − 1)π/2`:

```text
--- Example 6.22: Levinson's theorem
square well: delta_0 followed continuously from kR = 200 down to kR = 0.001 (closed form)
   K0 R    bound s states   delta_0(200)   delta_0(0.001)   delta_0(0.001)/pi
  1.0000        0            0.0025         0.000557        0.0002
  1.6000        1            0.0064         3.119201        0.9929
  3.0000        1            0.0225         3.140545        0.9997
  4.4934        1            0.0506         3.141593        1.0000
  5.0000        2            0.0626         6.281509        1.9995
```

At `K₀R = 1.6`, just past the first threshold, the phase at `kR = 0.001` is `π − arctan(ka) = 3.1192` with `a = 22.4R`: it still has a small way to go to reach `π` at `k = 0`. At `K₀R = 4.4934`, the depth where `a = 0` (Exercise 6.23), the phase sits at `π` to seven digits: the s wave is transparent, yet the phase remembers the bound state. The module's `δ₀`, reduced to `(−π/2, π/2]`, agrees with all of these modulo `π`, which is all a cross section can see.

#### The Deuteron and the Effective Range

The neutron and proton with parallel spins (the triplet state, total spin 1) bind into the deuteron, with `B = 2.224566` MeV. The triplet scattering length is measured as `a_t = 5.42` fm. If the bound state were exactly at the universal limit, `1/κ` would equal `a_t`. The next term of the low-energy expansion corrects it. Bethe (1949) showed that

    k cot δ₀ = −1/a + r_e k²/2 + O(k⁴),

where the **effective range** `r_e` is of the order of the range of the force. A bound state is a pole of the amplitude at `k = iκ`, where `cot δ₀ = i`, which gives `−κ = −1/a − r_eκ²/2`, or

    1/a = κ − r_e κ²/2.

**Example 6.23** (The deuteron and the effective range). With the reduced mass of Example 6.3 and the triplet effective range `r_e = 1.75` fm, the program predicts `a_t` from the binding energy. It then checks the effective-range relation on the `K₀R = 1.6` square well, where `r_e` can be extracted both from the bound state and from `k cot δ₀` at two small `k`:

```text
--- Example 6.23: The deuteron and the effective range
deuteron: B = 2.224566 MeV, reduced mass 469.459 MeV: kappa = sqrt(2 mu B)/hbar c = 0.23161 fm^-1
  1/kappa = 4.318 fm against a_t = 5.42 fm
  with r_e = 1.75 fm: 1/a = kappa - r_e kappa^2/2 gives a = 5.415 fm
square well K0 R = 1.6: r_e from the bound state 0.9818 R, from k cot delta_0 0.9819 R
```

The deuteron is not shallow enough for the universal formula: `1/κ = 4.32` fm misses `a_t` by 20%. With the effective range the prediction is `5.415` fm, within `0.1%` of experiment. The deuteron's size, its binding energy and low-energy neutron–proton scattering in the triplet state are one piece of physics, described by two numbers. For the square well the two routes to `r_e` agree to `10⁻⁴`, and `r_e ≈ R`, the width of the well.

#### Exercises

**Exercise 6.21.** Find the scattering length of the square well with `K₀R = 1.6`. Find the exact bound-state energy and compare with `−ħ²/(2ma²)`.

<details><summary>Answer</summary>

`tan 1.6 = −34.23`, so `a = R(1 + 34.23/1.6) = 22.395R`. The bound state solves `K cot(KR) = −κ` with `K² = K₀² − κ²` (the s-wave bound-state condition: the inside `sin(Kr)` matches `e^{−κr}`). Its root is `κR = 0.04568`, against `R/a = 0.04465`. So `E_b = −κ²/2 = −1.0432 × 10⁻³ ħ²/(mR²)`, against `−1/(2a²) = −9.969 × 10⁻⁴`. The 2% offset in `κ` is the effective-range correction `κ ≈ 1/a + r_eκ²/2` with `r_e = 0.982R` (Example 6.23).

</details>

**Exercise 6.22.** The neutron–proton scattering lengths are `a_t = 5.42` fm (triplet) and `a_s = −23.7` fm (singlet). Find the low-energy cross section for unpolarized neutrons on unpolarized protons.

<details><summary>Answer</summary>

Two spin-½ particles combine to total spin 1 (three states) or 0 (one state), as Chapter 3 shows. An unpolarized beam on an unpolarized target is the maximally mixed two-spin state of Chapter 1, a uniform deck of four cards, so the triplet is drawn with probability ¾ and the singlet with ¼. The nuclear force is spin dependent but conserves the total spin, so the cross sections add with these weights:

    σ = 4π(¾a_t² + ¼a_s²) = π(3a_t² + a_s²) = 20.4 b.

The triplet part is only 2.77 b; the singlet contributes 17.65 b. The large negative `a_s` signals a singlet state that just fails to bind (a virtual state), and it dominates low-energy n–p scattering. Measured cross sections for slow neutrons on hydrogen confirm the 20.4 b, which is how the large singlet length was first recognized: a spin-independent force fitted to the deuteron would predict only a few barns, and no bound singlet state exists to measure.

</details>

**Exercise 6.23.** Find the shallowest attractive square well deeper than the first bound-state threshold that has zero scattering length. What is `σ` as `k → 0`? Explain the result with Levinson's theorem.

<details><summary>Answer</summary>

`a = 0` requires `tan(K₀R) = K₀R`. The first nonzero root is **K₀R = 4.4934** (the number of Example 6.8), between the thresholds `π/2` and `3π/2`, so the well holds one s bound state. At `k → 0` the s wave is transparent: `δ₀ → π`, and the Numerov solver at `kR = 0.001` gives `|a| = 1.4 × 10⁻⁵R`. The cross section comes from the next terms. At `kR = 0.001` the closed-form matching gives `δ₀ = π + 1.667 × 10⁻¹⁰` and `δ₁ = −3.333 × 10⁻¹⁰`, that is, `δ₀ − π ≈ (kR)³/6` and `δ₁ ≈ −(kR)³/3` (the p-wave limit of Example 6.20, `(1 − x cot x)/x² − 1/3`, is `−1/3` when `tan x = x`). Both waves give cross sections `∝ k⁴`, and the p wave carries `3(1/3)²/[(1/6)² + 3(1/3)²] = 12/13 = 0.923` of the total. The cross section vanishes as `k → 0`: the well is invisible to very slow particles. Levinson's theorem puts `δ₀(0)` at `π`, not 0, so the transparency is not the absence of an interaction but a phase of exactly one half-wavelength. The same mechanism lets slow electrons cross argon almost freely, the Ramsauer–Townsend effect, whose one-dimensional cousin is the transmission resonance of the quantum mechanics book, §6.3.2.

</details>
