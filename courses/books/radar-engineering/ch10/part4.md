
## 10.4 Adaptive Beamforming

A fixed taper lowers all sidelobes a little without knowing where the trouble is. A jammer, a transmitter that floods the radar's band with noise from one direction, is often far stronger than any taper can suppress. An array that measures the interference it receives can put a deep null on the jammer and leave the rest of the pattern almost untouched.

### 10.4.1 A Jammer in the Sidelobes

The interference is described by its covariance across the elements.

#### The Interference Covariance

At one instant the array delivers a *snapshot*, the vector `x` of its `N` element signals. With a target of amplitude `s` in the look direction, a jammer of amplitude `j` from `θ_J`, and receiver noise,

    x = s a + j v + n,     a = a(θ₀),   v = a(θ_J).

The jammer is noise-like, with power `E|j|² = Jσ²`, where `J` is its *jammer-to-noise ratio* (JNR) per element; the noise components are independent with power `σ²`. The *interference-plus-noise covariance* is

    R = E[(jv + n)(jv + n)ᴴ] = σ² I + J σ² v vᴴ,

with `ᴴ` the conjugate transpose; the cross terms vanish because jammer and noise are independent. Noise puts equal power on the diagonal; the jammer adds a rank-one matrix carrying its plane-wave phases. The module builds `R` in `interference_covariance(n, d_over_lambda, jammer_angles, jnr_db, noise_power)`, one such term per jammer.

Since `vᴴv = N`, `Rv = σ²(1 + JN) v`: the jammer's steering vector is an eigenvector with the large eigenvalue `σ²(1 + JN)`, and every vector orthogonal to `v` is an eigenvector with eigenvalue `σ²`. The interference occupies one direction of the `N`-dimensional snapshot space; the rest holds only noise. An adaptive array exploits exactly this.

**Example 10.23** (The covariance of a jammer). The 16-element half-wavelength array, a jammer at 20° with a JNR of 40 dB per element, unit noise:

```text
--- Example 10.23: The covariance of a jammer
jammer at 20 deg, JNR 40 dB per element (J = 10000), unit noise per element:
  eigenvalues of R: largest 160001.0 = 1 + J N, the other 15 equal 1.000000 .. 1.000000
  condition number 160001 (52.04 dB); trace 160016
```

One eigenvalue is the jammer power `10⁴` times the array gain 16, plus the noise; fifteen are exactly 1, and the program confirms that `a(20°)` is the top eigenvector. The condition number of 160,001 means, as the computational-physics book, §2.2.1, explains, that relative errors in solving `Rw = a` can be amplified up to that factor: about five of sixteen digits are at risk. That is far from trouble, and it is why the module solves the system by Cholesky factorization rather than forming an inverse.

#### Uniform Weights against the Jammer

The conventional beam `w = a/N` passes the target with unit gain, reduces the noise to `σ²/N`, and passes the jammer through its sidelobe with power `Jσ²|AF(θ_J)|²`:

    SINR = P_s / (σ²/N + J σ² |AF(θ_J)|²).

**Example 10.24** (Uniform weights against the jammer). Unit signal power and unit noise per element:

```text
--- Example 10.24: Uniform weights against the jammer
response of the broadside beam at 20 deg: -20.91 dB
output: signal 1, noise 1/N = 0.0625, jammer J AF^2 = 81.049
SINR -19.09 dB (without the jammer 12.04 dB)
```

The jammer leaks through with 81 times the signal power, and the SINR collapses from 12.04 dB to −19.09 dB, a 31 dB loss that no detection threshold can absorb. A taper cannot fix this; a deep null in one direction can.

#### Exercises

**Exercise 10.19.** Show that any `u` with `vᴴu = 0` is an eigenvector of `R = σ²I + Jσ² vvᴴ` with eigenvalue `σ²`. What does this mean for a target whose steering vector is orthogonal to the jammer's?

<details><summary>Answer</summary>

`Ru = σ²u + Jσ² v(vᴴu) = σ²u`. Such a target lives in the noise-only subspace and the jammer does not affect it: the optimum SINR is the full `NP_s/σ²`. For a uniform half-wavelength array `aᴴv = N AF(θ_J)`, so `a ⊥ v` means the jammer sits on a null of the beam steered to the target.

</details>

**Exercise 10.20.** Place the 40 dB jammer on the second null of the broadside beam, `sin θ_J = 1/4`. What SINR do uniform weights reach? Why is this no practical defence?

<details><summary>Answer</summary>

At 14.478° the uniform array factor is zero, so the SINR is the jammer-free `10 log₁₀ 16 = 12.0412 dB`. But the null is a mathematical point: a jammer half a degree away, or an element error of a fraction of a dB, lets tens of dB of jammer power through. The null must be placed on the jammer deliberately and kept there, which is what adaptive weights do.

</details>

### 10.4.2 The MVDR Beamformer

The best weights keep the target and reject everything else. "Everything else" is measured by the output power of interference and noise, and "keep the target" is a constraint.

#### Minimum Variance, Distortionless Response

Minimize the interference-plus-noise output power `wᴴRw` subject to `wᴴa = 1`, unit gain toward the look direction (*distortionless*). With a Lagrange multiplier `μ`, minimize

    L(w) = wᴴRw − μ(wᴴa − 1) − μ*(aᴴw − 1).

Treating `w` and `w*` as independent, the derivative with respect to `w*` is `Rw − μa`; setting it to zero gives `w = μR⁻¹a`. The constraint becomes `μ* aᴴR⁻¹a = 1`, and since `R` is Hermitian positive definite, `aᴴR⁻¹a` is real and positive, so `μ = 1/(aᴴR⁻¹a)`. This is the *minimum-variance distortionless response* (MVDR) beamformer of Capon (1969):

    w = R⁻¹a / (aᴴR⁻¹a),     SINR = P_s aᴴR⁻¹a.

The SINR follows because the output interference-plus-noise power is `wᴴRw = 1/(aᴴR⁻¹a)` while the signal passes with power `P_s`. No weights do better (Exercise 10.22): the matrix `R^{−1/2}` *whitens* the interference, and in the whitened space the best weights are the matched filter of [Chapter 5](05-matched-filter.md#51-the-optimum-linear-filter). MVDR is the matched filter for coloured noise: like following a voice in a noisy room by first turning away from the loud corner.

The module's implementation is two lines:

```python
def mvdr_weights(cov, steering):
    ra = linalg.solve(cov, steering, assume_a="pos")
    return ra / np.vdot(steering, ra)
```

`assume_a="pos"` selects a Cholesky solver, and `np.vdot` conjugates its first argument, so the denominator is `aᴴR⁻¹a`.

**Example 10.25** (MVDR weights null the jammer). The scenario of Example 10.24 with MVDR weights:

```text
--- Example 10.25: MVDR weights null the jammer
w^H a = 1.000000000000 +1.3e-18 i (distortionless)
response at 20 deg: -124.92 dB
SINR 12.0059 dB (no jammer: 10 log10 N = 12.0412 dB); cost 0.0353 dB
improvement over uniform weights: 31.10 dB
```

The constraint holds to rounding. The response toward the jammer is −124.92 dB, a null more than 100 dB below the sidelobe it replaced, and the SINR is only 0.035 dB below the jammer-free array gain: 31.1 dB recovered. The program checks the weights against an explicit inverse, the SINR against the closed form below, and optimality directly: 200 random perturbations that keep `wᴴa = 1` all raise the output power.

#### Why the Null Forms: Sherman–Morrison

The *Sherman–Morrison formula*, `(A + uvᴴ)⁻¹ = A⁻¹ − A⁻¹uvᴴA⁻¹/(1 + vᴴA⁻¹u)`, inverts a rank-one update. With `A = σ²I`, the update `Jσ²vvᴴ` and `vᴴv = N`,

    R⁻¹ = (1/σ²) [I − J vvᴴ / (1 + JN)],

so the optimal SINR is

    SINR = (P_s/σ²) [N − J |aᴴv|² / (1 + JN)].

For a sidelobe jammer `|aᴴv|² = N²|AF(θ_J)|²` and the bracket is about `N(1 − |AF|²)`: the cost is the sidelobe level as a fraction of the array gain, and the jammer's power has dropped out. A −20.91 dB sidelobe (`|AF|² = 0.0081`) costs under 0.04 dB, whatever the jammer's strength.

Since `v` is an eigenvector, `R⁻¹v = v/(σ²(1 + JN))`, and the response toward the jammer is

    wᴴv = aᴴv / (σ²(1 + JN) aᴴR⁻¹a) ≈ AF(θ_J) / (1 + JN),

using `aᴴR⁻¹a ≈ N/σ²`. The null is the original sidelobe divided by `1 + JN`: the stronger the jammer, the deeper the null, in exact proportion. Read `R⁻¹` aloud and the mechanism appears: the identity is the conventional beam, and the rank-one term subtracts a beam aimed at the jammer, scaled by the jammer's measured power.

**Example 10.26** (Sherman-Morrison and the null depth). The closed-form inverse against NumPy's, the numerical null against the closed form, and the approximation "sidelobe over `1 + JN`":

```text
--- Example 10.26: Sherman-Morrison and the null depth
max |(I - J v v^H/(1 + J N)) - inv(R)| = 5.9e-12
null depth: numerical -124.92 dB, closed form -124.92 dB
  sidelobe / (1 + J N): -20.91 - 104.08 = -124.99 dB
```

The inverse agrees to `6 × 10⁻¹²`, consistent with the condition number of Example 10.23 times the rounding unit, and the null matches its closed form to `10⁻⁶` dB. The approximation is 0.07 dB deeper than the exact value; the difference is the factor `σ² aᴴR⁻¹a/N`, the 0.035 dB SINR cost entering an amplitude, so counted twice.

#### Null Depth, Jammer Power and the Mainlobe Jammer

Two limits test the formulas. As the jammer strengthens, the null should deepen and the SINR stay put. As it moves into the main beam, no null can reject it without rejecting the target: at `θ_J = θ₀` the formula gives `SINR = N/(1 + JN)`, and the array can only lower its own gain.

**Example 10.27** (Null depth, jammer power and a mainlobe jammer). The JNR of the 20° jammer is varied, then a 40 dB jammer moves toward broadside; every SINR is checked against Sherman–Morrison:

```text
--- Example 10.27: Null depth, jammer power and a mainlobe jammer
  JNR     null at 20 deg    residual jammer power   SINR
  20 dB     -84.93 dB         -64.93 dB          12.0059 dB
  40 dB    -124.92 dB         -84.92 dB          12.0059 dB
  60 dB    -164.92 dB        -104.92 dB          12.0059 dB
  jammer angle   uniform response   MVDR SINR
   20.0 deg       -20.91 dB           12.01 dB
   10.0 deg       -13.23 dB           11.83 dB
    5.0 deg        -8.57 dB           11.39 dB
    3.0 deg        -2.66 dB            8.65 dB
    1.0 deg        -0.28 dB           -0.02 dB
    0.5 deg        -0.07 dB           -5.95 dB
  jammer exactly in the look direction: SINR N/(1 + J N) = -40.00 dB
```

Each 20 dB of jammer power deepens the null by 40 dB, since its amplitude scales as `1/J`, so the residual jammer output `J|wᴴv|²` falls by 20 dB, and the SINR does not move in the fourth decimal. Moving the jammer in tells the other half. In the near sidelobes, at 10° and 5°, the loss stays under 1 dB. At 3°, inside the 6.36° main beam, it is 3.4 dB; at 1° the SINR is near 0 dB and at 0.5° it is −5.95 dB. An aperture cannot null a source within its own beamwidth without carving into the main beam, the Rayleigh limit again.

#### Exercises

**Exercise 10.21.** Show that with no jammer (`R = σ²I`) the MVDR weights are the conventional `a/N`.

<details><summary>Answer</summary>

`R⁻¹a = a/σ²` and `aᴴR⁻¹a = N/σ²`, so `w = a/N`. In white noise the matched filter is the conventional beam; the program confirms it to rounding.

</details>

**Exercise 10.22.** Derive `SINR = P_s aᴴR⁻¹a` for the MVDR weights, and show with Cauchy–Schwarz that no other weights exceed it.

<details><summary>Answer</summary>

The signal output is `|wᴴa|²P_s = P_s`, and `wᴴRw = aᴴR⁻¹RR⁻¹a/(aᴴR⁻¹a)² = 1/(aᴴR⁻¹a)`. For general `w`, put `u = R^{1/2}w`: then `|wᴴa|² = |uᴴR^{−1/2}a|² ≤ ‖u‖² aᴴR⁻¹a = (wᴴRw) aᴴR⁻¹a`, so `SINR ≤ P_s aᴴR⁻¹a`, with equality for `u ∝ R^{−1/2}a`, the MVDR direction.

</details>

**Exercise 10.23.** Add a second 40 dB jammer at −35° to Example 10.25 using `interference_covariance` with two angles. How many eigenvalues of `R` stand above the noise, and what SINR does MVDR reach?

<details><summary>Answer</summary>

Two, one per jammer. MVDR reaches 11.9766 dB, against 12.0059 dB with one jammer, with nulls of −124.5 dB and −125.7 dB on the two. After the look-direction constraint an `N`-element array has `N − 1` degrees of freedom, so it can null up to `N − 1` point jammers.

</details>

### 10.4.3 Estimating the Covariance

MVDR needs `R`, which must be estimated from noisy data.

#### Snapshots and Sample-Matrix Inversion

From `K` snapshots containing interference and noise but no target (range cells around the cell under test, or a listening interval), form the *sample covariance*

    R̂ = (1/K) Σ_k x_k x_kᴴ

and use it in the MVDR formula: *sample-matrix inversion* (SMI). `R̂` is a sum of `K` rank-one matrices, so it is invertible only for `K ≥ N`. Even then its fifteen noise eigenvalues, which should all equal `σ²`, scatter widely, and the weights treat the small ones as unusually quiet directions to exploit, raising the sidelobes.

Reed, Mallett and Brennan (1974) found the exact distribution of the loss. For Gaussian, target-free snapshots, the ratio `ρ` of the SMI weights' SINR to the optimum is Beta distributed with parameters `K + 2 − N` and `N − 1`, with mean

    E ρ = (K + 2 − N) / (K + 1).

The distribution does not depend on the jammers or the look direction: the loss comes from estimating an `N × N` matrix from `K` samples.

**Example 10.28** (Sample-matrix inversion with 32 snapshots). 2,000 independent sets of `K = 2N = 32` snapshots, drawn from the covariance of Example 10.23 by colouring white Gaussian vectors with its Cholesky factor; each set's SMI weights are evaluated with the true `R`:

```text
--- Example 10.28: Sample-matrix inversion with 32 snapshots
K = 2N = 32 snapshots, 2000 trials:
  mean SINR ratio 0.5463 = -2.63 dB (RMB (K + 2 - N)/(K + 1) = 0.5455)
  10th and 90th percentiles of rho: 0.433, 0.655 (Beta: 0.434, 0.655)
  median response at 20 deg -66.1 dB (exact R: -124.9 dB)
```

The mean, 0.5463, matches 18/33 = 0.5455 within the Monte Carlo error (three standard errors are 0.0057), and the spread matches the Beta distribution at the percentiles and by a Kolmogorov–Smirnov test. Half the SINR is gone. The null is still there, at −66 dB instead of −125 dB, deep enough to defeat the jammer; the loss comes from noise through raised sidelobes.

#### The Reed–Mallett–Brennan Rule

Setting the mean to one half gives `K = 2N − 3`: *about `2N` snapshots lose about 3 dB.* Fewer lose much more, and the last decibel is expensive.

**Example 10.29** (How many snapshots?). The mean and standard deviation of `ρ` for `N = 16`, checked against SciPy's Beta distribution:

```text
--- Example 10.29: How many snapshots?
  K       mean rho   mean loss   std of rho
    16    0.1176      9.29 dB    0.0759
    29    0.5000      3.01 dB    0.0898
    32    0.5455      2.63 dB    0.0854
    48    0.6939      1.59 dB    0.0652
    64    0.7692      1.14 dB    0.0519
   160    0.9068      0.42 dB    0.0228
```

With `K = N` the beamformer loses 9.3 dB; at `K = 29` exactly 3.01 dB; halving that takes `4N`, and `10N` still leaves 0.42 dB. The spread matters too: at `K = 2N` one trial in ten loses more than 3.6 dB.

Snapshots are not free. Each must be independent and target-free, and the interference must not change while they are collected. Range cells near the target, which the CFAR detector of [§9.2.1](09-cfar-clutter.md#921-the-sliding-window) also uses, run out quickly for a large array. Practical systems therefore add *diagonal loading*, `R̂ + δI` with `δ` a few times the noise power (Carlson 1988), which pulls the scattered noise eigenvalues together at the price of slightly shallower nulls, and with strong low-rank interference converges with far fewer than `2N` snapshots. A second failure is self-nulling: if the target is in the snapshots, MVDR tries to null it too, and the distortionless constraint protects it only if `a` matches the target exactly. A small pointing or calibration error lets MVDR treat the target as interference, which is why training data exclude the cell under test, the guard-cell idea of CFAR.

#### Exercises

**Exercise 10.24.** How many snapshots does SMI need for a mean loss of at most 1 dB with `N = 16`?

<details><summary>Answer</summary>

Solve `(K + 2 − N)/(K + 1) ≥ 10^{−0.1} = 0.7943`: `K ≥ (N − 2 + 10^{−0.1})/(1 − 10^{−0.1}) = 71.9`, so `K = 72`, or `4.5N`.

</details>

**Exercise 10.25.** Show that for large `N` the mean ratio at `K = 2N` tends to one half, and evaluate it for `N = 16`, 100 and 1000.

<details><summary>Answer</summary>

`(N + 2)/(2N + 1) → 1/2`. For `N = 16`, 100 and 1000 it is 0.5455, 0.5075 and 0.5007: −2.63, −2.95 and −3.00 dB. "3 dB at `2N`" is a large-array statement; small arrays do slightly better.

</details>

## Further reading

- R. J. Mailloux, *Phased Array Antenna Handbook*, 2nd ed., Artech House, 2005.
- C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed., Wiley, 2016.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of Modern Radar: Basic Principles*, SciTech, 2010.
- T. T. Taylor, *Design of line-source antennas for narrow beamwidth and low side lobes*, IRE Transactions on Antennas and Propagation, 1955.
- J. Capon, *High-resolution frequency-wavenumber spectrum analysis*, Proceedings of the IEEE, 1969.
- I. S. Reed, J. D. Mallett and L. E. Brennan, *Rapid convergence rate in adaptive arrays*, IEEE Transactions on Aerospace and Electronic Systems, 1974.
- B. D. Carlson, *Covariance matrix estimation errors and diagonal loading in adaptive arrays*, IEEE Transactions on Aerospace and Electronic Systems, 1988.
- H. L. Van Trees, *Optimum Array Processing*, Wiley, 2002.
- S. M. Sherman, *Monopulse Principles and Techniques*, Artech House, 1984.
