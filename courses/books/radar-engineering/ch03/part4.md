
## 3.4 Fluctuating Targets and the Swerling Models

The sphere, plate and trihedral have cross sections a formula predicts to
a fraction of a dB. An aircraft is dozens of scattering centres (inlets,
wing edges, cockpit, antennas, tail), and a fraction of a degree of aspect
change reshuffles their phases and moves the total by tens of dB. The
next scan's echo is unpredictable, but its statistics are not. This sub
chapter derives them, names Swerling's standard cases, and computes what
fluctuation does to detection.

### 3.4.1 Many Scatterers, Random Phasors

Model the target as `N` point scatterers, scatterer `i` with cross
section `σ_i` at range `r_i`. Its echo at complex baseband is
`√σ_i e^{−i2kr_i}`: the two-way delay `2r_i/c` is the phase
`−4πr_i/λ`. This is the sign convention of `radar.py`, which writes an echo
from range `R` as `a·exp(−i4πR/λ)` with the carrier `e^{+iωt}`. For cross
sections the sign is irrelevant; it matters with Doppler in [Chapter 8](08-doppler-processing.md#81-doppler-as-a-phase-rate).

#### The Phasor Sum

The target's cross section is the squared magnitude of the sum,

    σ = |Σ_i √σ_i e^{−i2kr_i}|².

At 3 GHz, `2k` is 126 radians per metre: moving a scatterer 5 cm turns
its phase through a full cycle. Turning the target by `Δθ` moves a
scatterer at cross-range `x` by about `xΔθ` in range, so a few tenths of a
degree scramble every phase of a 15 m aircraft, and the phases are best
treated as independent and uniform.

The sum of many independent random phasors, none dominating, is a
two-dimensional random walk. By the central limit theorem its real and
imaginary parts are independent Gaussians of equal variance, a *circular
complex Gaussian*, whose squared magnitude is exponential ([§4.2.1](04-noise-detection.md#421-complex-noise-and-the-rayleigh-envelope) meets
the same fact for noise, with its Rayleigh envelope):

    p(σ) = (1/σ̄) e^{−σ/σ̄},     σ̄ = Σ_i σ_i.

The mean is the sum of the parts, since the cross terms average to zero.
The standard deviation equals the mean, and fades are common: the RCS is
below a tenth of its mean 9.5 % of the time. Think of a choir singing one
note slightly out of tune: the loudness at one seat swells and collapses
as the phases drift, though every singer is steady. For `N` equal
scatterers the normalized variance is exactly `1 − 1/N` (Exercise 3.17).

**Example 3.19** (A target of many scatterers). Twenty scatterers of
1 m² each, scattered at random over a 15 m × 3 m rectangle, seen at 3 GHz
from every aspect in steps of 0.005°:

@@OUT 3.19@@

The mean, 19.17 m², is close to the 20 m² sum of the parts; the aspect
samples are strongly correlated (Example 3.20), so 4 % is about the
expected error (the computational-physics book, §10.4.1, treats error bars
from correlated samples). The normalized variance, 0.934, is near
`1 − 1/N`, and the mean is exceeded 37.1 % of the time. The echo spans
56 dB over the circle, short of the all-in-phase `N² = 400 m²`, and nearly
25 dB between 40° and 41° alone.

#### How Fast the Echo Decorrelates

How much must the aspect change for a new, independent draw? With
scatterers spread uniformly over a cross-range extent `L`, a turn by `Δθ`
changes the phase at `x` by `2kx sin Δθ`, and the correlation is the
average of `e^{−i2kx sin Δθ}` over `x`, the Fourier transform of a uniform
distribution:

    ρ(Δθ) = sin(kL sin Δθ)/(kL sin Δθ),

which first vanishes at

    Δθ = λ/(2L).

This is the plate's flash of [§3.3.1](#331-the-flat-plate-as-an-antenna) again, from the same Fourier
pair of extent and angle. Frequency does the same in range: a scatterer's
phase is `4πfr/c`, so a step `Δf` shifts relative phases across a radial
depth `L_r` by up to `4πΔf L_r/c`, and the echo decorrelates when

    Δf = c/(2L_r).

**Example 3.20** (How fast the echo decorrelates). A 15 m target at
3 GHz, and a seeded ensemble of 20,000 targets of 30 random scatterers
each, to measure the correlation directly:

@@OUT 3.20@@

The measured correlation follows the sinc to three decimals and vanishes
at `λ/(2L) = 0.191°`. A surveillance radar scanning every few seconds sees
an aircraft whose heading has wandered far more than that, so each scan
is a fresh draw; the pulses within a scan, a millisecond apart, all see
the same draw. A radar that hops its carrier by 10 MHz from pulse to pulse
(*frequency agility*) makes every pulse independent. A car at 77 GHz
decorrelates after only 0.025°.

#### The Swerling Cases

A target with one large scatterer (a flat panel, an engine inlet) plus
many small ones fluctuates less: its echo is a steady phasor plus a
circular Gaussian, the Rice model of [§4.2.2](04-noise-detection.md#422-signal-plus-noise-the-rice-density). Swerling (1960) replaced
it by the chi-square density with 4 degrees of freedom, with the same mean
and a similar shape:

    p(σ) = (4σ/σ̄²) e^{−2σ/σ̄}.

A sum of squares of `m` independent unit Gaussians is chi-square with `m`
degrees of freedom: the exponential has 2 (one complex Gaussian), and the
4-degree density behaves like the average power of two independent
phasors. Its normalized variance is 1/2 instead of 1. Swerling combined
the two densities with two time scales:

| Case | Density of `σ` | Changes | Typical target |
|---|---|---|---|
| 0 (or 5) | constant | never | sphere, calibration target |
| 1 | exponential (χ², 2 dof) | scan to scan | aircraft, many comparable scatterers |
| 2 | exponential (χ², 2 dof) | pulse to pulse | the same, frequency agile |
| 3 | χ², 4 dof | scan to scan | one dominant scatterer plus many small |
| 4 | χ², 4 dof | pulse to pulse | the same, frequency agile |

The cases are idealizations; real targets fall between and beyond them.
They remain the common language of detection requirements because they
span the realistic range with closed-form results.

**Example 3.21** (One dominant scatterer: chi-square with 4 degrees of
freedom). A steady phasor of power `P_d` plus a circular Gaussian of
power `P_r` has normalized variance `(2a + 1)/(a + 1)²` with
`a = P_d/P_r`. Setting that to 1/2 gives `a = 1 + √2`. The program
simulates 400,000 draws of this Rice model and compares its exceedance
probability, computed exactly with `radar.marcum_q`, with the chi-square-4
and exponential laws:

@@OUT 3.21@@

With matched mean and variance the chi-square-4 law tracks the exact
dominant-scatterer distribution to within 0.02. The exponential is far
off in both tails: too many deep fades (9.5 % below a tenth of the mean,
against 3.7 %) and too many glints (5 % above three times the mean,
against 1.5 %). Those tails are exactly what detection cares about.

#### Exercises

**Exercise 3.17.** For `N` scatterers of equal cross section `σ₁` with
independent uniform phases, show that `E[σ] = Nσ₁` and
`var(σ)/E[σ]² = 1 − 1/N`.

<details><summary>Answer</summary>

`σ = σ₁ Σ_{i,j} e^{i(φ_i − φ_j)}`; only `i = j` survives the average, so
`E[σ] = Nσ₁`. In `E|Σ e^{iφ_i}|⁴` only `i = j, k = l` or `i = l, k = j`
survive: `2N²` terms, minus the `N` with all four equal counted twice. So
`var(σ) = (2N² − N − N²)σ₁²`, and the ratio is `1 − 1/N`, tending to the
exponential's 1.

</details>

**Exercise 3.18.** A car 4.5 m long is seen side-on by a 77 GHz radar
20 m away. How far must the car move along the road for its echo to
decorrelate?

<details><summary>Answer</summary>

`Δθ = λ/(2L) = 3.893 mm/9 m = 0.433 mrad`; at 20 m that is `d = 0.87 cm`
of travel along the road. A car at walking pace decorrelates over a
hundred times a second.

</details>

### 3.4.2 Detecting a Fluctuating Target

[Chapter 4](04-noise-detection.md#43-the-neymanpearson-threshold) derives the detector and threshold in full; this section uses
the single-pulse result and averages it over the Swerling densities.

#### The Steady Target, One Pulse

Normalize the receiver so that its output noise, a circular complex
Gaussian sample, has unit mean power. A *square-law detector* forms
`y = |z|²` in the cell under test and declares a target if `y` exceeds
`η`. Noise alone makes `y` exponential with unit mean, so the
*probability of false alarm* is

    P_fa = P(y > η) = e^{−η},     η = −ln P_fa.

A steady target adds a phasor of power `S`, the single-pulse peak SNR
after the matched filter of [Chapter 5](05-matched-filter.md#51-the-optimum-linear-filter). Then `y` has the noncentral
density of the Rice model,

    p(y | S) = e^{−(y + S)} I₀(2√(yS)),

with `I₀` the modified Bessel function, and `P_d = P(y > η)` is the Marcum
Q function `Q₁(√(2S), √(2η))` (Marcum 1960), `radar.detection_probability`
in the module.

**Example 3.22** (The steady target, single pulse). For `P_fa = 10⁻⁶`,
`radar.swerling_required_snr_db(0.9, 1e-6, 0)` solves `P_d = 0.9` for the
SNR. The program checks the answer by integrating the Rice envelope
density `radar.rician_pdf` above the threshold:

@@OUT 3.22@@

The threshold is 13.8 times the mean noise power, 11.4 dB, or 5.257 times
the per-quadrature standard deviation in envelope terms. A steady target
of 13.18 dB crosses it 90 % of the time: the "required SNR" of [Chapter 1](01-radar-equation.md#13-the-radar-equation)'s
radar equation. The Rice integral reproduces the Marcum result to six
decimals.

#### Swerling 1 in Closed Form

A Swerling 1 target is constant during a scan but drawn afresh from the
exponential each scan, with mean SNR `S̄`. One route is to average the
steady result,

    P_d = ∫₀^∞ Q₁(√(2S), √(2η)) (1/S̄) e^{−S/S̄} dS,

which the program does numerically. A shorter route: an exponentially
distributed power with uniform phase is exactly a circular Gaussian phasor
of power `S̄`. Signal plus noise is then circular Gaussian of power
`1 + S̄`, its squared magnitude exponential with that mean, and

    P_d = e^{−η/(1 + S̄)} = P_fa^{1/(1 + S̄)}.

The fluctuating target simply looks like stronger noise, and the formula
inverts in one line:

    S̄ = ln P_fa/ln P_d − 1.

**Example 3.23** (Swerling 1 in closed form). For `P_d = 0.9` and
`P_fa = 10⁻⁶`, with the module's root finder, the closed form, the
numerical average of the Marcum Q function, and a seeded Monte Carlo of
40,000 trials (`radar.monte_carlo_detection_probability` with
`swerling=1`):

@@OUT 3.23@@

The closed form, the root and the averaged Marcum function agree to eight
digits, and the Monte Carlo is 0.0019 from 0.9, inside three standard
errors. The required mean SNR, 130 or 21.14 dB, is almost 8 dB more than
the steady target needs.

#### Swerling 3

The chi-square-4 average also has a closed form, through a Laplace
transform. Write `θ = S̄/2`, so `p(S) = (S/θ²) e^{−S/θ}`. The average of
the conditional density needs

    ∫₀^∞ S e^{−pS} I₀(2√(yS)) dS = (1/p²)(1 + y/p) e^{y/p},

which follows by differentiating the standard transform
`∫₀^∞ e^{−pS} I₀(2√(yS)) dS = (1/p) e^{y/p}` with respect to `p`. Here
`p = 1 + 1/θ`. With `c = 1 + θ = 1 + S̄/2`, the exponents combine as
`y − y/p = y/c`, and the density of the detector output becomes

    p(y) = (1/c²)(1 + yθ/c) e^{−y/c}.

Integrating from `η` to infinity, with `∫_η^∞ e^{−y/c} dy = c e^{−η/c}` and
`∫_η^∞ y e^{−y/c} dy = (cη + c²) e^{−η/c}`, gives

    P_d = e^{−η/(1 + S̄/2)} [1 + η (S̄/2)/(1 + S̄/2)²].

The same steps with the exponential density reproduce Swerling 1, and the
module evaluates the formula directly in `swerling_detection_probability`.

**Example 3.24** (Swerling 3). The required mean SNR for `P_d = 0.9`, the
two factors of the closed form, and the same two independent checks:

@@OUT 3.24@@

Swerling 3 needs 17.30 dB, between the steady target and Swerling 1; the
bracket lifts the exponential factor 0.6087 by 1.4786 to 0.9. The program
also checks `p(y)` at `y = 20` against a direct numerical average, which
needs SciPy's scaled `i0e` because `I₀(2√(yS))` overflows (stable
rewriting, the computational-physics book, §1.2.2).

#### Exercises

**Exercise 3.19.** What mean SNR does a Swerling 1 target need for
`P_d = 0.5` at `P_fa = 10⁻⁶`?

<details><summary>Answer</summary>

`S̄ = ln(10⁻⁶)/ln(0.5) − 1 = 19.93 − 1 = 18.93`, i.e. 12.77 dB.

</details>

**Exercise 3.20.** Derive the Swerling 1 formula `P_d = P_fa^{1/(1 + S̄)}`
by averaging the exponential density of `σ`, and show that it falls below
the steady target's `P_d` only above a crossover probability.

<details><summary>Answer</summary>

Averaged over an exponential `σ` with uniform phase, the signal phasor is
circular Gaussian with power `S̄`, so signal plus noise has power `1 + S̄`
and `P(|z|² > η) = e^{−η/(1 + S̄)}`. At high `P_d` a fade on the one pulse
loses the detection; at low `P_d` the steady target rarely crosses, while
the fluctuating one crosses on its glints. Example 3.26 finds the
crossover at `P_d = 0.3130`.

</details>

**Exercise 3.21.** Find the mean SNR a Swerling 3 target needs for
`P_d = 0.5` at `P_fa = 10⁻⁶`, and compare it with Swerling 1 and the
steady target.

<details><summary>Answer</summary>

Solving the chi-square-4 formula (`radar.swerling_required_snr_db(0.5,
1e-6, 3)`) gives 11.95 dB, against 12.77 dB for Swerling 1 and 11.24 dB
for the steady target. At `P_d = 0.5` the fluctuation loss is small: 0.71
and 1.53 dB.

</details>

### 3.4.3 Fluctuation Loss and Its Sign

The extra SNR a fluctuating target needs is the *fluctuation loss*. It is
large at high `P_d`, small at moderate `P_d`, and at low `P_d` it changes
sign.

#### The Cost at High Detection Probability

With one pulse a Swerling 1 target is detected only if this scan's draw
is strong enough. For `P_d = 0.9` it may fall short only about 10 % of
the time, and the exponential is below a tenth of its mean 9.5 % of the
time, so the mean must sit roughly 10 dB higher. The exact 7.96 dB is less
because noise sometimes lifts a faded target over the threshold.

**Example 3.25** (Fluctuation loss). The required mean SNR for
`P_fa = 10⁻⁶` at several `P_d`, and what the loss at `P_d = 0.9` does to
the range of [Chapter 1](01-radar-equation.md#133-the-link-budget-in-decibels)'s S-band radar for a target of mean RCS 1 m²:

@@OUT 3.25@@

At `P_d = 0.99` Swerling 1 needs 16.88 dB more than a steady target, at
0.9 7.96 dB, at 0.5 only 1.53 dB; Swerling 3 pays about half as much in
dB. The 7.96 dB shrinks the S-band radar's range from 166 km to 105 km, a
factor 0.632. ([Chapter 1](01-radar-equation.md#141-the-fourth-power-law-of-range)'s 165.89 km used 13.2 dB.) Fluctuation is often
the largest single entry in a detection budget.

#### When Fluctuation Helps

At low `P_d` the argument reverses. A steady target too weak for the
threshold crosses it only when noise adds constructively. A Swerling 1
target of the same mean exceeds three times its mean 5 % of the time, and
on those glints it is detected almost surely. A lottery ticket is worth
more than a steady wage to a gambler who needs a large win, and a radar
that needs only an occasional detection is that gambler.

**Example 3.26** (When fluctuation helps). The required SNR at
`P_d = 0.3`, and the crossover probabilities where the fluctuating curves
cross the steady one:

@@OUT 3.26@@

At `P_d = 0.3` the fluctuating targets need *less* SNR than the steady
one. The curves cross at `P_d = 0.3130` (Swerling 1) and 0.3490
(Swerling 3), which the program confirms with the steady target's Marcum
`P_d` at the crossover SNR. Fluctuation loss is a statement about the tails
of `p(σ)`, not about the target being weaker.

#### Pulse-to-Pulse Diversity

With one pulse, Swerling 1 and 2 coincide, as do 3 and 4. They differ when
the square-law outputs of `N` pulses are added (*noncoherent integration*,
[§4.4.2](04-noise-detection.md#442-noncoherent-integration)) and compared with a threshold from the incomplete gamma
function. For Swerling 1 one fade spoils all `N` pulses together; for
Swerling 2 each pulse is a new draw, and a sum of `N` independent
exponentials is far less likely to be small. Each output is exponential
with mean `1 + S̄`, the sum is gamma-distributed, and

    P_d = Γ(N, η_N/(1 + S̄))/Γ(N),

with `η_N` the threshold the noise-only sum exceeds with probability
`P_fa`. Frequency agility (Example 3.20) turns Swerling 1 into Swerling 2
and recovers much of the loss.

**Example 3.27** (Ten pulses: scan-to-scan against pulse-to-pulse). Ten
pulses at a mean SNR of 5 dB each, `P_fa = 10⁻⁶`. The steady target uses
`radar.detection_probability(snr, pfa, 10)`; Swerling 1 is that function
averaged numerically over the exponential density; Swerling 2 is the
gamma-function closed form. Each is checked against 20,000 Monte Carlo
trials:

@@OUT 3.27@@

The steady target is detected 85 % of the time and Swerling 1 only 49 %:
when its one draw is weak, all ten pulses are weak. Swerling 2 recovers to
73 %. Diversity does not raise the mean signal; it lowers the chance that
the signal is small on every look at once, the same idea as diversity
reception against fading in communications.

#### Exercises

**Exercise 3.22.** What is the Swerling 1 fluctuation loss at
`P_d = 0.99`, `P_fa = 10⁻⁶`, and what does it do to the detection range?

<details><summary>Answer</summary>

31.38 − 14.49 = 16.88 dB (Example 3.25's table). The range shrinks by
`10^{−16.88/40} = 0.38`: a radar specified for 99 % single-scan detection
of a fluctuating target has well under half the range it would have
against a steady one.

</details>

**Exercise 3.23.** Derive the Swerling 2 formula for `N` pulses, and use
it to find the per-pulse SNR for `P_d = 0.9` with `N = 10` and
`P_fa = 10⁻⁶`. Compare with the steady target.

<details><summary>Answer</summary>

Each pulse's output is exponential with mean `1 + S̄`, independently, so
the sum is gamma-distributed and `P_d = Q(N, η_N/(1 + S̄))`, the
regularized upper incomplete gamma function. Solving for `P_d = 0.9`
gives 6.29 dB per pulse against 5.27 dB for the steady target: ten
independent looks cut the fluctuation loss from 7.96 dB to about 1 dB.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
  McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of
  Modern Radar: Basic Principles*, SciTech, 2010.
- E. F. Knott, J. F. Shaeffer and M. T. Tuley, *Radar Cross Section*,
  2nd ed., Artech House, 1993.
- G. T. Ruck, D. E. Barrick, W. D. Stuart and C. K. Krichbaum, *Radar
  Cross Section Handbook*, Plenum Press, 1970.
- C. F. Bohren and D. R. Huffman, *Absorption and Scattering of Light by
  Small Particles*, Wiley, 1983.
- G. Mie, *Beiträge zur Optik trüber Medien, speziell kolloidaler
  Metallösungen*, Annalen der Physik, 1908.
- W. J. Wiscombe, *Improved Mie Scattering Algorithms*, Applied Optics,
  1980.
- P. Swerling, *Probability of Detection for Fluctuating Targets*, IRE
  Transactions on Information Theory, 1960.
- J. I. Marcum, *A Statistical Theory of Target Detection by Pulsed
  Radar*, IRE Transactions on Information Theory, 1960.
