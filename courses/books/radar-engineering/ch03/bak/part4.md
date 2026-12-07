
## 3.4 Fluctuating Targets and the Swerling Models

The sphere, the plate and the trihedral have cross sections that a
formula predicts to a fraction of a dB. An aircraft does not. It is made
of dozens of scattering centres (engine inlets, wing edges, the cockpit,
antennas, the tail), and its echo is the sum of their contributions, each
with its own phase. A fraction of a degree of change in aspect reshuffles
those phases, and the total jumps by tens of dB. Nobody can predict the
echo of the next scan, but its statistics are quite predictable. This sub
chapter derives them, names the standard cases after Peter Swerling, and
computes what fluctuation does to detection.

### 3.4.1 Many Scatterers, Random Phasors

Model the target as `N` point scatterers. Scatterer `i` has its own cross
section `σ_i` and sits at range `r_i` from the radar. Its echo, at complex
baseband, is the phasor `√σ_i e^{−i2kr_i}`: the two-way path `2r_i`
delays the carrier by `2r_i/c`, which at baseband is the phase
`−2kr_i = −4πr_i/λ`. This is the sign convention of `radar.py`, which
writes an echo from range `R` as `a·exp(−i4πR/λ)` with the carrier
`e^{+iωt}`. For the cross section only magnitudes matter and the sign is
irrelevant; it starts to matter with Doppler in Chapter 8.

#### The Phasor Sum

The target's cross section is the squared magnitude of the sum,

    σ = |Σ_i √σ_i e^{−i2kr_i}|².

At 3 GHz, `2k` is 126 radians per metre, so moving a scatterer by 5 cm
changes its phase by a full cycle. When the target turns through a small
angle `Δθ`, a scatterer at cross-range distance `x` from the centre moves
in range by about `x Δθ`. For a 15 m aircraft, a turn of a few tenths of a
degree moves the scatterers at the ends by several centimetres, and every
phase changes by a large, effectively random amount. The phases are then
best treated as independent and uniformly distributed.

The sum of many independent random phasors, none dominating, is a
two-dimensional random walk. By the central limit theorem its real and
imaginary parts are independent Gaussians with equal variance: a
*circular complex Gaussian*. The squared magnitude of such a variable is
exponentially distributed (Chapter 4 meets the same fact for noise, whose
envelope is Rayleigh). So the cross section has the density

    p(σ) = (1/σ̄) e^{−σ/σ̄},     σ̄ = Σ_i σ_i.

The mean is the sum of the parts, because the cross terms
`√(σ_iσ_j) e^{−i2k(r_i − r_j)}` average to zero. Every other property of
the exponential follows: the standard deviation equals the mean, the
probability of exceeding the mean is `e^{−1} = 0.368`, and fades are
common. The chance of falling below a tenth of the mean is
`1 − e^{−0.1} = 0.095`. Think of a choir singing one note with every
voice slightly out of tune: the loudness heard at one seat swells and
collapses as the phases drift, although every singer sings steadily.

For `N` equal scatterers the exponential is approached but not reached.
The program compares with the exact finite-`N` result
`var(σ)/σ̄² = 1 − 1/N` (Exercise 3.22).

**Example 3.20** (A target of many scatterers). Twenty scatterers of
1 m² each, scattered at random over a 15 m × 3 m rectangle, seen at 3 GHz
from every aspect in steps of 0.005°:

@@OUT 3.20@@

The mean over all aspects, 19.17 m², is close to the 20 m² sum of the
parts. The aspect samples are strongly correlated (Example 3.21 shows how
far apart independent ones are), so the effective number of samples is
in the low thousands, not 72,000, and a 4 % difference is about the
expected statistical error; the computational-physics book, §10.4.1,
explains error bars from correlated samples. The normalized variance is
0.934, near `1 − 1/N = 0.95`, and the mean is exceeded 37.1 % of the time,
as the exponential predicts. The extremes show why "the RCS of an
aircraft" is a statistical statement. Over the full circle the echo spans
56 dB, from −35.1 dBsm, where the phasors nearly cancel, to +21.2 dBsm,
where many of them line up. The maximum possible, `N² = 400 m²` or
+26 dBsm with every phasor in phase, is never reached. Within a
single degree of aspect, between 40° and 41°, the RCS swings by nearly 25 dB.

#### How Fast the Echo Decorrelates

How much must the aspect change before the echo is a new, independent
draw? Take scatterers spread uniformly over a cross-range extent `L`.
Turning the target by `Δθ` changes the phase of a scatterer at `x` by
`2kx sin Δθ`. The correlation between the echo before and after the turn
is the average of `e^{−i2kx sin Δθ}` over `x`, the Fourier transform of a
uniform distribution:

    ρ(Δθ) = sin(kL sin Δθ)/(kL sin Δθ),

which first vanishes at

    Δθ = λ/(2L).

This is the flat plate's flash of Section 3.3.1 again: a target of size
`L` has an "aspect resolution" of `λ/(2L)`, the same width as the specular
flash of a plate of that size, because both come from the same Fourier
pair of extent and angle. Frequency does the same thing in range. The
phase of a scatterer at range `r` is `4πfr/c`, so changing the frequency
by `Δf` shifts the relative phases of scatterers spread over a radial
depth `L_r` by up to `4πΔf L_r/c`. The echo decorrelates when

    Δf = c/(2L_r).

**Example 3.21** (How fast the echo decorrelates). A 15 m target at
3 GHz, and a seeded ensemble of 20,000 targets of 30 random scatterers
each, to measure the correlation directly:

@@OUT 3.21@@

The measured correlation follows the sinc to three decimals: 0.900 at a
quarter of `λ/(2L)`, 0.637 at a half, and zero at `λ/(2L) = 0.191°`. A
surveillance radar that scans every few seconds sees an aircraft whose
heading has wandered by much more than 0.2° between scans, so its echo is
a fresh draw each scan. Within one scan, the pulses that hit the target
are a millisecond apart, and the aspect barely changes, so they all see
the same draw. A radar that changes its carrier by 10 MHz from pulse to
pulse (*frequency agility*) makes every pulse an independent draw instead.
A car seen by a 77 GHz radar decorrelates after only 0.025° of aspect.

#### The Swerling Cases

The exponential density describes a target of many comparable scatterers.
A target with one large scatterer, a flat panel or a big engine inlet,
plus many small ones fluctuates less. Its echo is a steady phasor plus a
circular Gaussian, the Rice model that Chapter 4 uses for signal plus
noise. Swerling (1960) replaced this by a simpler density with the same
mean and a similar shape, the chi-square density with 4 degrees of
freedom:

    p(σ) = (4σ/σ̄²) e^{−2σ/σ̄}.

The name refers to the chi-square family: a sum of the squares of `m`
independent unit Gaussians has `m` degrees of freedom. The exponential is
chi-square with 2 (the real and imaginary parts of one Gaussian phasor),
and the 4-degree density behaves like the power of two independent
phasors averaged. Its normalized variance is 1/2 instead of 1, so it
fades less often.

Swerling combined the two densities with two time scales:

| Case | Density of `σ` | Changes | Typical target |
|---|---|---|---|
| 0 (or 5) | constant | never | sphere, calibration target |
| 1 | exponential (χ², 2 dof) | scan to scan | aircraft, many comparable scatterers |
| 2 | exponential (χ², 2 dof) | pulse to pulse | the same, frequency agile |
| 3 | χ², 4 dof | scan to scan | one dominant scatterer plus many small |
| 4 | χ², 4 dof | pulse to pulse | the same, frequency agile |

The steady target is often called Swerling 0 or Swerling 5. The cases are
idealizations. Real targets have densities between and beyond these, and
correlation times between "one pulse" and "one scan". The cases remain the
common language for detection requirements because they span the
realistic range with closed-form results.

**Example 3.22** (One dominant scatterer: chi-square with 4 degrees of
freedom). A steady phasor of power `P_d` plus a circular Gaussian of
power `P_r` has normalized variance `(2a + 1)/(a + 1)²` with
`a = P_d/P_r`. Setting that to 1/2 gives `a = 1 + √2`. The program
simulates 400,000 draws of this Rice model and compares its exceedance
probability, computed exactly with `radar.marcum_q`, with the chi-square-4
and exponential laws:

@@OUT 3.22@@

With matched mean and variance, the chi-square-4 law tracks the exact
dominant-scatterer distribution to within 0.02 everywhere in the table.
The exponential is far off in both tails: it predicts too many deep fades
(9.5 % of the time below 0.1 of the mean, against 3.7 %) and too many
strong glints (5 % above three times the mean, against 1.5 %). Those two
tails are exactly what detection cares about, as Section 3.4.3 shows.

#### Exercises

**Exercise 3.22.** For `N` scatterers of equal cross section `σ₁` with
independent uniform phases, show that `E[σ] = Nσ₁` and
`var(σ)/E[σ]² = 1 − 1/N`.

<details><summary>Answer</summary>

`σ = σ₁|Σ e^{iφ_i}|² = σ₁ Σ_{i,j} e^{i(φ_i − φ_j)}`, and only `i = j`
survives the average: `E[σ] = Nσ₁`. For the second moment,
`E|Σ e^{iφ_i}|⁴ = Σ_{ijkl} E e^{i(φ_i − φ_j + φ_k − φ_l)}`, which is
nonzero only when `i = j, k = l` or `i = l, k = j`: `2N²` terms, minus the
`N` terms `i = j = k = l` counted twice. So `E[σ²] = (2N² − N)σ₁²` and
`var(σ) = (N² − N)σ₁²`, giving `1 − 1/N`. As `N → ∞` this tends to 1, the
exponential's value.

</details>

**Exercise 3.23.** A car 4.5 m long is seen side-on by a 77 GHz radar
20 m away. How far must the car move along the road for its echo to
decorrelate?

<details><summary>Answer</summary>

`Δθ = λ/(2L) = 3.893 mm/9 m = 0.433 mrad`. Moving a distance `d` along the
road at range 20 m turns the line of sight by `d/20 m`, so `d = 0.87 cm`.
A car passing at walking pace decorrelates over a hundred times a second,
and its RCS from one measurement cycle to the next is a fresh draw.

</details>

**Exercise 3.24.** Derive the normalized variance `(2a + 1)/(a + 1)²` of
`|A + n|²`, with `|A|² = aP_r` and `n` circular Gaussian of power `P_r`,
and show that it equals 1/2 at `a = 1 + √2`.

<details><summary>Answer</summary>

Let `y = |A + n|² = |A|² + 2 Re(A* n) + |n|²`. Its mean is
`|A|² + P_r = (a + 1)P_r`. The terms `2Re(A*n)` and `|n|² − P_r` are
uncorrelated, with variances `2|A|²P_r` and `P_r²`, so
`var(y) = (2a + 1)P_r²` and the ratio is `(2a + 1)/(a + 1)²`. Setting it to
1/2 gives `a² − 2a − 1 = 0`, whose positive root is `a = 1 + √2 = 2.4142`.

</details>

### 3.4.2 Detecting a Fluctuating Target

Chapter 4 derives the detector and its threshold in full. This section
uses the result for a single pulse, then averages it over the Swerling
densities.

#### The Steady Target, One Pulse

Normalize the receiver so that the noise at its output, a circular complex
Gaussian sample `n`, has unit mean power. A *square-law detector* forms
`y = |z|²` from the complex sample `z` in the range cell being tested and
declares a target if `y` exceeds a threshold `η`. With noise alone, `y` is
exponential with unit mean, so the *probability of false alarm* is

    P_fa = P(y > η) = e^{−η},     η = −ln P_fa.

A steady target adds a phasor of power `S`, the single-pulse
signal-to-noise ratio (peak SNR at the sample instant, after the matched
filter of Chapter 5). Then `y` has the noncentral chi-square density of
the Rice model,

    p(y | S) = e^{−(y + S)} I₀(2√(yS)),

with `I₀` the modified Bessel function, and the probability of detection
`P_d = P(y > η)` is the Marcum Q function, `Q₁(√(2S), √(2η))` (Marcum
1960). The course module computes it as `radar.detection_probability`,
and `radar.swerling_detection_probability` with `case=0` calls it.

**Example 3.23** (The steady target, single pulse). For `P_fa = 10⁻⁶`,
`radar.swerling_required_snr_db(0.9, 1e-6, 0)` solves `P_d = 0.9` for the
SNR. The program checks the answer by integrating the Rice envelope
density `radar.rician_pdf` above the threshold:

@@OUT 3.23@@

The threshold is 13.8 times the mean noise power, 11.4 dB above it; in
envelope terms it is 5.257 times the per-quadrature standard deviation
`σ`. A steady target with an SNR of 13.18 dB crosses it 90 % of the time.
This is the 13.2 dB "required SNR" that Chapter 1's radar equation
assumed. The numerical integral of the Rice density reproduces the Marcum
Q result to six decimals.

#### Swerling 1 in Closed Form

A Swerling 1 target has a constant cross section during the pulse, but
the value is drawn from the exponential density on each scan. Its mean SNR
is `S̄`. One way to find `P_d` is to average the steady-target result over
the density of `S`,

    P_d = ∫₀^∞ Q₁(√(2S), √(2η)) (1/S̄) e^{−S/S̄} dS,

which the program does numerically. There is a much shorter argument. An
exponentially distributed power with a uniformly random phase is exactly a
circular complex Gaussian phasor of mean power `S̄`. The received sample
is then the sum of two independent circular Gaussians, signal and noise,
which is a circular Gaussian of power `1 + S̄`. Its squared magnitude is
exponential with mean `1 + S̄`, so

    P_d = e^{−η/(1 + S̄)} = P_fa^{1/(1 + S̄)}.

A fluctuating target, in this case, simply looks like stronger noise. The
formula inverts in one line, `ln P_d = ln P_fa/(1 + S̄)`:

    S̄ = ln P_fa/ln P_d − 1.

**Example 3.24** (Swerling 1 in closed form). For `P_d = 0.9` and
`P_fa = 10⁻⁶`, with the module's root finder, the closed form, the
numerical average of the Marcum Q function, and a seeded Monte Carlo of
40,000 trials (`radar.monte_carlo_detection_probability` with
`swerling=1`):

@@OUT 3.24@@

The closed form, the root and the averaged Marcum function agree to eight
digits. The Monte Carlo lands 0.0019 from 0.9, well inside three standard
errors, `3√(0.9 × 0.1/40000) = 0.0045`. The required mean SNR is 130, or
21.14 dB, almost 8 dB more than the steady target needs.

#### Swerling 3

For the chi-square-4 density the averaging can also be done in closed
form, through a Laplace transform. Write `θ = S̄/2`, so that
`p(S) = (S/θ²) e^{−S/θ}`. Averaging the conditional density of `y`
requires

    ∫₀^∞ S e^{−pS} I₀(2√(yS)) dS = (1/p²)(1 + y/p) e^{y/p},

which follows by differentiating the standard transform
`∫₀^∞ e^{−pS} I₀(2√(yS)) dS = (1/p) e^{y/p}` with respect to `p`. Here
`p = 1 + 1/θ`. With `c = 1 + θ = 1 + S̄/2`, the exponents combine as
`y − y/p = y/c`, and the density of the detector output becomes

    p(y) = (1/c²)(1 + yθ/c) e^{−y/c}.

Integrating from `η` to infinity, with `∫_η^∞ e^{−y/c} dy = c e^{−η/c}` and
`∫_η^∞ y e^{−y/c} dy = (cη + c²) e^{−η/c}`, gives

    P_d = e^{−η/(1 + S̄/2)} [1 + η (S̄/2)/(1 + S̄/2)²].

The same calculation with `p(S) = (1/S̄) e^{−S/S̄}` reproduces the
Swerling 1 result, a useful check of the method. The module evaluates the
formula directly:

```python
if case in (3, 4):
    c = 1.0 + s / 2.0
    return np.exp(-eta / c) * (1.0 + eta * (s / 2.0) / c**2)
```

**Example 3.25** (Swerling 3). The required mean SNR for `P_d = 0.9`, the
two factors of the closed form, and the same two independent checks:

@@OUT 3.25@@

Swerling 3 needs 17.30 dB, between the steady target and Swerling 1. The
exponential factor alone would give only 0.6087; the bracket, which
carries the extra weight the chi-square-4 density puts near its mean,
lifts it by 1.4786 to 0.9. The program also checks the intermediate
density `p(y)` at `y = 20` against a direct numerical average, so each
step of the derivation is verified, not only its end. (That average needs
care: `I₀(2√(yS))` overflows for large `S`, so the program uses SciPy's
scaled `i0e` and puts the exponential back into the exponent, the stable
rewriting of the computational-physics book, §1.2.2.)

#### Exercises

**Exercise 3.25.** What mean SNR does a Swerling 1 target need for
`P_d = 0.5` at `P_fa = 10⁻⁶`?

<details><summary>Answer</summary>

`S̄ = ln(10⁻⁶)/ln(0.5) − 1 = 19.93 − 1 = 18.93`, i.e. 12.77 dB.

</details>

**Exercise 3.26.** Derive the Swerling 1 formula `P_d = P_fa^{1/(1 + S̄)}`
by averaging the exponential density of `σ`, and show that it falls below
the steady target's `P_d` only above a crossover probability.

<details><summary>Answer</summary>

Conditioned on `σ`, the in-phase and quadrature parts of signal plus noise
are Gaussian. Averaged over an exponential `σ` (with uniform phase), the
signal phasor is itself circular Gaussian with power `S̄`, so the sum has
power `1 + S̄` and `P(|z|² > η) = e^{−η/(1 + S̄)}`. At high `P_d` a fade on
the single pulse loses the detection, so the fluctuating target needs
more SNR. At low `P_d` the steady target almost never crosses, while the
fluctuating one crosses on its strong glints. Example 3.27 finds the
crossover at `P_d = 0.3130` for `P_fa = 10⁻⁶`.

</details>

**Exercise 3.27.** Find the mean SNR a Swerling 3 target needs for
`P_d = 0.5` at `P_fa = 10⁻⁶`, and compare it with Swerling 1 and the
steady target.

<details><summary>Answer</summary>

Solving the chi-square-4 formula (`radar.swerling_required_snr_db(0.5,
1e-6, 3)`) gives 11.95 dB, against 12.77 dB for Swerling 1 and 11.24 dB
for the steady target. At `P_d = 0.5` the fluctuation loss is small: 0.71
and 1.53 dB.

</details>

### 3.4.3 Fluctuation Loss and Its Sign

The extra SNR a fluctuating target needs is called the *fluctuation loss*.
It is large at high detection probability, small at moderate probability,
and at low probability it changes sign. Understanding why is the most
useful thing in this sub chapter.

#### The Cost at High Detection Probability

With one pulse, a Swerling 1 target is detected only if its draw on this
scan is strong enough. To reach `P_d = 0.9` the target must not fade
below roughly the steady-target requirement more than about 10 % of the
time. The exponential density is below one tenth of its mean 9.5 % of the
time, so the mean must sit roughly ten times, 10 dB, above the
steady-target requirement. The exact answer is 7.96 dB; the rough argument
ignores that noise sometimes helps a faded target over the threshold.
Pushing `P_d` higher means guarding against ever deeper fades, and the
cost grows without bound.

**Example 3.26** (Fluctuation loss). The required mean SNR for
`P_fa = 10⁻⁶` at several `P_d`, and what the loss at `P_d = 0.9` does to
the range of Chapter 1's S-band radar for a target of mean RCS 1 m²:

@@OUT 3.26@@

At `P_d = 0.99` Swerling 1 needs 16.88 dB more than a steady target, at
0.9 it needs 7.96 dB and at 0.5 only 1.53 dB. Swerling 3, with its
milder fades, pays about half as much in dB. Through the fourth root of
the radar equation the 7.96 dB loss shrinks the detection range of the
S-band radar from 166 km to 105 km, a factor of `10^{−7.96/40} = 0.632`.
(The steady-target range here, 166.0 km at 13.18 dB, differs from
Chapter 1's 165.89 km only because Chapter 1 rounded the requirement to
13.2 dB.) Fluctuation is often the largest single entry in a detection
budget, larger than the noise figure and the losses together.

#### When Fluctuation Helps

At low `P_d` the argument reverses. A steady target whose SNR is too low
for the threshold crosses it only when the noise happens to add
constructively. A fluctuating target with the same mean SNR is, some of
the time, much stronger than its mean: a Swerling 1 target exceeds three
times its mean 5 % of the time. On those glints it is detected almost
surely. A lottery ticket is worth more to a gambler who needs a large win
than a steady wage is, and the radar that only needs an occasional
detection is that gambler.

**Example 3.27** (When fluctuation helps). The required SNR at
`P_d = 0.3`, and the crossover probabilities where the fluctuating curves
cross the steady one:

@@OUT 3.27@@

At `P_d = 0.3` the steady target needs 10.30 dB, Swerling 1 10.20 dB and
Swerling 3 10.08 dB: both fluctuating targets need *less*. The Swerling 1
curve crosses the steady curve at `P_d = 0.3130`, and Swerling 3 at
0.3490. The program checks each crossover by computing the steady
target's `P_d` at the crossover SNR from the Marcum function, a separate
route that returns the same probability. Above the crossover
fluctuation hurts, below it fluctuation helps. Real systems aim for high
`P_d`, so in practice fluctuation is a loss, but the sign change is the
clearest way to see what the loss is: a statement about the tails of
`p(σ)`, not about the target being "weaker".

#### Pulse-to-Pulse Diversity

With one pulse, Swerling 1 and 2 coincide, as do 3 and 4: one pulse sees
one draw either way. They differ when several pulses are combined. The
radar of Chapter 4 adds the square-law outputs of `N` pulses
(*noncoherent integration*) and compares the sum with a threshold set by
the incomplete gamma function. For a Swerling 1 target all `N` pulses see
the same draw, so a fade spoils all of them together. For Swerling 2 each
pulse is a new draw, and the fades average out: the sum of `N`
independent exponentials is far less likely to be small than any one of
them. For Swerling 2 there is again a closed form: each pulse's output is
exponential with mean `1 + S̄`, the sum is gamma-distributed, and

    P_d = Γ(N, η_N/(1 + S̄))/Γ(N),

with `η_N` the threshold that the noise-only sum exceeds with probability
`P_fa`. This is the reason for frequency agility (Example 3.21): changing
the carrier by more than `c/(2L_r)` between pulses turns a Swerling 1
target into a Swerling 2 one and recovers much of the fluctuation loss.

**Example 3.28** (Ten pulses: scan-to-scan against pulse-to-pulse). Ten
pulses at a mean SNR of 5 dB each, `P_fa = 10⁻⁶`. The steady target uses
`radar.detection_probability(snr, pfa, 10)`; Swerling 1 is that function
averaged numerically over the exponential density; Swerling 2 is the
gamma-function closed form. Each is checked against 20,000 Monte Carlo
trials:

@@OUT 3.28@@

The steady target is detected 85 % of the time and the Swerling 1 target
only 49 %, because whenever its one draw is weak all ten pulses are weak.
The Swerling 2 target, drawing afresh on each pulse, recovers to 73 %.
Diversity does not raise the mean signal; it lowers the chance that the
signal is small on every look at once. The same idea runs through
communications (diversity reception against fading) and through the
noncoherent integration of Chapter 4.

#### Exercises

**Exercise 3.28.** What is the Swerling 1 fluctuation loss at
`P_d = 0.99`, `P_fa = 10⁻⁶`, and what does it do to the detection range?

<details><summary>Answer</summary>

31.38 − 14.49 = 16.88 dB (Example 3.26's table). The range shrinks by
`10^{−16.88/40} = 0.38`: a radar specified for 99 % single-scan detection
of a fluctuating target has well under half the range it would have
against a steady one.

</details>

**Exercise 3.29.** An S-band radar looks at a 15 m aircraft with pulses
1 ms apart. Which Swerling case describes the echo within one dwell, and
how much must the carrier hop between pulses to change that?

<details><summary>Answer</summary>

Within one dwell the aspect changes by far less than `λ/(2L) = 0.19°`, so
all pulses see the same draw: Swerling 1 (or 3). Hopping the carrier by
more than `c/(2L_r)` decorrelates the pulses; for a radial extent of 15 m
that is about 10 MHz (Example 3.21), which turns the target into
Swerling 2 (or 4).

</details>

**Exercise 3.30.** Derive the Swerling 2 formula for `N` pulses, and use
it to find the per-pulse SNR for `P_d = 0.9` with `N = 10` and
`P_fa = 10⁻⁶`. Compare with the steady target.

<details><summary>Answer</summary>

Each pulse's square-law output is the power of a circular Gaussian of
power `1 + S̄`, so it is exponential with that mean, independently from
pulse to pulse. The sum of `N` such outputs is gamma-distributed with
shape `N` and scale `1 + S̄`, and `P(sum > η_N)` is the regularized upper
incomplete gamma function `Q(N, η_N/(1 + S̄))`. Solving for `P_d = 0.9`
gives 6.29 dB per pulse, against 5.27 dB for the steady target: with ten
independent looks the fluctuation loss falls from 7.96 dB (one pulse) to
about 1 dB.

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
