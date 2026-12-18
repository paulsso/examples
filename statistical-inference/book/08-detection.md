# Chapter 8 — Hypothesis Testing and Detection

Many measurements end not in a number with an error bar but in a
*decision*. A radar's signal processor must
say, for every range cell and every dwell, *target* or *no target*. A Bell
experiment must say whether its correlations rule out every local
hidden-variable model or could be a fluke of a world that is local after
all. A qubit calibration run must say whether the source still prepares
the state it was built to prepare. The data are random, so any decision
rule is sometimes wrong, and the question is how to be wrong as rarely,
and as predictably, as possible. That question is *hypothesis testing*,
and its radar dialect is *detection theory*.

The chapter builds the subject from one idea: compare the likelihood of
the data under two competing stories, and use their ratio.
[§8.1](#81-tests-errors-and-the-neymanpearson-lemma) defines the two kinds
of error, proves the Neyman–Pearson lemma and derives the radar's
square-law detector from it.
[§8.2](#82-p-values-roc-areas-and-base-rates) asks what a test result
means: the p-value, the area under the ROC curve, and the base rate.
[§8.3](#83-composite-hypotheses-the-glrt-and-cfar) handles unknown
nuisance parameters with the generalized likelihood ratio and finds that
the cell-averaging CFAR detector is exactly that test.
[§8.4](#84-significance-in-physics-bell-tests-and-looking-elsewhere) asks
how significant a Bell violation is when the local model may have a
memory, and why a five-sigma bump found by scanning a map is not five
sigma.

After the chapter you can set a threshold, compute a test's power,
recognize the optimal test, read a p-value and a base rate correctly,
build a generalized likelihood-ratio test, and quote a significance that
survives a hostile model and a search over many cells. Every number is printed and checked by
`book/examples/ch08.py` through the course module `statkit.py`; the
notebook `notebooks/ch08-detection.ipynb` draws the densities, ROC curves
and power plots described here in words. The tools come from earlier
chapters: the exponential and Rice laws of [Chapter 2](02-counting-noise.md#23-noise-and-echo-chi-square-gamma-and-rice), the tail of the
central limit theorem from [Chapter 3](03-limit-theorems.md#33-large-deviations-where-the-sum-remembers), conditional Monte Carlo from
[Chapter 4](04-monte-carlo.md#433-importance-sampling-at-work-and-where-it-fails) and maximum likelihood from [Chapter 6](06-maximum-likelihood.md#632-maximum-likelihood). [Chapter 9](09-confidence-intervals.md#913-intervals-by-inverting-tests) inverts tests
into confidence intervals, [Chapter 10](10-bayesian-inference.md#101-bayes-theorem-for-parameters) replaces the fixed priors of
[§8.2.3](#823-base-rates) with full Bayesian updating, and [Chapter 12](12-kalman-sequential.md#1241-walds-sequential-probability-ratio-test) lets
a test stop as soon as the evidence is clear.

## 8.1 Tests, Errors and the Neyman–Pearson Lemma

This sub chapter defines what makes one test better than another, finds
the best test for fully specified hypotheses, and applies it to a qubit
and a radar cell.

### 8.1.1 Hypotheses, Size and Power

The vocabulary of testing is small, and each word has a radar synonym.

#### Two Hypotheses and a Decision Rule

A *hypothesis* is a statement about the probability law that produced the
data. The *null hypothesis* `H₀` is the default explanation: noise only,
the qubit is as prepared, the world is local. The *alternative* `H₁` is
the interesting one: a target, a drifted preparation, quantum
correlations. A hypothesis is *simple* if it fixes the law completely
("the probability of spin up is exactly 0.7") and *composite* if it leaves
something free ("the noise power is anything").

A *test* is a function `φ(x) ∈ {0, 1}` of the data `x`, with `φ = 1`
meaning "reject `H₀`", in radar "declare a target". It can be wrong in two
ways:

| | decide `H₀` (`φ = 0`) | decide `H₁` (`φ = 1`) |
|---|---|---|
| `H₀` true | correct | type I error: false alarm |
| `H₁` true | type II error: miss | correct: detection |

The probability of a type I error is the test's *size*,
`α = P₀(φ = 1)`, the radar's `P_fa`. The probability of rejecting `H₀`
when `H₁` is true is the *power*, `P₁(φ = 1)`, the radar's detection
probability `P_d`. For a composite null the size is the largest
false-alarm probability over every law in `H₀`.

A smoke detector set sensitive sounds for burnt toast; set dull, it
sleeps through a fire. No setting removes both errors, because toast smoke
and fire smoke overlap; only a better sensor, in statistics more data or
more signal, improves both at once.

The running qubit gives a first test. The source should prepare `|+x⟩`,
Bloch vector `r = (1, 0, 0)`. Measured along `z`, Born's rule
`P(up along n) = (1 + r·n)/2` ([§1.4.1](01-probability-born-rule.md#141-borns-rule-as-a-probability-law)) gives `p₀ = ½`: a fair coin. A
suspected fault tilts the Bloch vector toward `+z` until `r_z = 0.4`, a
coin loaded by geometry to `p₁ = 0.7`. Fifty shots give `k` up results,
binomial ([§2.1.1](02-counting-noise.md#211-the-binomial-law-of-spin-shots)), and a natural test rejects `H₀` when `k` is large.

**Example 8.1** (Size and power of a shot-count test). The program
computes `p₀` and `p₁` with `born_probability`, then the size and power of
"reject if `k ≥ 32`" from `statkit.Binomial(50, p).sf(31)`, checked
against a term-by-term binomial sum:

```text
--- Example 8.1: Size and power of a shot-count test
P(up along z): H0 (Bloch vector +x) 0.5000, H1 (r_z = 0.4) 0.7000
n = 50 shots, reject H0 when k >= 32:
  size  alpha = P0(K >= 32) = 0.03245
  power       = P1(K >= 32) = 0.85944   (miss probability 0.14056)
  K under H0: mean 25.0, sd 3.54;  under H1: mean 35.0, sd 3.24
```

The test raises a false alarm in 3.2 % of runs on a healthy source and
catches the fault in 86 %, missing it 14 % of the time. Fifty shots cannot
do better on both counts at this threshold: binomial laws with means 25
and 35 and standard deviations 3.54 and 3.24 overlap, as toast and fire
smoke do.

#### The Radar Cell as a Test

One range cell delivers one complex sample `z` from the matched filter.
Under `H₀` it is receiver noise, circular complex Gaussian with total
power 1 (variance ½ in each of the in-phase and quadrature channels), the
convention of this book. Its power `|z|²` is Exponential(1) ([§1.3.2](01-probability-born-rule.md#132-moments-power-and-thresholds)):
the squared length of a random walk of two Gaussian steps, I and Q. Under
`H₁` a target adds a phasor `A e^{iϑ}` with `SNR = A²`. A threshold `T` on
the power gives

    P_fa = P₀(|z|² > T) = e^{−T},     T = −ln P_fa.

Every test in the course is a subclass of the module's abstract `Test`,
with three methods: `statistic(data)`, `threshold(p_fa)`, and
`decide(data, p_fa)`, which returns `statistic(data) > threshold(p_fa)`.
For `SquareLawDetector`, `statistic(z)` is `|z|²` and `threshold(p_fa)` is
`−noise · ln p_fa`.

**Example 8.2** (The radar cell as a test). The program tabulates the
threshold for four false-alarm probabilities, checks each against the
tail of `statkit.Exponential(1.0)`, and measures the `10⁻³` threshold on a
million noise cells from `complex_noise`:

```text
--- Example 8.2: The radar cell as a test
square-law cell, unit noise power: P_fa = P0(|z|^2 > T) = exp(-T)
   P_fa      T = threshold(P_fa)   T in dB over the noise   envelope sqrt(T)
   1e-02         4.6052               6.63              2.1460
   1e-03         6.9078               8.39              2.6283
   1e-06        13.8155              11.40              3.7169
   1e-09        20.7233              13.16              4.5523
Monte Carlo, 1000000 noise cells (seed 810): P(|z|^2 > 6.9078) = 0.000960 (design 1e-3)
  standard error 3.16e-05; deviation -1.3 s.e.
```

Each factor of 1000 in `P_fa` adds `ln 1000 = 6.91` to the threshold, and
in decibels the steps shrink (8.39, 11.40, 13.16 dB): rare false alarms
are cheap (the radar engineering book, §4.3.3). The Monte Carlo count is
within 1.3 standard errors (`3.16 × 10⁻⁵`) of the design. At `10⁻⁶` a
million cells would hold about one crossing, so rare-event probabilities
are checked against closed forms, or by the conditional Monte Carlo of [§4.3.3](04-monte-carlo.md#433-importance-sampling-at-work-and-where-it-fails).

#### The Receiver Operating Characteristic

Every threshold gives one pair `(α, P_d)`. As the threshold slides, the
pair traces the *receiver operating characteristic* (ROC), named in
1940s radar and since borrowed by medicine and machine learning. It is a
menu: the designer picks one point, and the curve shows what each choice
costs. A test that ignores the data and rejects with probability `α` has
`P_d = α`, the diagonal; a useful test lies above it.

**Example 8.3** (The ROC of the shot-count test). Size and power for
every threshold from 28 to 36 up results, checked against
`scipy.stats.binom`:

```text
--- Example 8.3: The ROC of the shot-count test
 reject if k >=    size alpha     power P_d
      28          0.23994       0.98772
      29          0.16112       0.97491
      30          0.10132       0.95224
      31          0.05946       0.91520
      32          0.03245       0.85944
      33          0.01642       0.78219
      34          0.00767       0.68388
      35          0.00330       0.56918
      36          0.00130       0.44683
```

The ROC of a discrete statistic is a staircase of points. Cutting the
false-alarm probability from 0.059 to 0.032 costs 0.056 of power, and from
0.032 to 0.016 costs 0.077: the menu gets dearer as `α` shrinks. No
threshold gives `α = 0.05` exactly; "`k ≥ 31`" is too loose (0.059) and
"`k ≥ 32`" too strict (0.032). [§8.1.2](#812-the-neymanpearson-lemma)
shows how to land between them.

#### Exercises

**Exercise 8.1.** For the shot-count test with 50 shots, compute the size
and power of "reject if `k ≥ 30`". Where does this point sit on the
staircase of Example 8.3?

<details><summary>Answer</summary>

Size `P₀(K ≥ 30) = 0.1013`, power `P₁(K ≥ 30) = 0.9522`, the third row:
one step looser than `k ≥ 31`, buying 0.037 of power for 0.042 of
false-alarm probability.

</details>

**Exercise 8.2.** Derive the threshold `T` on `|z|²` for `P_fa = 10⁻⁴` in
unit noise. If the threshold is mistakenly set 1 dB too low, what is the
false-alarm probability?

<details><summary>Answer</summary>

`T = 4 ln 10 = 9.2103`. One decibel low is `T · 10^{−0.1} = 7.3160`, and
`P_fa = e^{−7.3160} = 6.648 × 10⁻⁴`. A threshold low by the factor `c`
turns `P_fa` into `P_fa^c`, here almost seven times the design.

</details>

**Exercise 8.3.** Explain why a test whose ROC lies below the diagonal is
still informative.

<details><summary>Answer</summary>

Such a test, with `P_d < α`, rejects less often under `H₁` than under
`H₀`. Reversing its decision gives size `1 − α` and power
`1 − P_d > 1 − α`, a point above the diagonal. A curve below the diagonal
carries information with the wrong sign.

</details>

### 8.1.2 The Neyman–Pearson Lemma

There are infinitely many tests of a given size. The Neyman–Pearson lemma
names the most powerful one, using a single number computed from the
data.

#### The Likelihood Ratio

For simple hypotheses with densities (or mass functions) `p₀(x)` and
`p₁(x)`, the *likelihood ratio* is

    Λ(x) = p₁(x) / p₀(x):

how many times likelier the data are under `H₁` than under `H₀`. In the
likelihood landscape of [§6.3.2](06-maximum-likelihood.md#632-maximum-likelihood) only two points matter here, the two
hypotheses, and `Λ` is the height of one over the other.

The *Neyman–Pearson lemma* (Neyman and Pearson 1933): for simple `H₀` and
`H₁`, the test that rejects when `Λ(x) > η`, with `η` set so that its size
is `α`, is the most powerful test of size at most `α`.

For the qubit the binomial coefficients cancel:

    Λ(k) = (p₁/p₀)^k ((1 − p₁)/(1 − p₀))^{n−k} = 1.4^k 0.6^{50−k},

and `ln Λ = k ln(7/3) + 50 ln 0.6` increases linearly in `k`. "`Λ > η`" is
therefore "`k > c`": the intuitive test is the optimal one.

**Example 8.4** (The likelihood ratio of the shot counts). `Λ(k)` from the
formula, checked against the ratio of the two binomial mass functions:

```text
--- Example 8.4: The likelihood ratio of the shot counts
Lambda(k) = (p1/p0)^k ((1-p1)/(1-p0))^(n-k) = 1.4^k 0.6^(50-k); ln Lambda rises by 0.8473 per up count
  k = 20   Lambda = 0.000184969
  k = 25   Lambda = 0.0127933
  k = 30   Lambda = 0.884843
  k = 31   Lambda = 2.06463
  k = 32   Lambda = 4.81748
  k = 35   Lambda = 61.1998
  k = 40   Lambda = 4232.86
Lambda = 1 at k = 30.1444
```

Each extra up result multiplies the evidence for the fault by
`e^{0.8473} = 7/3`. At the threshold `k = 32` the data are 4.8 times
likelier under `H₁`; at 40, four thousand times. The hypotheses are
equally supported at `k = 30.14`: a test of size 0.03 demands odds of
about 5 to 1 before it cries fault, because it has promised to be wrong
rarely under `H₀`.

#### The Proof: Spending a Budget of False Alarms

Let `φ_NP` be the likelihood-ratio test and `φ` any test of size
`α_φ ≤ α`. In the integral

    ∫ (φ_NP(x) − φ(x)) (p₁(x) − η p₀(x)) dx

the integrand is non-negative everywhere: where `p₁ > η p₀`, `φ_NP = 1 ≥ φ`;
where `p₁ < η p₀`, `φ_NP = 0 ≤ φ`. Expanding it,

    P_d(φ_NP) − P_d(φ) ≥ η (α − α_φ) ≥ 0.

That is the whole proof. Behind it is a shopping trip with a fixed budget.
Putting a small region `dx` of data space into the rejection region costs
`p₀(x) dx` of false-alarm probability and buys `p₁(x) dx` of detection, a
value for money of `Λ(x)`. With a budget `α`, the best basket takes the
regions of highest `Λ` first, down to the cutoff `η` where the money runs
out. Any other basket swaps a good buy for a worse one.

Two consequences follow. Any increasing function of `Λ` gives the same
test, so a detector may threshold any *sufficient* statistic that orders
the data as `Λ` does: `k` for the qubit, `|z|²` for the radar. And the
lemma maximizes *power at fixed size*, the right
criterion when false alarms have a budget and no one can say in advance
how probable a target is; [§8.2.3](#823-base-rates) returns to what
changes when one can.

**Example 8.5** (The Neyman–Pearson test against two rivals). A steady
target of unknown phase at 13.183 dB, the SNR at which the optimal test
has `P_d = 0.9` ([§8.1.3](#813-uniformly-most-powerful-tests)). Two
rivals, each of size exactly `10⁻⁶`: a receiver that uses only the
in-phase channel, `|Re z| > c`, and one that thresholds the larger of the
two channels. Each rival's power is averaged over the phase by quadrature
and checked with 200,000 simulated targets:

```text
--- Example 8.5: The Neyman-Pearson test against two rivals
steady target, SNR = 13.183 dB, unknown phase; every test has size 1e-6
  Neyman-Pearson  |z|^2 > 13.8155                P_d = 0.9000
  max(|I|, |Q|) > 3.5541 (sqrt(noise power) units)  P_d = 0.7801
  in-phase only |I| > 3.4589                     P_d = 0.4261
Monte Carlo, 200000 targets of random phase (seed 811): NP 0.9006, max 0.7791, in-phase 0.4261
```

The square-law test detects 90 % of targets, the max-channel test 78 %,
the in-phase test 43 %. The in-phase receiver loses the echo whenever its
phase puts it in the quadrature channel; the max-channel test carves data
space into a square where the likelihood ratio's contours are circles.
Both spend budget on poor value; no design can beat 0.90.

#### Sufficient Statistics and the Radar's Likelihood Ratio

Why does the radar threshold `|z|²`? Under `H₀`, `p₀(z) = (1/π) e^{−|z|²}`.
Under `H₁` with phase `ϑ`, `p₁(z | ϑ) = (1/π) e^{−|z − A e^{iϑ}|²}`. The
echo's phase changes by `2π` when the range changes by half a wavelength,
so for a range not known that finely it is uniformly distributed, and the
likelihood under `H₁` is the average over `ϑ`. With `|z − Ae^{iϑ}|² = |z|² + A² − 2A|z| cos(ϑ − arg z)`,

    Λ(z) = e^{−A²} (1/2π) ∫₀^{2π} e^{2A|z| cos(ϑ − arg z)} dϑ = e^{−SNR} I₀(2√SNR |z|),

with `I₀` the modified Bessel function of order zero; `arg z` drops out
because the integrand is periodic. `Λ` depends on `|z|` alone and
increases with it, so the power is sufficient and the square-law detector
is the Neyman–Pearson test (the radar engineering book, §4.3.1, gives the
same argument in envelope units).

**Example 8.6** (The radar's likelihood ratio). At the required SNR the
closed form at four powers, checked against a direct average of
`p₁(z | ϑ)/p₀(z)` over 4096 phases with `arg z = 0.7`:

```text
--- Example 8.6: The radar's likelihood ratio
SNR = 13.183 dB: Lambda(z) = exp(-SNR) I0(2 sqrt(SNR) |z|)
  |z|^2      closed form      phase average (4096 phases, arg z = 0.7)
   1.0000   1.123410e-06     1.123410e-06
   5.0000   5.893098e-02     5.893098e-02
  13.8155   3.365415e+04     3.365415e+04
  30.0000   2.617208e+11     2.617208e+11
at the threshold |z|^2 = T = 13.8155: eta = Lambda(T) = 33654
```

The ratio spans seventeen orders of magnitude from a typical noise
power, 1, to a strong echo, 30. At the threshold `η = 33,654`: the radar
demands odds of thirty thousand to one, because it tests millions of
cells and has promised one false alarm per million.

#### Randomized Tests for Discrete Data

For a discrete statistic, Example 8.3 showed, not every size is reached by
a threshold. The lemma's full statement allows a *randomized test*: at the
boundary value of the statistic, reject with a probability `γ` chosen to
make the size exactly `α`, so that `φ(x) ∈ [0, 1]` is a probability of
rejecting. A coin deciding a scientific question looks like cheating, but
it is bookkeeping: randomizing between two adjacent thresholds draws the
straight segment between their points on the ROC staircase, and the lemma
says that segment is the best achievable curve. In practice one usually
reports the conservative test, or the p-value of
[§8.2.1](#821-the-p-value).

**Example 8.7** (A randomized test of exact size 0.05). The smallest
threshold with size at most 0.05, the randomization probability `γ`, and a
check on 400,000 simulated healthy-source experiments:

```text
--- Example 8.7: A randomized test of exact size 0.05
reject if k >= 32: size 0.03245;  k >= 31: size 0.05946
randomize at k = 31: reject with probability gamma = 0.6497
  size = 0.03245 + 0.6497 x 0.02701 = 0.05000
  power = 0.85944 + 0.6497 x 0.05576 = 0.89567
Monte Carlo, 400000 experiments under H0 (seed 812): rejection rate 0.04995
```

Rejecting outright at `k ≥ 32` and with probability 0.6497 at `k = 31`
gives size 0.05000 and power 0.8957 against 0.8594: the coin buys 3.6
points of power by spending the 1.8 points of budget the coarse threshold
left unused.

#### Exercises

**Exercise 8.4.** A photon counter sees a background of mean 2 counts per
gate (`H₀`), or a signal raising the mean to 6 (`H₁`). Show that the
Neyman–Pearson test thresholds the count `k`, and compute the size and
power of "reject if `k ≥ 6`".

<details><summary>Answer</summary>

`Λ(k) = e^{−(μ₁ − μ₀)} (μ₁/μ₀)^k` increases in `k`, so the test
thresholds `k`. Size `P(Poisson(2) ≥ 6) = 0.0166`, power
`P(Poisson(6) ≥ 6) = 0.5543`.

</details>

**Exercise 8.5.** Construct the randomized test of size exactly 0.01 for
the 50-shot qubit test, and compute its power.

<details><summary>Answer</summary>

`P₀(K ≥ 34) = 0.00767 ≤ 0.01 < P₀(K ≥ 33) = 0.01642`: reject at `k ≥ 34`,
and at `k = 33` with probability `γ = (0.01 − 0.00767)/P₀(K = 33) = 0.2660`.
Its power is 0.7100.

</details>

**Exercise 8.6.** From `P_d(φ_NP) − P_d(φ) ≥ η(α − α_φ)`, show that a test
of smaller size loses at least `η(α − α_φ)` of power, and interpret `η` as
a price.

<details><summary>Answer</summary>

Rearranged, `P_d(φ) ≤ P_d(φ_NP) − η(α − α_φ)`. So `η` is the exchange
rate between the two errors at the optimum, the slope `dP_d/dP_fa` of the
ROC at the operating point. For the radar at `10⁻⁶`, Example 8.6 gives
`η ≈ 3.4 × 10⁴`: a very steep ROC.

</details>

### 8.1.3 Uniformly Most Powerful Tests

The lemma is about one alternative. Real alternatives are families, a
target of *any* SNR, a tilt of *any* size. Sometimes one test is best
against every member at once.

#### One Threshold for Every SNR

The radar's likelihood ratio depends on the SNR, but the *test* does not:
for every SNR it thresholds `|z|²` at `T = −ln P_fa`, set by the noise
alone. A test most powerful against every alternative in a composite `H₁`
is *uniformly most powerful* (UMP). The square-law detector is UMP over
all SNRs, which is why a radar can set its threshold before it knows what
is out there.

With variance ½ per quadrature, `2|z|²` under `H₁` is a noncentral
chi-square with 2 degrees of freedom and noncentrality `2 SNR`, so

    P_d = P(2|z|² > 2T) = Q₁(√(2 SNR), √(2T)),

where `Q₁(a, b)`, the Marcum Q function, is the probability that a Rice
envelope (in units of its per-quadrature standard deviation) exceeds `b`
when the signal amplitude is `a`. The module's `marcum_q` evaluates it as
a noncentral chi-square tail, `required_snr_db` solves `P_d = 0.9` for
the SNR, and `albersheim_snr_db` evaluates the empirical fit of
Albersheim (1981).

**Example 8.8** (One threshold for every SNR). `Q₁(3, 4)` checked against
a quadrature of the Rice density, the SNR for `P_d = 0.9` at `10⁻⁶`,
Albersheim's approximation, and the detection curve:

```text
--- Example 8.8: One threshold for every SNR
threshold T = ln(1e6) = 13.8155 (noise power 1), whatever the SNR
Marcum Q1(3, 4) = 0.19651219; quadrature of the Rice density above the threshold = 0.19651219
P_d = 0.9 needs SNR = 13.183 dB (Marcum, required_snr_db); Albersheim 13.115 dB
  SNR (dB)    P_d = Q1(sqrt(2 SNR), sqrt(2T))
    8.000      0.0561
   10.000      0.2480
   12.000      0.6794
   13.183      0.9000
   14.000      0.9721
   16.000      0.9999
```

The required SNR is 13.183 dB, as in the radar engineering book,
§4.3.3, and Albersheim's formula is 0.07 dB low, inside its stated
0.2 dB. From 8 to 16 dB, `P_d` climbs from 6 % to 99.99 %.

#### Steady and Fluctuating Targets

A real aircraft is not a steady phasor. Its echo sums many scatterers
whose phases change as it turns, so the echo is itself circular complex
Gaussian (the radar engineering book, §3.4.1): the *Swerling 1* target
(Swerling 1960), constant over a dwell and independent from scan to scan.
Signal plus noise is then circular Gaussian with power `1 + SNR`, its
power is exponential with that mean, and

    P_d = e^{−T/(1+SNR)} = P_fa^{1/(1+SNR)}.

The likelihood ratio of two exponentials is still increasing in `|z|²`, so
the test is unchanged and still UMP; only its power differs.

**Example 8.9** (Steady and fluctuating targets). THEORY.md's Monte Carlo
run (seed 801) with `SquareLawDetector`: 20,000 steady and 20,000
Swerling 1 targets at 13.18 dB. Then the SNR a Swerling 1 target needs,
from `1 + SNR = ln P_fa / ln 0.9`, checked by averaging the steady
target's Marcum `P_d` over an exponential SNR:

```text
--- Example 8.9: Steady and fluctuating targets
Monte Carlo, 20000 trials at 13.18 dB (seed 801): steady P_d = 0.9001; Swerling 1 P_d = 0.5348 (closed form P_fa^(1/(1+SNR)) = 0.5308)
Swerling 1 needs 1 + SNR = ln P_fa / ln 0.9 = 131.1261: 21.14 dB; fluctuation loss 7.96 dB
check: Marcum P_d averaged over the exponential SNR at 21.14 dB = 0.90000000
```

At the same mean SNR the fluctuating target is found 53 % of the time, not
90 %. To reach 0.9 it needs 21.14 dB, a *fluctuation loss* of 7.96 dB: an
exponential SNR spends about 10 % of the time below a tenth of its mean,
where the target is invisible.

#### When No Uniformly Most Powerful Test Exists

UMP tests are the exception. The qubit test is UMP against the one-sided
family `p > ½`, because for each such `p` the likelihood ratio increases
in `k`; a family with a likelihood ratio monotone in one statistic always
has a UMP one-sided test (the Karlin–Rubin theorem; see Lehmann and
Romano 2005). But if the fault could tilt the Bloch vector either way,
`p ≠ ½`, the best test against `p > ½` rejects large `k` and the best
against `p < ½` rejects small `k`. No single test is best against both.
The usual compromise is a two-sided test, rejecting when `|k − 25|` is
large and splitting the budget between the two tails.

**Example 8.10** (No uniformly most powerful two-sided test). The power of
the one-sided test `k ≥ 32` and of the two-sided test `|k − 25| ≥ 8`, both
of size close to 0.03:

```text
--- Example 8.10: No uniformly most powerful two-sided test
n = 50: one-sided test k >= 32 (size 0.0325); two-sided |k - 25| >= 8 (size 0.0328)
   p = P(up)   power, one-sided   power, two-sided
     0.3         0.00000            0.78219
     0.4         0.00052            0.23706
     0.5         0.03245            0.03284
     0.6         0.33561            0.23706
     0.7         0.85944            0.78219
```

Against `p = 0.7` the one-sided test wins, 0.859 against 0.782. Against
`p = 0.3` its power is 0.00000, below its own size, while the two-sided
test detects 78 %. Neither dominates. The radar escapes the dilemma
because an SNR cannot be negative: its alternatives all lie on one side.

#### Exercises

**Exercise 8.7.** If the target's phase were known, the optimal test would
threshold `Re(z e^{−iϑ})`. What SNR gives `P_d = 0.9` at `P_fa = 10⁻⁶`, and
what does not knowing the phase cost?

<details><summary>Answer</summary>

`Re(z e^{−iϑ})` is Gaussian with variance ½ and mean `A` (0 under `H₀`).
In standard deviations the separation is `d = √(2 SNR)`, which must equal
`Q⁻¹(10⁻⁶) + Q⁻¹(0.1) = 6.0350`, with `Q` the Gaussian tail. So
`SNR = d²/2`, 12.60 dB, and the unknown phase costs 0.58 dB.

</details>

**Exercise 8.8.** A Swerling 3 target, with one dominant scatterer, has
`P_d = e^{−T/(1+S/2)}(1 + T(S/2)/(1 + S/2)²)`. Use
`required_snr_db(0.9, 1e-6, case=3)` to find its required SNR and
fluctuation loss.

<details><summary>Answer</summary>

17.30 dB, a loss of 4.11 dB, about half the 7.96 dB of Swerling 1: a
dominant scatterer makes deep fades rarer.

</details>

**Exercise 8.9.** Is the one-sided qubit test UMP for the composite null
`H₀: p ≤ ½` against `H₁: p > ½`? What is its size?

<details><summary>Answer</summary>

Yes: the likelihood ratio is monotone in `k`, so the test is most powerful
against each `p > ½`, and its false-alarm probability `P_p(K ≥ 32)`
increases with `p`. The size, the largest value over the null, is at
`p = ½`: 0.0325.

</details>

## 8.2 p-values, ROC Areas and Base Rates

A test answers "reject or not" at one chosen size. One also wants to know
how strongly the data speak, how good a detector is over all its
thresholds, and what an alarm means to the operator who sees it. Each
question has a standard answer, and each is routinely misread.

### 8.2.1 The p-value

"Rejected at `α = 0.05`" gives the same verdict to data that barely
crossed the threshold and data that crossed it by a mile. The p-value
keeps the difference.

#### Definition and Uniformity

Let a test reject for large values of a statistic `T`. The *p-value* of an
observed value `t` is the probability, under `H₀`, of a statistic at least
as extreme:

    p(t) = P₀(T ≥ t).

It is the size of the test whose threshold sits exactly at the data, the
smallest `α` at which they would be rejected. "Reject when `p ≤ α`" is the
size-`α` test, so one p-value serves every reader whatever `α` they
prefer.

Under `H₀`, for a continuous statistic, the p-value is uniform on
`(0, 1)`. With `F̄(t) = P₀(T ≥ t)` continuous and decreasing,

    P₀(p ≤ u) = P₀(F̄(T) ≤ u) = P₀(T ≥ F̄⁻¹(u)) = u.

This is the probability integral transform of [§4.2.1](04-monte-carlo.md#421-the-inverse-transform) run in reverse:
a sample fed into its own tail function makes a uniform number. Under `H₁`
the p-values pile up near zero, and how tightly is the power. For the
radar cell, `F̄(t) = e^{−t}`, so a cell's p-value is `e^{−|z|²}`,
`Exponential(1.0).sf` in the module.

**Example 8.11** (p-values of noise-only and target cells). The program
turns 100,000 noise cells and 100,000 steady targets at 13.18 dB into
p-values, and compares the noise p-values with the uniform law, by the
fractions below three levels and by the Kolmogorov distance of [§5.4.1](05-order-statistics.md#541-the-empirical-distribution-function)
against the Dvoretzky–Kiefer–Wolfowitz (DKW) band:

```text
--- Example 8.11: p-values of noise-only and target cells
100000 noise-only cells (seed 813): p = exp(-|z|^2)
  fraction with p <= 0.01: 0.00961
  fraction with p <= 0.05: 0.05086
  fraction with p <= 0.5 : 0.50049
  Kolmogorov distance to the uniform law: 0.00287 (DKW 95% band 0.00429)
100000 steady-target cells at 13.18 dB: median p = 5.55e-10, fraction with p <= 1e-6: 0.8990
```

The noise p-values are uniform: about 1 % fall below 0.01, 5 % below 0.05,
half below 0.5, and the Kolmogorov distance, 0.0029, is inside the 95 %
DKW band of 0.0043. The target p-values have median `5.6 × 10⁻¹⁰`, and the
fraction below `10⁻⁶` is the detection probability, 0.90, as it must be,
since "`p ≤ 10⁻⁶`" is the size-`10⁻⁶` test.

#### What a p-value Is Not

The p-value is a statement about the data assuming `H₀`, not the
probability that `H₀` is true. In a courtroom, "if the defendant were
innocent, evidence this damning would turn up one time in sixty" is the
p-value; "there is a one-in-sixty chance the defendant is innocent" is a
different claim, which needs Bayes' rule, a prior and an alternative.

Discrete data add a subtlety: the p-value takes only the values of the
tail at the possible counts, so `P₀(p ≤ α)` is usually below `α`. A
discrete p-value is *conservative*.

**Example 8.12** (A p-value is not the probability of H0). A calibration
run gives 33 up results in 50 shots. The program computes the p-value,
the true size of "`p ≤ 0.05`", and the posterior probability of `H₀` with
equal priors against two different alternatives:

```text
--- Example 8.12: A p-value is not the probability of H0
k = 33 up of 50: p-value P0(K >= 33) = 0.01642
P0(p-value <= 0.05) = P0(K >= 32) = 0.03245  (a discrete p-value is conservative)
equal priors, H1: p = 0.7: Lambda = 11.2408, P(H0 | k) = 0.0817
equal priors, H1: p = 0.9: Lambda = 3.479e-04, P(H0 | k) = 0.999652
```

The p-value is 0.016. Against the fault `p = 0.7` the data favour the
fault 11 to 1, and `P(H₀ | k) = 0.082`, five times the p-value. Against a
fault `p = 0.9` the same counts favour `H₀` by nearly 3000 to 1, since 33
is far too few for a 0.9 coin. The p-value, the same 0.016 in both cases,
measures surprise under `H₀` and is silent about whether `H₁` explains the
data any better. And "`p ≤ 0.05`" here has size 0.032, not 0.05.

#### Exercises

**Exercise 8.10.** Show that "reject when `p ≤ α`" has size exactly `α`
for a continuous statistic and at most `α` for any statistic.

<details><summary>Answer</summary>

The size is `P₀(p ≤ α)`, which is `α` by uniformity. For a discrete
statistic, `p ≤ α` holds exactly when `T ≥ t_α`, the smallest attainable
value whose tail is at most `α`, so the size is `F̄(t_α) ≤ α`.

</details>

**Exercise 8.11.** Compute the p-value of a radar cell with `|z|² = 20` in
unit noise, and of a calibration run with 35 up results in 50 shots.

<details><summary>Answer</summary>

`e^{−20} = 2.061 × 10⁻⁹`, and `P₀(K ≥ 35) = 0.0033` (Example 8.3). The
radar cell is a detection at `10⁻⁶`; the qubit run is flagged at 0.01 but
not at 0.001.

</details>

### 8.2.2 The Area Under the ROC Curve

A whole ROC curve is a lot to compare, and the most popular one-number
summary is its area.

#### The Area as a Probability

The *area under the curve* (AUC) is `∫₀¹ P_d dP_fa`. Let `X₀` be a
statistic drawn under `H₀` and `X₁` an independent one under `H₁`. As the
threshold `t` falls from `∞`, `P_fa(t) = P(X₀ > t)` rises from 0 to 1 with
`dP_fa = p₀(t) dt`, so

    AUC = ∫ P(X₁ > t) p₀(t) dt = P(X₁ > X₀):

the probability that a random target cell outranks a random noise cell,
the quantity the Mann–Whitney rank statistic estimates.

For the square-law detector, with `X₀ ~ Exponential(1)`,
`P(X₁ > X₀) = 1 − E[e^{−X₁}]`. A Swerling 1 power is exponential with mean
`1 + SNR`, so `E[e^{−X₁}] = 1/(2 + SNR)` and `AUC = (1 + SNR)/(2 + SNR)`.
For a steady target, completing the square in the Gaussian integral,

    E[e^{−|A+n|²}] = (1/π) ∫ e^{−2|z−A/2|² − A²/2} d²z = ½ e^{−SNR/2},

and `AUC = 1 − ½ e^{−SNR/2}`.

**Example 8.13** (The area under the ROC curve). At 13.18 dB, both closed
forms, a quadrature of the steady ROC, and Mann–Whitney estimates from
200,000 independent pairs (seed 802, THEORY.md's run):

```text
--- Example 8.13: The area under the ROC curve
SNR = 13.18 dB
  steady:     AUC = 1 - exp(-SNR/2)/2 = 0.999985   P_d at 1e-6 = 0.9000
  Swerling 1: AUC = (1+SNR)/(2+SNR)   = 0.9562     P_d at 1e-6 = 0.5308
  quadrature of P_d dP_fa, steady: 0.999985
  Mann-Whitney P(X1 > X0), 200000 pairs (seed 802): steady 0.99999, Swerling 1 0.9553
```

The estimates agree with the closed forms within two standard errors.
By area both detectors look superb: 0.999985 and 0.956.

#### Where the Area Is Decided

The area weights every false-alarm probability between 0 and 1 equally,
and a radar lives at `10⁻⁶`, a millionth of that axis. Rating a detector
by its AUC is like rating a parachute by its average performance over all
altitudes, including those from which no one jumps.

**Example 8.14** (Where the area is decided). The two detection
probabilities at five false-alarm probabilities, and the part of the
missing area `1 − AUC` that comes from `P_fa < 10⁻³` (by quadrature for
the steady target, in closed form checked by quadrature for Swerling 1):

```text
--- Example 8.14: Where the area is decided
SNR = 13.18 dB      P_d steady    P_d Swerling 1
  P_fa = 1e-01      1.0000        0.8998
  P_fa = 1e-02      0.9998        0.8097
  P_fa = 1e-03      0.9977        0.7286
  P_fa = 1e-06      0.9000        0.5308
  P_fa = 1e-09      0.5366        0.3867
1 - AUC: steady 1.5112e-05, of which P_fa < 1e-3 gives 6.4670e-06 (42.8 %)
         Swerling 1 4.3833e-02, of which P_fa < 1e-3 gives 3.0337e-04 (0.69 %)
```

At `P_fa = 10⁻¹` the targets are detected nearly always and 90 % of the
time respectively; at the radar's `10⁻⁶`, 90 % against 53 %; at `10⁻⁹`, 54 % against
39 %. Only 0.69 % of the Swerling 1 target's missing area comes from
`P_fa < 10⁻³`: its AUC of 0.956 describes thresholds the radar never uses.
(The steady target's missing area, `1.5 × 10⁻⁵`, is so small that the low
region supplies 43 % of it.) When the operating point is known, quote
`P_d` there, or a partial area over the false-alarm range that matters.

#### Exercises

**Exercise 8.12.** Derive the Swerling 1 area directly from
`P_d = P_fa^{1/(1+S)}`.

<details><summary>Answer</summary>

`∫₀¹ x^{1/(1+S)} dx = 1/(1 + 1/(1+S)) = (1 + S)/(2 + S)`.

</details>

**Exercise 8.13.** Compute the AUC of the 50-shot qubit test (`p₀ = 0.5`,
`p₁ = 0.7`), counting ties as half.

<details><summary>Answer</summary>

`AUC = P(K₁ > K₀) + ½ P(K₁ = K₀) = 0.9803` from the two mass functions;
400,000 simulated pairs give 0.9801. Counting ties as half joins the ROC
staircase by straight segments, the randomized tests of
[§8.1.2](#812-the-neymanpearson-lemma).

</details>

### 8.2.3 Base Rates

The Neyman–Pearson criterion ignores how common targets are; the
operator looking at an alarm cannot.

#### Bayes' Rule for an Alarm

Let `π` be the *prior* probability, or base rate, of a target in a cell.
Bayes' rule ([§1.4.3](01-probability-born-rule.md#143-bayes-in-the-radar-what-an-alarm-means)) gives

    P(target | alarm) = P_d π / (P_d π + P_fa (1 − π)),

which `bayes_posterior(prior, p_d, p_fa)` evaluates. The denominator is
the total probability of an alarm, true plus false. When targets are rare,
false alarms, though individually rare, can outnumber true ones simply
because empty cells are so many. Medical screening has the same effect: a
99 %-accurate test for a disease one person in ten thousand has yields
mostly false positives.

**Example 8.15** (What an alarm means). `P_d = 0.9`, `P_fa = 10⁻⁶`, and
targets as rare per cell as false alarms, `π = 10⁻⁶`:

```text
--- Example 8.15: What an alarm means
P_d = 0.9, P_fa = 1e-6, prior 1e-06 per cell: P(target | alarm) = 0.4737
```

Fewer than half of the alarms are targets, from a detector that finds
90 % of targets and false-alarms once in a million cells: per cell, true
alarms occur at `0.9π` and false ones at nearly `π`.

#### Odds, Likelihood Ratios and Priors

In *odds*, `π/(1 − π)`, Bayes' rule is a product:

    posterior odds = (P_d / P_fa) × prior odds.

`P_d/P_fa` is the likelihood ratio of the event "alarm", the `Λ` of
[§8.1.2](#812-the-neymanpearson-lemma) applied to the detector's binary
output. The detector multiplies the odds by a fixed factor; the prior
decides where they start, a starting bet updated by evidence, as
[Chapter 10](10-bayesian-inference.md#101-bayes-theorem-for-parameters) develops.

**Example 8.16** (Posterior odds are likelihood ratio times prior odds).
The posterior for priors from `10⁻⁸` to `10⁻³`, checked against the odds
form:

```text
--- Example 8.16: Posterior odds are likelihood ratio times prior odds
likelihood ratio of an alarm P_d/P_fa = 900000
   prior      prior odds     posterior odds   P(target | alarm)
   1e-08    1.000e-08         0.0090        0.008920
   1e-07    1.000e-07         0.0900        0.082569
   1e-06    1.000e-06         0.9000        0.473684
   1e-05    1.000e-05         9.0001        0.900001
   1e-04    1.000e-04        90.0090        0.989012
   1e-03    1.001e-03       900.9009        0.998891
```

An alarm multiplies the odds by 900,000. From a prior of `10⁻⁸` that
reaches only 0.009, fewer than one target per hundred alarms; from
`10⁻⁴` the alarm is 99 % reliable. Hence radars confirm a detection on a
second look before starting a track, and a claimed rare effect must meet a
higher bar than an expected one.

#### Exercises

**Exercise 8.14.** Repeat the base-rate calculation of Example 8.15 with a
prior of `10⁻⁵` per cell.

<details><summary>Answer</summary>

`0.9 × 10⁻⁵/(0.9 × 10⁻⁵ + 10⁻⁶(1 − 10⁻⁵)) = 0.9000`. The answer depends on
the prior as much as on the detector.

</details>

**Exercise 8.15.** Every alarm is confirmed by a second, independent look
with the same `P_d = 0.9` and `P_fa = 10⁻⁶`. What is
`P(target | two alarms)` for a prior of `10⁻⁶`?

<details><summary>Answer</summary>

The pair has `P_d = 0.81` and `P_fa = 10⁻¹²`, a likelihood ratio of
`8.1 × 10¹¹`, and `P(target | two alarms) = 0.9999988`. Confirmation costs
19 % of the detections and removes almost every false track.

</details>

## 8.3 Composite Hypotheses: the GLRT and CFAR

Real null hypotheses leave parameters free. This sub chapter builds the
general-purpose test for that case, and finds that radar engineers had
invented it under another name.

### 8.3.1 Nuisance Parameters and the Generalized Likelihood Ratio

A *nuisance parameter* is one the test does not care about but cannot
ignore: the noise power when the question is whether a target is present,
the detector efficiency when the question is entanglement.

#### When the Noise Level Is Unknown

The threshold `T = −ln P_fa` is in units of the noise power. If the true
noise power is `σ²`, the cell's power under `H₀` is exponential with mean
`σ²`, and the fixed threshold gives `P_fa = e^{−T/σ²}`. Receivers warm up,
jammers switch on, and clutter can exceed the thermal noise by tens of
decibels in one range cell and be absent in the next (the radar
engineering book, §9.1.2).

**Example 8.17** (A fixed threshold under an unknown noise power). The
threshold set for unit noise at `10⁻⁶`, applied to six true noise powers,
each checked against `statkit.Exponential(σ²)`:

```text
--- Example 8.17: A fixed threshold under an unknown noise power
threshold fixed at T = 13.8155 (set for noise power 1, P_fa = 1e-6)
   true noise power       P_fa = exp(-T/sigma^2)
    0.5000 ( -3.01 dB)       1.000e-12
    0.7943 ( -1.00 dB)       2.795e-08
    1.0000 ( +0.00 dB)       1.000e-06
    1.2589 ( +1.00 dB)       1.714e-05
    2.0000 ( +3.01 dB)       1.000e-03
   10.0000 (+10.00 dB)       2.512e-01
```

A 1 dB rise in noise multiplies `P_fa` by 17; doubling the noise turns
`10⁻⁶` into its square root, `10⁻³`; 10 dB of clutter makes a quarter of
the cells alarm, while halving the noise makes the radar needlessly deaf.
Over the composite null "noise only, any power" the fixed threshold's
false-alarm probability approaches 1. A test is needed whose false-alarm
probability does not depend on the nuisance parameter.

#### The Generalized Likelihood Ratio

When a hypothesis leaves parameters free, the *generalized likelihood
ratio* (GLR) replaces them by their maximum-likelihood estimates under
each hypothesis:

    Λ_G(x) = max_{θ ∈ H₁} p(x; θ) / max_{θ ∈ H₀} p(x; θ).

The GLR test (GLRT) rejects when `Λ_G` is large. It is a recipe with no
general optimality guarantee, but it usually works well: a debate in
which each side tunes its story to the data as well as it can, and the
better fit wins by a wide enough margin.

Apply it to the radar's cell under test (CUT), power `x`, with `N`
*reference cells* `y_i` from neighbouring ranges, assumed to hold noise of
the same unknown power `σ²`. All are exponential; under `H₁` the CUT has
mean `σ²(1 + S)` with `S ≥ 0`. Write `Z = Σ y_i`.

*Under `H₀`* all `N + 1` cells have mean `σ²`. The log-likelihood
`−(N + 1) ln σ² − (x + Z)/σ²` is maximized at `σ̂² = (x + Z)/(N + 1)`,
with value `−(N + 1) ln σ̂² − (N + 1)`.

*Under `H₁`* the CUT has its own mean `m = σ²(1 + S)`, and
`−ln m − x/m − N ln σ² − Z/σ²` separates: `m̂ = x`, `σ̂² = Z/N`. These
satisfy the constraint `m ≥ σ²` when `x > Z/N`; otherwise the maximum is
on the boundary `S = 0` and `Λ_G = 1`.

Dividing the maxima, the factors `e^{−(N+1)}` cancel and, with `r = x/Z`,

    Λ_G = (x + Z)^{N+1} N^N / ((N + 1)^{N+1} x Z^N) = N^N/(N + 1)^{N+1} · (1 + r)^{N+1}/r.

Its logarithmic derivative `(N + 1)/(1 + r) − 1/r` is positive exactly
when `Nr > 1`, so above `r = 1/N`, where `Λ_G = 1`, the GLR increases with
`r`. The GLRT thresholds `r = x/Z`, that is

    x > α · Z/N:

compare the CUT with a multiple of its neighbours' average. That is
*cell-averaging CFAR* (constant false-alarm rate), which radar engineers
built from intuition long before anyone wrote it as a GLRT.

**Example 8.18** (The generalized likelihood ratio of a CFAR window). One
window with noise power 3.7 and a target of `S = 3`. The program maximizes
both log-likelihoods numerically with Nelder–Mead (the constraint built in
as `S = e^w`), compares with the closed form, and checks that `ln Λ_G` is
0 at `r = 1/N` and increasing above it:

```text
--- Example 8.18: The generalized likelihood ratio of a CFAR window
seeded window (seed 814): noise power 3.7, target S = 3, N = 16
  cut x = 15.3683, sum of references Z = 33.9322
  r = x/Z = 0.45291  (N r = 7.2466 > 1, so S_hat > 0)
  MLEs: H0 sigma^2 = (x + Z)/(N + 1) = 2.9000 (numerical 2.9000); H1 sigma^2 = Z/N = 2.1208 (numerical 2.1208)
  GLR: numerical maximization 28.206184; closed form N^N/(N+1)^(N+1) (1+r)^(N+1)/r = 28.206184
```

The numerical maxima reproduce the analytic estimates and the GLR. The
noise power is estimated from all 17 cells (2.90, pulled up by the
target) and from the 16 reference cells (2.12); the true 3.7 never
enters.

#### Wilks's Theorem and Its Limits

A threshold needs the statistic's law under `H₀`. *Wilks's theorem*
(Wilks 1938) gives a general answer: if the data are many independent
observations of a regular model, the true parameter is an interior
point of the parameter space, and `H₁` frees `k` more parameters, then
under `H₀`

    2 ln Λ_G → χ²_k

as the sample grows. Near its peak every log-likelihood is a parabola
whose curvature is the Fisher information of [§7.1.1](07-cramer-rao.md#711-the-score-and-its-variance), and the drop from
the summit to a point a Gaussian distance away is half a squared
Gaussian. [§9.3.1](09-confidence-intervals.md#931-the-likelihood-ratio-interval) uses the theorem to build likelihood intervals.

The CFAR problem breaks two of its conditions. `S = 0` lies on the
*boundary* of `S ≥ 0`; in regular problems the estimate then sits on the
boundary half the time and the limit is a 50:50 mixture of 0 and `χ²₁`
(Chernoff 1954). Worse, only *one* observation, the CUT, carries
information about `S`. More reference cells sharpen the noise estimate but
never the evidence about the target, so there is no parabola to converge
to.

**Example 8.19** (Wilks's theorem and where it fails). The exact size of
"`2 ln Λ_G > 3.8415`" (the 95 % point of `χ²₁`) for the qubit test of
`p = ½` against a free `p`, by a binomial sum, and for the CFAR window,
where `P(r > r_c) = E[e^{−r_c Z}] = (1 + r_c)^{−N}`, checked by quadrature
over the gamma law of `Z` and by 400,000 simulated windows:

```text
--- Example 8.19: Wilks's theorem and where it fails
Wilks: 2 ln GLR ~ chi^2_1 under H0, so 2 ln GLR > 3.8415 should have size 0.05
  qubit, H0: p = 1/2,   50 shots: exact size 0.0649
  qubit, H0: p = 1/2, 1000 shots: exact size 0.0537
  CFAR window, H0: S = 0 (one cell under test):
    N =    4: P(2 ln GLR = 0) = 0.5904, exact size 0.0191
    N =   16: P(2 ln GLR = 0) = 0.6209, exact size 0.0139
    N =   64: P(2 ln GLR = 0) = 0.6293, exact size 0.0127
    N -> infinity: size exp(-u_c) = 0.0122; chi^2_1 says 0.05, a 50:50 chi^2 mixture 0.025
    Monte Carlo, N = 16, 400000 windows (seed 815): size 0.0139
```

For the qubit, Wilks works: the size approaches 0.05 as the shots grow,
up to the wobble of discrete counts. For CFAR it fails both ways. The
statistic is zero 62 % of the time, not 50 %, because the CUT is a skewed
exponential, not a Gaussian. The exact size, 0.0139 at `N = 16`, is far
below both the `χ²₁` value 0.05 and Chernoff's 0.025. As `N → ∞`,
`Nr → u = x/σ²`, a unit exponential, and `2 ln Λ_G → 2(u − 1 − ln u)`,
with tail 0.0122: a limit exists, but it is not chi-square. When an exact
null law is available, use it.

#### Exercises

**Exercise 8.16.** Derive the GLR for a cell under test and `N` reference
cells, all exponential, with unknown noise power and unknown `S ≥ 0`, and
show that the GLRT is CA-CFAR.

<details><summary>Answer</summary>

Under `H₀`, `σ̂² = (x + Z)/(N + 1)` with `Z = Σy_i`. Under `H₁`,
`σ̂² = Z/N` and `σ̂²(1 + Ŝ) = x` when `x > Z/N`. The ratio of maximized
likelihoods is a constant times `(1 + r)^{N+1}/r` with `r = x/Z`, whose
logarithmic derivative `(N + 1)/(1 + r) − 1/r` is positive exactly when
`Nr > 1`. So the GLRT thresholds `r`: `x > αZ/N`.

</details>

**Exercise 8.17.** A fixed threshold is set for `10⁻⁶` in unit noise, and
the noise rises by 1 dB. What is the false-alarm probability, and what
general rule does it follow?

<details><summary>Answer</summary>

`e^{−13.8155/10^{0.1}} = 1.714 × 10⁻⁵`, 17.1 times the design. A noise
power `σ²` turns `P_fa` into `P_fa^{1/σ²}`.

</details>

### 8.3.2 CA-CFAR as the GLRT

This GLRT has a property no general GLRT promises: its false-alarm
probability is exact and free of the nuisance parameter.

#### A Threshold That Scales with the Noise

Given the reference sum `Z`, a noise-only CUT crosses `αZ/N` with
probability `exp(−αZ/(Nσ²))`. `Z`, a sum of `N` exponentials, is
Gamma(`N`, `σ²`) ([§2.3.1](02-counting-noise.md#231-gaussian-chi-square-and-gamma-laws)), with `E[e^{−sZ}] = (1 + sσ²)^{−N}`; at
`s = α/(Nσ²)`,

    P_fa = E[exp(−αZ/(Nσ²))] = (1 + α/N)^{−N},     α = N(P_fa^{−1/N} − 1).

The noise power has cancelled. The reason is scale invariance: the test
compares two powers, so scaling every cell changes no decision, and a test
blind to the scale cannot have a false-alarm rate that depends on it. A
thermostat set to "20 °C" fails when moved to Antarctica; one set to "two
degrees warmer than the hallway" keeps working.

The module's `ca_cfar_alpha(n_ref, p_fa)` is the multiplier and
`CACFAR(n_ref)` the test, on data `(cut, ref)`:

```python
class CACFAR(Test):
    def __init__(self, n_ref):
        self.n_ref = n_ref

    def statistic(self, data):
        cut, ref = data
        return np.asarray(cut) / np.mean(ref, axis=-1)

    def threshold(self, p_fa):
        return ca_cfar_alpha(self.n_ref, p_fa)
```

**Example 8.20** (CA-CFAR holds its false-alarm rate). THEORY.md's run
(seed 803): 200,000 windows with noise power drawn log-uniformly over
40 dB, tested at `10⁻³`; the quietest and loudest quarters (below −10 dB
and above +10 dB) are also tested with the fixed threshold `ln 10³`. The
`10⁻⁶` design is checked by conditional Monte Carlo ([§4.3.3](04-monte-carlo.md#433-importance-sampling-at-work-and-where-it-fails)),
averaging the exact conditional tail `exp(−αZ/N)` over 100,000 gamma
draws:

```text
--- Example 8.20: CA-CFAR holds its false-alarm rate
alpha(1e-6) = 16 (P_fa^(-1/16) - 1) = 21.9420  (known noise: ln 1e6 = 13.8155)
direct Monte Carlo, 200000 cells with noise power spread over 40 dB (seed 803): P_fa = 0.00097 (design 1e-3)
  cells below -10 dB: CA-CFAR 0.00088, fixed threshold ln 1e3 0.00000
  cells above +10 dB: CA-CFAR 0.00098, fixed threshold ln 1e3 0.77318
conditional Monte Carlo E[exp(-alpha Z/N)], 1e5 gamma draws: P_fa = 1.054e-06 (design 1e-6)
```

At `10⁻⁶` the multiplier is 21.94, against 13.82 for a radar that knew
the noise. Over 40 dB the CA-CFAR holds 0.00097, within its standard
error of the design, in the quiet and the loud cells alike; the fixed
threshold never alarms in the quiet cells and alarms in 77 % of the loud
ones. The conditional estimate at `10⁻⁶` is within its standard error
from `10⁵` draws; direct counting would need about `10⁸` cells.

#### The Price of Not Knowing

The CFAR's noise estimate is itself noisy: when `Z/N` happens to be low
the threshold drops and false alarms rise, so the multiplier must be
larger on average to compensate, and the target pays. For a Swerling 1
target the CUT is exponential with mean `σ²(1 + S)`, and the same
averaging, with `α` replaced by `α/(1 + S)`, gives

    P_d = (1 + α/(N(1 + S)))^{−N},     1 + S = (P_fa^{−1/N} − 1)/(P_d^{−1/N} − 1).

The extra SNR needed over the known-noise detector is the *CFAR loss*,
the price of a nuisance parameter in decibels.

**Example 8.21** (The price of not knowing the noise power). The required
SNR for `P_d = 0.9` at `10⁻⁶` for four window sizes, each closed form
checked against a numerical root, and 200,000 simulated targets at the
`N = 16` value:

```text
--- Example 8.21: The price of not knowing the noise power
Swerling 1, P_d = 0.9, P_fa = 1e-6: known noise 21.14 dB
     N    alpha      required SNR (dB)   CFAR loss (dB)
     8    36.9873         25.41              4.27
    16    21.9420         23.15              2.01
    32    17.2776         22.11              0.97
    64    15.4200         21.62              0.48
Monte Carlo at 23.15 dB, N = 16, 200000 windows (seed 816): P_d = 0.8998
```

Sixteen reference cells cost 2.01 dB: 23.15 dB instead of 21.14 dB.
Doubling `N` roughly halves the loss, which is close to the threshold
excess `α/ln(1/P_fa)` (the radar engineering book, §9.3.1). Long windows
are cheap in loss but likelier to straddle a clutter edge or hold a second
target, the masking that the order-statistic CFAR of [§5.3.3](05-order-statistics.md#533-order-statistic-cfar) resists.

#### One Window at a Time

`CACFAR` is a `Test` like any other: its statistic is vectorized for
Monte Carlo work, but `decide` takes one window, a cell under test with
its reference cells, and returns one verdict.

**Example 8.22** (One window at a time). Four windows with constant
reference levels, then the course's own check: 100,000 windows with noise
spread over 40 dB (seed 5) at a design of `10⁻²`:

```text
--- Example 8.22: One window at a time
CACFAR(16).threshold(1e-6) = 21.9420
  cut 30.0, reference level 1.0: statistic  30.00, decide -> True
  cut 20.0, reference level 1.0: statistic  20.00, decide -> False
  cut 30.0, reference level 2.0: statistic  15.00, decide -> False
  cut 60.0, reference level 2.0: statistic  30.00, decide -> True
100000 windows, noise spread over 40 dB (seed 5): P_fa at design 1e-2 = 0.00974
```

A CUT of 30 beside references at level 1 crosses `21.94 × 1`; a CUT of 20
does not. Double the references and 30 is no longer a target, because the
threshold doubles with the noise; scale CUT and references together, to
60 and 2, and the verdict is that of 30 and 1: scale invariance in four
lines. The measured 0.00974 is within its standard error of `10⁻²`.

#### Exercises

**Exercise 8.18.** Compute the CA-CFAR multiplier for `N = 32` at
`10⁻⁶`, the SNR a Swerling 1 target then needs for `P_d = 0.9`, and the
CFAR loss.

<details><summary>Answer</summary>

`α = 32(10^{6/32} − 1) = 17.278`. The target needs 22.11 dB, a loss of
0.97 dB, about half that of `N = 16`.

</details>

**Exercise 8.19.** At a clutter edge the reference cells are 3 dB quieter
than a noise-only cell under test. With the `N = 16`, `10⁻⁶` multiplier,
what is the false-alarm probability? Check it by conditional Monte Carlo.

<details><summary>Answer</summary>

`Z ~ Gamma(16, ½)` in units of the CUT's noise, so
`P_fa = (1 + α/(2N))^{−N} = 2.353 × 10⁻⁴`, 235 times the design; 200,000
gamma draws agree. CFAR's guarantee holds only if the reference cells
share the CUT's noise power.

</details>

## 8.4 Significance in Physics: Bell Tests and Looking Elsewhere

Physics quotes significance in "sigma": a p-value converted to the number
of Gaussian standard deviations with the same one-sided tail (five sigma
is `p = 2.87 × 10⁻⁷`). This sub chapter tests two such claims, a Bell
violation and a bump found by scanning a map, and finds the honest p-value
far larger than the naive one in both.

### 8.4.1 The Naive Analysis of a Bell Test

A Bell experiment is a hypothesis test whose null is not one probability
law but every law a local hidden-variable theory could produce.

#### CHSH as a Hypothesis Test

Alice and Bob each receive one particle of an entangled pair, choose one
of two settings (`a` or `a′`, `b` or `b′`), and record `±1`. The
correlation `E_ij` of a setting pair is the mean of the product `AB`, and

    S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′) = Σ c_ij E_ij,    c = (+1, −1, +1, +1).

Any local model obeys `|S| ≤ 2`: every assignment of predetermined answers
makes the four products combine to `±2` (the quantum mechanics book,
§12.4.2). A singlet at the optimal angles reaches `2√2`, with Bob's sign
flipped to make `S` positive. A singlet mixed with white noise has
*visibility* `V < 1`, each signed correlation `c_ij E_ij = V/√2`, and
`S = 2√2 V`: for the running experiment `V = 0.9`, `S = 2.546`.

The test is `H₀`: "some local model, `S ≤ 2`" against `H₁`: "no local
model". The null is composite in the extreme: it holds every local model,
including one built by an adversary who knows the analysis.

The naive analysis treats each setting pair as an independent coin. A
`±1` product with mean `E` has variance `1 − E²`, so `Ê_ij`, the mean of
`n_ij` products, has variance `(1 − E_ij²)/n_ij`, and

    Ŝ = Σ c_ij Ê_ij,     SE = √(Σ (1 − Ê_ij²)/n_ij),     z = (Ŝ − 2)/SE,

with the p-value from the Gaussian tail. `chsh_estimate(data)` returns
`(Ŝ, SE)`; the data are, per trial, the index 0–3 of the setting pair and
the product `AB`.

**Example 8.23** (The naive analysis of a CHSH run). THEORY.md's run
(seed 804): 1000 trials, each with a setting pair drawn uniformly at
random and a product that is `+1` with probability `(1 + c_ij E)/2`:

```text
--- Example 8.23: The naive analysis of a CHSH run
singlet, visibility V = 0.9: each |E| = V/sqrt2 = 0.6364, S = 2 sqrt2 V = 2.5456
1000 trials, settings drawn at random (seed 804)
  (a, b) : n = 232, E_hat = +0.7069
  (a, b'): n = 235, E_hat = -0.5574
  (a', b): n = 250, E_hat = +0.6480
  (a',b'): n = 283, E_hat = +0.5689
S_hat = 2.481 +- 0.099; naive z = 4.86, Gaussian p = 5.8e-07
```

`Ŝ = 2.481 ± 0.099` lies 4.86 standard errors above the local bound, and
the Gaussian tail makes that `p = 5.8 × 10⁻⁷`: nearly a five-sigma
rejection of local realism from a thousand pairs.

#### The Standard Error Is Right

With `n_ij ≈ n/4` and `E_ij² = V²/2`,

    Var Ŝ ≈ 4 · (1 − V²/2)/(n/4) = 16 (1 − V²/2)/n,

a standard error of 0.0976 for `V = 0.9` and `n = 1000`.

**Example 8.24** (The naive standard error is right). The whole
experiment repeated 2000 times with the same generator:

```text
--- Example 8.24: The naive standard error is right
2000 repeated experiments: mean S_hat = 2.545, sd = 0.0981 (sqrt(16 (1 - V^2/2)/n) = 0.0976)
fraction of experiments with S_hat > 2: 1.0000
```

The mean is the true 2.546 and the spread, 0.0981, matches 0.0976 within
the sampling error of a standard deviation from 2000 runs (plus a little
from the random `n_ij`). Every run found `Ŝ > 2`. As an estimate with an
error bar the naive analysis is sound. What fails is the step from the
error bar to a p-value.

#### Exercises

**Exercise 8.20.** Derive `Var Ŝ = 16(1 − V²/2)/n` for a singlet of
visibility `V`, with exactly `n/4` trials per setting pair.

<details><summary>Answer</summary>

Each `Ê_ij` averages `n/4` independent `±1` products with mean `E_ij`, so
`Var Ê_ij = (1 − E_ij²)/(n/4)`. Signs do not change variances and the
four estimates are independent: `Var Ŝ = 4 · 4(1 − V²/2)/n`, using
`E_ij² = V²/2`.

</details>

**Exercise 8.21.** What visibility does a singlet source need to violate
the CHSH inequality at all, and why can more trials not compensate for a
lower one?

<details><summary>Answer</summary>

`2√2 V > 2` needs `V > 1/√2 = 0.7071`. Below it the true `S` is at most 2,
and a correctly sized test rejects no more often than its false-alarm
probability, however large `n`: more trials only sharpen an `S` that does
not exceed the bound.

</details>

### 8.4.2 A Test Valid for Every Local Model

The naive p-value assumes what the null does not grant: independent,
identically distributed trials, and a Gaussian tail five standard deviations out. [§3.3.1](03-limit-theorems.md#331-the-normal-approximation-in-the-tail) showed that the central limit theorem controls
the *absolute* error of a probability, useless for a tail of `10⁻⁷`: the
sum forgets the shape of its parts in the bulk, but the tail is where it
remembers. And a local model may have a *memory*, choosing its hidden
variables for trial `k` from every earlier setting and outcome.

#### Random Settings and a Bound per Trial

The robust analysis draws the setting pair afresh and uniformly at random
on every trial and scores it

    X_k = 4 c_ij A_k B_k.

Averaged over the random pair, `X_k` has mean
`Σ_ij ¼ · 4 c_ij A_i B_j = Σ c_ij A_i B_j`, the CHSH combination of the
answers the model holds ready. At trial `k` a local model may use the
whole past to choose those answers, but it cannot know which pair will be
drawn. Given the past its answers are a mixture of the sixteen
deterministic strategies, each with CHSH value `±2`, so

    E[X_k | past] ≤ 2  for every local model, memory included,

and `X_k` always lies in `[−4, 4]`. The running sum `Σ(X_k − 2)` is a
*supermartingale*: whatever has happened, it is expected to drift down or
stay put at each step, like a gambler's fortune in an unfavourable game.

**Example 8.25** (Every local strategy averages at most 2 per trial). The
sixteen deterministic strategies, each averaged over the four setting
pairs, and the quantum mean:

```text
--- Example 8.25: Every local strategy averages at most 2 per trial
16 deterministic local strategies (A, A', B, B'): E[X] over random settings takes the values [-2.0, 2.0], 8 of each
quantum (V = 0.9): E[X] = sum_ij c_ij E_ij = 2.5456
X_k = 4 c_ij A_k B_k lies in [-4, 4]: range 8
```

Every strategy averages exactly `±2`, eight of each, so no mixture, and
no memory choosing mixtures trial by trial, averages more than 2. The
singlet averages 2.546. `CHSHTest`'s statistic is the average score `X̄`.

#### Hoeffding's Inequality

For a sum of steps confined to an interval of length 8 whose conditional
means never exceed 2, the Azuma–Hoeffding inequality (Hoeffding 1963;
extended to martingales by Azuma 1967) bounds the tail with no other assumption:

    P(X̄ ≥ 2 + t) ≤ exp(−2n t²/8²) = exp(−n t²/32).

It comes from the exponential-moment argument of [§3.3.2](03-limit-theorems.md#332-chernoffs-bound-and-the-rate-function): exponentiate, apply
Markov's inequality, and bound the moment generating function of each
step, which a bounded variable cannot make heavy-tailed. It is a p-value
valid for every local model at once, and setting it to `p_fa` gives the
threshold `X̄ > 2 + √(32 ln(1/p_fa)/n)`, returned by
`CHSHTest(n_trials).threshold(p_fa)`; `p_value(data)` is the bound.

**Example 8.26** (Hoeffding's test on the same run). The trials of
Example 8.23 analysed with `CHSHTest`. To check validity, the program also
computes the *exact* probability that the local strategy `A = B = +1`,
which sits at `S = 2`, crosses the `10⁻³` threshold: it scores `+4` on
three pairs and `−4` on `(a, b′)`, so `X̄` is a function of a
Binomial(1000, ¼) count:

```text
--- Example 8.26: Hoeffding's test on the same run
memory-robust statistic X_bar = 2.472; Hoeffding p <= 9.5e-04
thresholds 2 + sqrt(32 ln(1/p)/n): p = 1e-3 -> 2.470; 5 sigma (2.87e-7) -> 2.694
decide(p_fa = 1e-3): True; decide(p_fa = 2.87e-7): False
ratio of the Hoeffding to the Gaussian p-value: 1625
local strategy A = B = +1 (S = 2): exact P(X_bar > 2.470) = 5.6e-06 <= 1e-3
```

The robust statistic, 2.472, barely clears the `10⁻³` threshold of 2.470:
the run rejects local realism at `p ≤ 9.5 × 10⁻⁴`, against every local
model, memory included; five sigma would need `X̄ > 2.694`. The honest
p-value is 1625 times the naive one. For `A = B = +1` the bound is
conservative, `5.6 × 10⁻⁶` against the promised `10⁻³`, because it must
also cover cleverer models; it holds for all of them, and the naive
p-value for none. The naive error bar was right; its p-value borrowed a
Gaussian tail and independent trials from a null that promised neither. Loophole-free Bell
experiments analyse their data in this spirit (Hensen et al. 2015).

#### The Price of Robustness

Both analyses need `n ∝ 1/(S − 2)²`, but Hoeffding's constant is larger
because it uses only the range of `X_k`, not its variance.

**Example 8.27** (The price of robustness). The smallest number of trials
each analysis needs for `p = 10⁻³` if `S = 2√2 V` exactly:

```text
--- Example 8.27: The price of robustness
trials needed to reject local realism at p = 1e-3 if S = 2 sqrt2 V exactly
    V       S      naive (z = 3.09)   Hoeffding
   0.8   2.2627       1506             3203
   0.9   2.5456        306              743
   1.0   2.8284        112              323
```

The robust test needs 2.1 to 2.9 times as many trials: 743 instead of 306
at `V = 0.9`. At `V = 0.8`, where `S − 2` is only 0.26, thousands are
needed either way. The factor is the price of a guarantee against an
adversary with a memory.

#### Exercises

**Exercise 8.22.** How many trials does the Hoeffding test need to reach
`p ≤ 2.87 × 10⁻⁷` (five sigma) if `S = 2√2 × 0.9` exactly? When would the
naive analysis claim five sigma?

<details><summary>Answer</summary>

`n ≥ 32 ln(1/p)/(S − 2)² = 1620`. The naive
`z = (S − 2)/√(16(1 − V²/2)/n)` reaches 5 at `n = 800`, about half as
many.

</details>

**Exercise 8.23.** For the local strategy `A = B = +1`, compute the exact
probability that `X̄` exceeds the five-sigma threshold 2.694 in 1000
trials.

<details><summary>Answer</summary>

`X̄ = 4(1 − 2K/n)` with `K ~ Binomial(1000, ¼)` the number of `(a, b′)`
trials, so `X̄ > 2.694` needs `K ≤ 163`: probability `2.0 × 10⁻¹¹`, four
orders of magnitude below `2.87 × 10⁻⁷`. The bound is loose for this
model; it is valid for all.

</details>

### 8.4.3 Looking Elsewhere

A threshold designed for one test is applied to many.

#### Many Cells, One Threshold

A pulse-Doppler radar's range–Doppler map (the radar engineering book,
§8.3.3), here 32 Doppler filters by 1000 range cells, is 32,000 tests per
dwell. The probability that at least one noise cell crosses is

    1 − (1 − P_fa)^m ≈ 1 − e^{−m P_fa} ≤ m P_fa,

the last being the *Bonferroni* bound. `look_elsewhere(p_local, m)`
evaluates `1 − (1 − p)^m` with `log1p` and `expm1`, so that a `p` of
`10⁻⁷` is not lost when added to 1 (the computational-physics book,
§1.2.2).

**Example 8.28** (Many cells, one threshold). The probability of a false
alarm per dwell at `10⁻⁶`, three ways, and 2000 simulated noise-only
dwells (seed 808, as in the notebook):

```text
--- Example 8.28: Many cells, one threshold
32 Doppler x 1000 range cells = 32000 tests per dwell, P_fa = 1e-6 per cell
P(at least one false alarm per dwell) = 1 - (1 - P_fa)^m = 0.0315; Poisson 1 - exp(-m P_fa) = 0.0315; Bonferroni m P_fa = 0.0320
simulation of 2000 noise-only dwells (seed 808): 0.0275
```

One dwell in 32 raises a false alarm, though each cell's probability is
one in a million; the simulation is about one standard error (0.0039)
below it.
The operator sees a false-alarm *rate*: `P_fa` times the cells tested per
second.

#### Local and Global Significance

The p-value of the most significant of `m` tests, computed as if it were
the only one, is its *local* p-value; the chance that *some* test does as
well by luck is the *global* p-value, `1 − (1 − p)^m`. Ignoring the
difference is the Texas sharpshooter's method: fire at the barn, then
paint the target around the tightest cluster of holes.

**Example 8.29** (Local and global significance). A local five-sigma
excess, its global p-value for different numbers of tests, and the
Bonferroni bound:

```text
--- Example 8.29: Local and global significance
a local 5-sigma excess, p = 2.867e-07
        m      global p     Bonferroni m p   global sigma
         1    2.8665e-07      2.8665e-07       5.00
       100    2.8665e-05      2.8665e-05       4.02
      1000    2.8661e-04      2.8665e-04       3.44
     32000    9.1309e-03      9.1729e-03       2.36
   1000000    2.4923e-01      2.8665e-01       0.68
over the 32000-cell map: global p = 0.0091 = 2.36 sigma
```

Five sigma among 100 tests is four sigma; among the map's 32,000 it is
2.36 sigma, almost one scan in a hundred; among a million it is nothing.
Bonferroni's `mp` is an upper bound, tight while small. A physicist who
scans a mass range must apply this trials factor; for correlated tests,
as in a continuous scan, Gross and Vitells (2010) show how to estimate
it. The radar's cure is to fix the tolerable false alarms per dwell first
and set the per-cell threshold from that (Exercise 8.24).

#### Exercises

**Exercise 8.24.** What `P_fa` per cell keeps the chance of any false alarm
in a 32,000-cell dwell at 1 %? How much does the threshold rise over the
`10⁻⁶` design?

<details><summary>Answer</summary>

`P_fa = 1 − 0.99^{1/32000} = 3.141 × 10⁻⁷`. The threshold rises from 13.82
to 14.97, by 0.35 dB: rarer false alarms are cheap (Example 8.2).

</details>

**Exercise 8.25.** The radar forms 10 maps per second at `10⁻⁶` per cell.
How many false alarms per hour does the operator see? How many
"three-sigma" cells does each noise-only map hold?

<details><summary>Answer</summary>

`32000 × 10 × 10⁻⁶ × 3600 = 1152` per hour, one every three seconds. A
three-sigma cell has local `p = 1.350 × 10⁻³`, so 43.2 are expected per
map, and the global p-value of the best is 1 to six decimals: from a scan
this size a three-sigma "hint" is not even a hint.

</details>

## Further reading

- J. Neyman and E. S. Pearson, *On the problem of the most efficient tests of statistical hypotheses*, Philosophical Transactions of the Royal Society A, 1933.
- E. L. Lehmann and J. P. Romano, *Testing Statistical Hypotheses*, 3rd ed., Springer, 2005.
- S. M. Kay, *Fundamentals of Statistical Signal Processing, Volume II: Detection Theory*, Prentice Hall, 1998.
- P. Swerling, *Probability of detection for fluctuating targets*, IRE Transactions on Information Theory, 1960.
- W. J. Albersheim, *A closed-form approximation to Robertson's detection characteristics*, Proceedings of the IEEE, 1981.
- S. S. Wilks, *The large-sample distribution of the likelihood ratio for testing composite hypotheses*, Annals of Mathematical Statistics, 1938.
- H. Chernoff, *On the distribution of the likelihood ratio*, Annals of Mathematical Statistics, 1954.
- W. Hoeffding, *Probability inequalities for sums of bounded random variables*, Journal of the American Statistical Association, 1963.
- K. Azuma, *Weighted sums of certain dependent random variables*, Tôhoku Mathematical Journal, 1967.
- B. Hensen et al., *Loophole-free Bell inequality violation using electron spins separated by 1.3 kilometres*, Nature, 2015.
- E. Gross and O. Vitells, *Trial factors for the look elsewhere effect in high energy physics*, European Physical Journal C, 2010.
