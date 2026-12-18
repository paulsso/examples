# Chapter 1 — Probability, Random Variables and Born's Rule

Two experiments run through this book. In the first, a physicist prepares
a spin-½ particle, a qubit, in the same state again and again, measures it
along a chosen axis, and writes down `+1` or `−1`. In the second, a
pulse-Doppler radar records a complex number from each of its range cells:
mostly receiver noise, now and then the echo of an aircraft. Neither record
can be predicted shot by shot. Quantum mechanics says only how often each
outcome occurs, and thermal noise is random by nature. Every question this
book asks of the two data sets, from "what is the state of the qubit?" to
"is there a target in cell 4217?", is a question about probabilities, and
this chapter builds the language in which such questions are asked.

It starts from three axioms (Kolmogorov 1933) and derives from them
complements and unions, conditional probability, independence, the law of
total probability and Bayes' theorem. It then introduces random variables,
distribution functions, densities, means and variances, and the rule for
changing variables, with its Jacobian. These tools turn the two experiments
into probability laws. Receiver noise becomes a pair of Gaussian
quadratures, with a Rayleigh envelope, an exponential power and a threshold
for a false-alarm probability of `10⁻⁶` that follows in one line. Born's
rule becomes a law on two points, a loaded coin whose bias is set by an
angle on the Bloch sphere. The chapter ends with two places where intuition
fails: summing over the outcomes of a measurement that was never made gives
the wrong answer in quantum mechanics, and an excellent radar detector
raises alarms that are real only half the time.

After the chapter you can set up a probability space, condition on what
you have observed, transform a density correctly, compute Born
probabilities from a Bloch vector, set a detection threshold, and say what
an alarm means. Every number is printed and checked by the chapter's
program, `book/examples/ch01.py`, through the course module `statkit.py`;
the notebook `notebooks/ch01-probability-born-rule.ipynb` plots what is
described here in words. [Chapter 2](02-counting-noise.md) builds the distributions of counting and
noise on this foundation, and the likelihood ratio met here in Bayes'
theorem becomes the optimal detector of [Chapter 8](08-detection.md) and the engine of
Bayesian inference in [Chapter 10](10-bayesian-inference.md).

## 1.1 Probability as Bookkeeping

Probability spreads a fixed amount of "mass", one unit, over the possible
outcomes of an experiment. This sub chapter states the rules of that
bookkeeping and derives the tools that follow from them.

### 1.1.1 Sample Spaces, Events and Kolmogorov's Axioms

Before a probability can be computed, the experiment must be described:
what can happen, and which statements about it get a probability.

#### Outcomes and Events

The *sample space* `Ω` is the set of all possible outcomes of an
experiment. Measure the running qubit three times along `z` and an outcome
is a string such as `+−+`; `Ω` has `2³ = 8` of them. Draw one complex noise
sample from a radar receiver and an outcome is a point `(I, Q)` of the
plane, so `Ω = ℝ²`. An *event* is a set of outcomes, a statement that is
true or false once the experiment has run. "At least two of the three shots
were up" is the event `{+++, ++−, +−+, −++}`; "the noise power exceeds
13.8" is the region outside a circle of radius `√13.8`.

Logic becomes set algebra. "A or B" is the union `A ∪ B`, "A and B" the
intersection `A ∩ B`, "not A" the complement `Aᶜ`. Events are *disjoint*
when `A ∩ B = ∅`: they cannot both happen.

Picture `Ω` as a tray and probability as one kilogram of sand spread over
it. The probability of an event is the mass of sand over that region. Sand
can be piled on single points (a discrete law, such as the eight strings)
or smeared out thinly (a continuous law, such as noise in the plane), but
the total is one kilogram, no region holds a negative amount, and the mass
over two non-overlapping regions is the sum of their masses. Those three
statements are, almost word for word, the axioms.

**Example 1.1** (Three shots of the running qubit). The running qubit
gives `+1` along `z` with probability `p = 0.75`
([§1.4.1](#141-borns-rule-as-a-probability-law) explains why). The shots
are independent ([§1.1.2](#112-conditioning-independence-and-bayes-theorem)),
so a string with `k` ups has mass `pᵏ(1 − p)^{3−k}`. The program lists the
eight outcomes, checks that their masses add to one, and sums the event
"at least two ups":

```text
--- Example 1.1: Three shots of the running qubit
p = P(up along z) = 0.7500; three independent shots
  outcome   ups   probability
  +++        3    0.421875
  ++-        2    0.140625
  +-+        2    0.140625
  +--        1    0.046875
  -++        2    0.140625
  -+-        1    0.046875
  --+        1    0.046875
  ---        0    0.015625
total 1.000000; P(at least two ups) = 0.843750
```

The event carries `0.421875 + 3 × 0.140625 = 0.84375 = 27/32`, which the
program also checks against `3p²(1 − p) + p³` and SciPy's binomial law. The
number of ups in `N` shots is binomial ([Chapter 2](02-counting-noise.md)); here the point is that
the probability of an event is the sum of the masses of its outcomes.

#### The Three Axioms

A *probability space* is a triple `(Ω, 𝓕, P)`: the sample space `Ω`; a
collection `𝓕` of subsets, the events, that contains `Ω` and is closed
under complement and countable union (a *σ-algebra*); and a function `P`
on the events with

    P(A) ≥ 0,     P(Ω) = 1,     P(A₁ ∪ A₂ ∪ …) = P(A₁) + P(A₂) + …

for pairwise disjoint `Aᵢ` (*countable additivity*). `P` is a *measure*
of total mass one. Everything else is derived:

- **Complement.** `A` and `Aᶜ` are disjoint with union `Ω`, so
  `P(Aᶜ) = 1 − P(A)`, and `P(∅) = 0`.
- **Monotonicity.** If `A ⊂ B`, then `P(B) = P(A) + P(B \ A) ≥ P(A)`.
- **Inclusion–exclusion.** Splitting `A ∪ B` and `B` into disjoint pieces,

      P(A ∪ B) = P(A) + P(B) − P(A ∩ B):

  the intersection was counted twice. Dropping it gives the *union bound*
  `P(A ∪ B) ≤ P(A) + P(B)`.
- **Continuity.** If events grow, `A₁ ⊂ A₂ ⊂ …`, then `P(Aₙ) → P(∪Aₙ)`:
  write the union as the disjoint rings `A₁, A₂ \ A₁, …`, whose partial
  sums are `P(Aₙ)`. If events shrink, `P(Bₙ) → P(∩Bₙ)`. This is what
  lets us pass to limits. For instance "no false alarm in the first `n`
  cells" has probability `(1 − p)ⁿ`, which tends to 0, so "no false alarm
  ever" has probability 0.

Why specify `𝓕` at all, rather than calling every subset an event? On a
continuous sample space, such as the phase of a noise sample on
`[0, 2π)`, no rotation-invariant probability can be given to every subset:
Vitali's classic construction produces a set whose countably many rotated
copies tile the circle, so countable additivity would need a number `x`
with `x + x + … = 1`. The σ-algebra holds the sets that can be measured
consistently. It contains everything this book writes down, and you can
usually forget it.

The complement rule is the most used trick in the book. "At least one"
events are unions of many pieces; their complements, "none", are single
intersections, and intersections of independent events are products.

**Example 1.2** (At least one false alarm in a scan). A radar compares each
of `N` cells with a threshold that noise alone crosses with the
*false-alarm probability* `p = P_fa = 10⁻⁶`. With independent cells, "no
false alarm" has probability `(1 − p)^N` and "at least one" is its
complement. The program compares it with the union bound `Np` and with
`1 − e^{−Np}`:

```text
--- Example 1.2: At least one false alarm in a scan
P_fa = 1e-06 per cell, cells independent
  cells N    P(at least one) = 1 - (1-p)^N   union bound N p   1 - e^(-N p)
         10  9.999955e-06                    1e-05             9.99995e-06
       1000  0.0009995007                    0.001             0.0009995002
    1000000  0.6321207                       1                 0.6321206
    3000000  0.950213                        3                 0.9502129
two cells by inclusion-exclusion: 2p - p^2 = 1.999999e-06
```

For ten cells the union bound is nearly exact, because two false alarms in
one scan almost never happen. For `10⁶` cells it says 1, and for three
million it says 3, no bound at all. The truth for one scan is 0.6321207: a
radar testing a million cells at `P_fa = 10⁻⁶` false-alarms in 63 % of its
scans. The program evaluates `1 − (1 − p)^N` as `−expm1(N log1p(−p))`,
since forming `1 − p` and then subtracting from 1 would cancel most
significant digits (the computational-physics book, §1.2). `Rayleigh.cdf`
and `Exponential.cdf` use `-np.expm1` for the same reason.

#### Exercises

**Exercise 1.1.** For three `z` shots of the running qubit, find the
probability of exactly one up.

<details><summary>Answer</summary>

The event `{+−−, −+−, −−+}` has `3 × 0.046875 = 0.140625`. With "no ups"
(0.015625) and "at least two" (0.84375) it partitions `Ω`, and the three
probabilities add to one.

</details>

**Exercise 1.2.** Derive inclusion–exclusion for three events,

    P(A ∪ B ∪ C) = P(A) + P(B) + P(C) − P(AB) − P(AC) − P(BC) + P(ABC),

with `AB = A ∩ B`, and check it on three independent cells with
false-alarm probability `p`.

<details><summary>Answer</summary>

Apply the two-event rule to `(A ∪ B) ∪ C`, then to `(A ∪ B) ∩ C =
AC ∪ BC`, whose intersection is `ABC`. For independent cells the right side
is `3p − 3p² + p³ = 1 − (1 − p)³`, which the program checks at `p = 10⁻⁶`.

</details>

**Exercise 1.3.** Why does the union bound of Example 1.2 stop being
useful when `Np` approaches 1?

<details><summary>Answer</summary>

It counts a scan with two false alarms twice, one with three alarms three
times, and so on. When `Np ≪ 1` such scans are rare; when `Np ≈ 1` they
are common (the number of alarms is nearly Poisson with mean 1, [Chapter 2](02-counting-noise.md))
and the bound overshoots.

</details>

### 1.1.2 Conditioning, Independence and Bayes' Theorem

Information changes probabilities. This section defines how, and derives
the two results that carry most of statistical inference: the law of total
probability and Bayes' theorem.

#### Conditional Probability

Learning that `B` occurred makes every outcome outside `B` impossible: the
sand there is swept away, and what is left over `B` is rescaled to one
kilogram. That is the *conditional probability*

    P(A | B) = P(A ∩ B) / P(B),     P(B) > 0.

`P(· | B)` obeys the axioms on the new sample space `B`. Rearranged, the
definition is the *multiplication rule* `P(A ∩ B) = P(A | B) P(B)`.

**Example 1.3** (Conditioning on at least two ups). Of the three shots of
Example 1.1 we are told only that at least two were up. The probability
that the first was up is the mass of `{+++, ++−, +−+}` over that of the
condition:

```text
--- Example 1.3: Conditioning on at least two ups
P(first up and at least two ups) = 0.703125
P(first up | at least two ups) = 0.703125/0.843750 = 0.8333333  (unconditioned: 0.7500)
```

The answer, `5/6`, exceeds 0.75 because the condition favours strings with
many ups. The numerator is `p(1 − (1 − p)²)`: given a first up, at least
one of the other two must be up.

#### Independence

Events are *independent* when knowing one does not change the probability
of the other, `P(A | B) = P(A)`, or symmetrically

    P(A ∩ B) = P(A) P(B).

*Mutual independence* of several events requires the product rule for every
sub-collection; pairwise independence is not enough (Exercise 1.4). In
physics independence is an assumption about the apparatus (repeated
preparations do not influence each other; noise in two cells comes from
different instants of a white process), and the simplest test is to compare
a joint frequency with the product of the marginal ones.

**Example 1.4** (Independent quadratures, dependent envelope). A noise
sample is `z = I + iQ`. The program draws `10⁶` samples with
`statkit.complex_noise(rng, n)` (seed 103; their law is derived in
[§1.3.1](#131-complex-noise-and-the-rayleigh-envelope)):

```text
--- Example 1.4: Independent quadratures, dependent envelope
1000000 samples of complex_noise (seed 103)
  P(I > 0, Q > 0) = 0.2498   P(I > 0) P(Q > 0) = 0.2497   theory 1/4
  P(|I| > 1) = 0.1575 (erfc 1 = 0.1573)   P(|z| > 1) = 0.3677 (e^-1 = 0.3679)
  P(|I| > 1 and |z| > 1) = 0.1575   product of marginals 0.0579
```

The signs of `I` and `Q` are independent: the joint frequency matches the
product within its standard error of 0.0004. The envelope `|z| =
√(I² + Q²)` and `I` are not: `{|I| > 1}` is a subset of `{|z| > 1}`, so
the joint probability is `P(|I| > 1)`, nearly three times the product.

#### Total Probability and Bayes' Theorem

Let `H₁, H₂, …` *partition* `Ω`: disjoint, with one always occurring.
Think of them as causes, "the source prepared state 1" or "the cell holds a
target". Any event `D` is the disjoint union of the pieces `D ∩ Hᵢ`, so

    P(D) = Σᵢ P(D | Hᵢ) P(Hᵢ),

the *law of total probability*: the probability of the data under each
cause, averaged over the causes. Writing `P(H ∩ D)` in both orders and
dividing by `P(D)` reverses the conditioning,

    P(H | D) = P(D | H) P(H) / P(D),

*Bayes' theorem*. `P(H)` is the *prior*, `P(D | H)` the *likelihood* and
`P(H | D)` the *posterior*. For two hypotheses, dividing the two versions
cancels `P(D)` and leaves the *odds form*:

    P(H₁ | D)/P(H₀ | D) = Λ(D) · P(H₁)/P(H₀),     Λ(D) = P(D | H₁)/P(D | H₀).

Evidence is a multiplier: the posterior odds are the prior odds times the
*likelihood ratio* `Λ`, which carries everything the data say about the two
hypotheses. A probability is recovered as `odds/(1 + odds)`.

**Example 1.5** (A source with two settings). A qubit source secretly
flips a biased coin before every shot: with probability 0.3 it prepares
`+z`, the north pole of the Bloch sphere, and with 0.7 the running qubit.
The experimenter measures along `x`. With the Born probabilities of
[§1.4.1](#141-borns-rule-as-a-probability-law):

```text
--- Example 1.5: A source with two settings
setting +z with probability 0.3, the running qubit with 0.7
  P(+x | +z) = 0.5000000   P(+x | r) = 0.9330127
  total probability: P(+x) = 0.3 x 0.5000 + 0.7 x 0.9330127 = 0.80310889
  mixed Bloch vector (0.6062178, 0.0, 0.65): (1 + r.x)/2 = 0.80310889
  P(+z) = 0.825
```

The fourth line is a second method: quantum mechanics describes such a
source by the averaged Bloch vector, a *mixed state* (the quantum mechanics
book, §8.3.2), and Born's rule, linear in the Bloch vector, gives the same
number. The law of total probability works here because the coin is a
classical event that really happened on every shot.
[§1.4.2](#142-outcomes-that-were-not-measured) shows what fails when the
"causes" are the outcomes of a quantum measurement never made.

**Example 1.6** (Which setting? Bayes and the odds). One shot gives `+x`.
How likely is the `+z` setting? The program uses Bayes' theorem, the odds
form, and the module's `bayes_posterior(prior, p_d, p_fa)`, which is
`p_d·prior/(p_d·prior + p_fa·(1 − prior))`, Bayes' theorem for two
hypotheses in the language of detection:

```text
--- Example 1.6: Which setting? Bayes and the odds
P(setting +z | +x) = 0.15/0.8031089 = 0.1867742
likelihood ratio 0.5358984 x prior odds 0.4285714 = posterior odds 0.2296707
```

`+x` is likelier under the other setting (0.933 against 0.5), so the
likelihood ratio for `+z` is 0.536 and the probability falls from 0.3 to
0.187. With "target" and "noise" for the settings, the same arithmetic
decides what a radar alarm means in
[§1.4.3](#143-bayes-in-the-radar-what-an-alarm-means), and [Chapter 8](08-detection.md) makes
the likelihood ratio the optimal detector.

#### Exercises

**Exercise 1.4.** Measure the running qubit twice along `y`, where
`P(+1) = ½`. Let `A` = "first up", `B` = "second up", `C` = "both the
same". Show that the events are pairwise but not mutually independent.

<details><summary>Answer</summary>

Each has probability ½, and each pairwise intersection is the outcome `++`,
of probability ¼ = ½ · ½. But `A ∩ B ∩ C` is also `++`, of probability ¼,
not `P(A)P(B)P(C) = 0.125`. Any two of the events determine the third.

</details>

**Exercise 1.5.** From Example 1.4, find `P(|I| > 1 | |z| > 1)` and
`P(|z| > 1 | |I| > 1)`.

<details><summary>Answer</summary>

`erfc(1)/e⁻¹ = 0.4275836`, and exactly 1, since `|z| ≥ |I|`. Conditional
probabilities are not symmetric; Bayes' theorem converts one into the
other.

</details>

**Exercise 1.6.** In Example 1.5, what is `P(−x)`? If the shot gives `−x`,
what is the probability of the `+z` setting?

<details><summary>Answer</summary>

`P(−x) = 0.19689111`. The likelihoods of `−x` are 0.5 and `0.0669873`, a
ratio of 7.46 for `+z`, and `P(+z | −x) = 0.15/0.19689111 = 0.7618424`. A
rare outcome under one hypothesis is strong evidence for the other.

</details>

**Exercise 1.7.** The source keeps its setting for two shots, and both give
`+x`. Find the likelihood ratio and the posterior of the `+z` setting. A
colleague says the likelihood `P(+x | +z) = 0.5` is "the probability that
the setting was `+z`". Correct him.

<details><summary>Answer</summary>

Given the setting the shots are independent, so the likelihoods square:
`Λ = 0.5²/0.9330127² = 0.2871871`, and the posterior is 0.1095916. Each
independent observation multiplies the odds, so log-likelihood ratios add.
The colleague confuses `P(D | H) = 0.5` with `P(H | D) = 0.187`
(Example 1.6), the prosecutor's fallacy;
[§1.4.3](#143-bayes-in-the-radar-what-an-alarm-means) has a radar version.

</details>

## 1.2 Random Variables and Their Laws

Experiments produce numbers: a `±1` outcome, a count, a voltage, a power.
This sub chapter attaches numbers to outcomes, describes their laws by
distribution functions and densities, summarizes them by means and
variances, and shows how a law changes when the number is transformed, the
step where hand-made probability code most often goes wrong.

### 1.2.1 Random Variables, Distribution Functions and Densities

A random variable is the number an experiment reports; its law, the way
the unit of mass is spread over the real line, is what this book estimates,
tests and bounds.

#### Random Variables and Distribution Functions

A *random variable* is a function `X: Ω → ℝ`: the qubit outcome `±1`, the
number of ups in three shots, the voltage `I`, the power `I² + Q²`. The
function is a fixed rule; the randomness is in the outcome it is applied
to. (The technical condition, *measurability*, is that `{X ≤ x}` be an
event for every `x`.) The *distribution function* (cdf)

    F(x) = P(X ≤ x)

moves the sand onto the real line: `F(x)` is the mass at or left of `x`.
From the axioms, `F` is non-decreasing, runs from 0 at `−∞` to 1 at `+∞`,
and is continuous from the right, and `P(a < X ≤ b) = F(b) − F(a)`. The
*survival function* `S(x) = 1 − F(x) = P(X > x)` is the tail, which is what
thresholds and false alarms are about.

A *discrete* random variable takes countably many values `xₖ` with masses
`pₖ = P(X = xₖ)`, its *probability mass function* (pmf), and its cdf is a
staircase. The module's `BornOutcomes(bloch, axis)` is the simplest case, a
law on the two points `±1`. All the laws of `statkit` share the interface
of the abstract base class `Distribution` (`pdf`, `cdf`, `sf`, `sample`,
`mean`, `var`), and for a discrete law `pdf` returns the mass function, as
does `pmf`. The cdf of the qubit outcome is two steps:

```python
def cdf(self, x):
    x = np.asarray(x, float)
    return np.where(x < -1, 0.0, np.where(x < 1, 1.0 - self.p, 1.0))
```

**Example 1.7** (The outcome of one shot as a random variable). The
program evaluates the mass function and the cdf of `BornOutcomes(r, z)` at
six points and checks that each jump of the cdf equals the mass there:

```text
--- Example 1.7: The outcome of one shot as a random variable
BornOutcomes(r, z):
  x         -2.0   -1.0    0.0    0.5    1.0    2.0
  pmf       0.00   0.25   0.00   0.00   0.75   0.00
  cdf       0.00   0.25   0.25   0.25   1.00   1.00
```

The cdf jumps by 0.25 at `−1`, stays flat where there is no mass, and jumps
by 0.75 at `+1`. At a jump it takes the upper value, since `X ≤ −1`
includes `X = −1`.

#### Densities

A *continuous* random variable has no mass at any single point; its sand is
smeared out, and the *probability density function* (pdf) `p(x)` is the
thickness of the smear, the mass per unit length:

    p(x) = F′(x),     P(a < X ≤ b) = ∫_a^b p(x) dx.

A density is not a probability. It has units of one over the units of `x`
(per volt, per watt), it can exceed 1, and only its integrals are
probabilities: `P(x < X ≤ x + dx) ≈ p(x) dx`, the form to keep in mind for
[§1.2.3](#123-change-of-variables).

The envelope `|z|` of the course's receiver noise has the *Rayleigh* law,
derived in [§1.3.1](#131-complex-noise-and-the-rayleigh-envelope): with
`σ² = ½` per quadrature,

    F(r) = 1 − e^{−r²},     p(r) = (r/σ²) e^{−r²/(2σ²)} = 2r e^{−r²},     r ≥ 0.

**Example 1.8** (The Rayleigh distribution function and density). The
program computes `P(0.5 < |z| ≤ 1)` from `statkit.Rayleigh(1/√2).cdf` and
by integrating its density, differentiates the cdf numerically, and
evaluates the density at its peak:

```text
--- Example 1.8: The Rayleigh distribution function and density
Rayleigh(sigma = 1/sqrt 2): F(r) = 1 - e^(-r^2)
  P(0.5 < |z| <= 1) = F(1) - F(0.5) = 0.4109213;  integral of p over (0.5, 1] = 0.4109213
  dF/dr at 0.7 (central difference) = 0.8576770;  p(0.7) = 0.8576770
  mode at r = sigma = 0.7071068, p(sigma) = 0.8577639
```

Both routes give `e^{−0.25} − e^{−1}`, and the derivative of the cdf is the
density. The density peaks at `r = σ`, where the derivative of
`r e^{−r²/(2σ²)}` vanishes. The most probable envelope is `σ`, although the
most probable point of the `(I, Q)` plane is the origin;
[§1.3.1](#131-complex-noise-and-the-rayleigh-envelope) explains why.

#### Exercises

**Exercise 1.8.** The noise power `|z|²` has the cdf `1 − e^{−x}`
([§1.3.2](#132-moments-power-and-thresholds)). Find its median and the
probability that it exceeds its mean of 1.

<details><summary>Answer</summary>

`1 − e^{−m} = ½` gives `m = ln 2 = 0.6931472` (`Exponential(1).ppf(0.5)`),
and `P(|z|² > 1) = e⁻¹ = 0.3678794`. The long right tail pulls the mean
above the median; only 37 % of noise samples exceed the mean power.

</details>

**Exercise 1.9.** Show that a continuous random variable has `P(X = x) = 0`
for every `x`. Why must code that thresholds `BornOutcomes` samples care
whether it uses `<` or `≤`, while code that thresholds noise power need
not?

<details><summary>Answer</summary>

`{X = x}` lies in `{x − h < X ≤ x}`, of probability `F(x) − F(x − h) → 0`
when `F` is continuous. The two-point law has `P(X < 1) = 0.25` but
`P(X ≤ 1) = 1`, so the choice decides whether the ups are counted. Hitting
a continuous threshold exactly has probability zero.

</details>

### 1.2.2 Expectation and Variance

Two numbers, the centre and the spread, summarize a law, and the rules for
sums are the first step toward the limit theorems of [Chapter 3](03-limit-theorems.md).

#### Mean and Variance

The *expectation*, or *mean*, is the probability-weighted average,

    E X = Σₖ xₖ pₖ  (discrete),     E X = ∫ x p(x) dx  (continuous),

the *centre of mass* of the sand: the point where a ruler carrying it would
balance. It need not be a possible value. For a function,
`E g(X) = ∫ g(x) p(x) dx`, without needing the law of `g(X)`. Expectation
is *linear*, `E(aX + bY) = a E X + b E Y`, for any random variables,
independent or not.

The *variance* is the mean square deviation from the mean,

    Var X = E(X − E X)² = E X² − (E X)²,

the moment of inertia of the sand about its centre of mass (the second form
is the parallel-axis theorem). Its square root, the *standard deviation*,
has the units of `X` and is the typical size of a deviation;
`Var(aX + b) = a² Var X`. The higher *central moments*
`μₖ = E(X − E X)ᵏ` measure asymmetry (`k = 3`) and the weight of the tails
(`k = 4`); `μ₄` also sets the statistical error of an estimated variance
(Example 1.16).

For the `±1` outcome with `P(+1) = p`, the mean is `2p − 1` and, since
`X² = 1`, the variance is `1 − (2p − 1)² = 4p(1 − p)`. Born's rule gives
`p = (1 + r·n)/2`, so the mean is `r·n`, the projection of the Bloch vector
on the axis.

**Example 1.9** (Mean and variance of one shot). The program compares the
module's `mean()` and `var()` with the sums over the two outcomes:

```text
--- Example 1.9: Mean and variance of one shot
basis   p          mean 2p-1   sum x p(x)   var 1-(r.n)^2   sum x^2 p(x) - mean^2
  z     0.7500000  +0.5000000  +0.5000000   0.7500000       0.7500000
  x     0.9330127  +0.8660254  +0.8660254   0.2500000       0.2500000
  y     0.5000000  +0.0000000  +0.0000000   1.0000000       1.0000000
```

The means are the components of the Bloch vector, `(r_z, r_x, r_y) =
(0.5, 0.866, 0)`: the Bloch vector *is* the vector of spin expectation
values (the quantum mechanics book, §8.3.1), so measuring means is
measuring the state. The `x` outcome, nearly along the Bloch vector, is the
most predictable; the `y` outcome is a fair coin with the maximal
variance 1.

#### Sums of Independent Variables

For independent `X` and `Y` the joint density is the product of the
marginal ones, the double integral separates, and `E(XY) = E X · E Y`.
Expanding the square,

    Var(X + Y) = Var X + Var Y + 2 Cov(X, Y),     Cov(X, Y) = E(XY) − E X E Y,

and the *covariance* vanishes. Independent variances add; standard
deviations do not. The number `k` of ups in `N` shots is a sum of `N`
*indicators* (1 on up, 0 on down), each of mean `p` and variance
`p(1 − p)`, so

    E k = Np,     sd(k) = √(Np(1 − p)).

The count grows like `N` and its spread like `√N`, so the fraction `k/N`
wanders by `√(p(1 − p)/N)` about `p`. [Chapter 3](03-limit-theorems.md) turns this into the law of
large numbers, the reason a poll of a thousand voters works.

**Example 1.10** (Counting ups: variances add). The program repeats a run
of 1000 shots 2000 times in each basis (seed 105) and compares the mean and
standard deviation of the counts with `Np` and `√(Np(1 − p))`:

```text
--- Example 1.10: Counting ups: variances add
2000 runs of 1000 shots per basis (seed 105)
basis   N p      sd sqrt(N p (1-p))   mean count   sd of counts
  z      750.0   13.69                 750.16      13.68
  x      933.0    7.91                 933.09       7.74
  y      500.0   15.81                 500.15      15.49
```

Every entry is within three standard errors of the prediction. Remember
13.69, 7.91 and 15.81: they judge a single run in
[§1.4.1](#141-borns-rule-as-a-probability-law).

#### Exercises

**Exercise 1.10.** Show that the mean noise power is `E|z|² = 2σ²` using
linearity only. Is independence of `I` and `Q` needed?

<details><summary>Answer</summary>

`E(I² + Q²) = E I² + E Q² = 2σ²`, which is 1 for the course's noise.
Linearity holds for any random variables, so no.

</details>

**Exercise 1.11.** Write the `±1` outcome as `X = 2U − 1`, with `U` the
indicator of up, and derive `Var X = 4p(1 − p)`. For which `p` is a count's
variance `Np(1 − p)` largest, and what is its standard deviation there for
1000 shots?

<details><summary>Answer</summary>

`Var(2U − 1) = 4 Var U = 4p(1 − p)`. The maximum is at `p = ½`, the `y`
basis, with standard deviation `√250 = 15.81`. Fair coins are the hardest
to pin down.

</details>

**Exercise 1.12.** In Example 1.10 the standard deviation of the `x` counts
is 7.74 against 7.91. A sample standard deviation from `M` roughly Gaussian
values has a standard error of about `sd/√(2(M − 1))`. Is the difference
significant?

<details><summary>Answer</summary>

`7.91/√3998 = 0.125`, so the difference of 0.17 is 1.4 standard errors. A
deviation at least that large, either way, occurs in about 18 % of
experiments: not significant.

</details>

### 1.2.3 Change of Variables

Physics constantly transforms random variables: amplitude to power, power
to decibels, Cartesian to polar. The new law follows from one principle:
probability is conserved, interval by interval.

#### One-to-One Maps and the Missing Jacobian

Let `Y = g(X)` with `g` increasing. `{Y ≤ y}` is the same event as
`{X ≤ g⁻¹(y)}`, so `F_Y(y) = F_X(g⁻¹(y))`, and the chain rule gives

    p_Y(y) = p_X(x) |dx/dy|,     x = g⁻¹(y),

with the absolute value covering decreasing `g`. The map moves the sand of
an interval `dx` onto an interval `dy`, and the mass `p_X dx` must equal
`p_Y dy`: where the map stretches, the sand thins. The factor `|dx/dy|` is
the *Jacobian*. For the power `P = r²`, `|dr/dP| = 1/(2√P)` and

    p(P) = p_R(√P)/(2√P) = (1/(2σ²)) e^{−P/(2σ²)},

an exponential law with mean `2σ² = 1`. The factor `r` of the Rayleigh
density cancels the Jacobian, which is why noise power is so simple. Tails
need no Jacobian at all: `{P > T} = {r > √T}` as events.

Now the bug this section exists to prevent: substituting `r = √P` into the
Rayleigh density and forgetting `|dr/dP|`. The result, `2√P e^{−P}`, has a
plausible shape and is not a density:

    ∫₀^∞ p_R(√P) dP = ∫₀^∞ p_R(r) 2r dr = 2 E r = √(2π) σ,

which is `√π = 1.7724539` for `σ = 1/√2`, or equivalently
`Γ(3/2)(2σ²)^{3/2}/σ²`. The same bug hides in histograms. Squaring the bin
edges of an envelope histogram turns equal widths `Δr` into widths
`ΔP ≈ 2r Δr`; code that keeps the heights, instead of dividing them by
`ΔP/Δr`, makes exactly the error of the formula.

**Example 1.11** (The missing Jacobian). The program checks the transformed
density against `Exponential(1).pdf` on 2000 points, integrates both
versions, and makes the histogram error on the `10⁶` envelopes of seed 103:

```text
--- Example 1.11: The missing Jacobian
total mass of p_R(sqrt P) without the Jacobian: 1.7724539 (sqrt(pi) = 1.7724539, 2 E|z| = 1.7724539)
with |dr/dP| = 1/(2 sqrt P): 1.0000000
histogram of the 10^6 envelopes (80 bins on [0, 4]) moved to P = r^2:
  bin heights kept: mass 1.7715;  heights x dr/dP: mass 1.0000
```

The histogram with kept heights has mass 1.7715, exactly twice its binned
mean envelope and equal to `√π` within binning and sampling error. A quick
test for any transformed density or histogram: integrate it. If the answer
is not 1, a Jacobian is missing.

#### Maps That Are Not One-to-One

If several `x` map to one `y`, their masses add:

    p_Y(y) = Σ_{x: g(x) = y} p_X(x)/|g′(x)|.

For `Y = I²`, with `I` Gaussian of mean 0, variance ½ and density
`e^{−x²}/√π` ([§1.3.1](#131-complex-noise-and-the-rayleigh-envelope)), both
`±√y` map to `y` with `|g′| = 2√y`, so

    p_Y(y) = 2 (e^{−y}/√π)/(2√y) = e^{−y}/√(πy),     y > 0,

the *chi-square law with one degree of freedom*, scaled by ½. It is
infinite at 0, where both branches pile up, yet it integrates to one.

**Example 1.12** (A map that is not one-to-one: one quadrature squared).
The program compares the two-branch formula with SciPy, measures
`P(I² > 1)` on the seed-103 samples, and convolves two such densities to
get the density of `I² + Q²` at 1:

```text
--- Example 1.12: A map that is not one-to-one: one quadrature squared
Y = I^2, I ~ N(0, 1/2): two branches x = +-sqrt(y), p_Y(y) = e^(-y)/sqrt(pi y)
  y     two-branch formula   chi-square(1 dof, scale 1/2)
  0.1   1.61434226           1.61434226
  0.5   0.48394145           0.48394145
  1     0.20755375           0.20755375
  2     0.05399097           0.05399097
  P(I^2 > 1) = erfc(1) = 0.1572992; simulated (seed 103) 0.1575
  density of I^2 + Q^2 at 1 by convolution: 0.3678794 (e^-1 = 0.3678794)
```

`P(I² > 1) = P(|I| > 1) = erfc(1)` is the value of Example 1.4. The density
of a sum of independent variables is the convolution of their densities;
for `I² + Q²` at `P` it is `e^{−P}(1/π)∫₀^P dy/√(y(P − y)) = e^{−P}`,
because the integral is `π` for every `P`. The power is exponential, by a
second route.

#### Exercises

**Exercise 1.13.** Find the density of the power in decibels,
`L = 10 log₁₀ P`, for Exponential(1) power. Where does it peak, and what
are `P(L > 10 dB)` and `P(L < −30 dB)`?

<details><summary>Answer</summary>

With `c = 10/ln 10`, `P = e^{L/c}` and `dP/dL = P/c`, so
`p_L(L) = (1/c) e^{L/c} exp(−e^{L/c})`, peaking at `L = 0 dB`.
`P(L > 10) = e^{−10} = 4.54 × 10⁻⁵`, one sample in 22,026, and
`P(L < −30) = 1 − e^{−0.001} = 0.0009995`: on the dB scale the law is
skewed toward deep fades.

</details>

**Exercise 1.14.** Show that without the Jacobian the power "density" has
mass `√(2π) σ` for any `σ`. What do its units tell you?

<details><summary>Answer</summary>

`∫ p_R(√P) dP = 2 E r = 2σ√(π/2) = √(2π) σ`, 2.5066283 for `σ = 1`. `p_R`
has units of 1/volt, so `p_R(√P) dP` has units of volt: the missing
`|dr/dP|`, in volt per watt, is what makes it a pure number.

</details>

**Exercise 1.15.** Let `U` be uniform on `[0, 1)`. Show that `−ln(1 − U)`
is Exponential(1) and `√(−ln(1 − U))` is Rayleigh with `σ = 1/√2`.

<details><summary>Answer</summary>

`P(−ln(1 − U) > x) = P(U > 1 − e^{−x}) = e^{−x}`, and then
`P(√(−ln(1 − U)) > r) = e^{−r²}`. `Rayleigh.sample` returns
`self.ppf(rng.random(n))` with `ppf(u) = σ√(−2 ln(1 − u))`: the
inverse-transform method of [Chapter 4](04-monte-carlo.md).

</details>

## 1.3 From I/Q Noise to the Rayleigh Envelope

The radar of this book is a coherent receiver that delivers a complex
sample `z = I + iQ` for every range cell and pulse; with no target, the
sample is pure receiver noise. This sub chapter applies
[§1.2](#12-random-variables-and-their-laws) to that noise: from two
Gaussian quadratures to the uniform phase, the Rayleigh envelope and the
exponential power, and from the power to the threshold that sets the
false-alarm probability.

### 1.3.1 Complex Noise and the Rayleigh Envelope

The derivation is the radar engineering book's §4.2.1, redone as a change
of variables in two dimensions, in this book's convention for the noise
power.

#### The Gaussian Quadratures

A random variable is *Gaussian* (*normal*) with mean `μ` and variance `σ²`,
written `N(μ, σ²)`, when its density is

    p(x) = (1/√(2πσ²)) e^{−(x − μ)²/(2σ²)}.

Thermal noise is Gaussian because it is the sum of the tiny voltages of
very many independent electrons, and such sums forget the shape of their
parts (the central limit theorem of [Chapter 3](03-limit-theorems.md)). The receiver mixes the
noise down with a cosine and a sine of the carrier and gets two such
voltages, `I` and `Q`, independent, of mean zero and equal variance.

**Convention.** This book, like `statkit`, normalizes the noise to *unit
total power*:

    E|z|² = E I² + E Q² = 2σ² = 1,     σ² = ½ per quadrature.

The radar engineering book sets the variance per quadrature to 1, so its
noise power is 2. Thresholds in units of the per-quadrature `σ`, such as
5.2565σ, are the same in both books (Exercise 1.17). The module draws the
noise with

```python
def complex_noise(rng, n, power=1.0) -> np.ndarray:
    return math.sqrt(power / 2) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
```

all `n` real parts first, then all `n` imaginary parts, so a seed fixes the
samples.

The joint density

    p(I, Q) = (1/(2πσ²)) e^{−(I² + Q²)/(2σ²)}

depends only on the distance from the origin, so multiplying `z` by
`e^{iα}` leaves the law unchanged: the noise is *circular* and has no
preferred phase. Hence `E z² = E I² − E Q² + 2i E(IQ) = 0`. The second
moment `E|z|²` is the power, while `E z²` detects any gain imbalance or
correlation between the channels.

**Example 1.13** (Circular complex Gaussian noise). The program measures
the moments of the `10⁶` samples of seed 103:

```text
--- Example 1.13: Circular complex Gaussian noise
1000000 samples of complex_noise (seed 103), power 1
  mean I = -0.0010  mean Q = +0.0003
  var I = 0.4998  var Q = 0.4992  (sigma^2 = 0.5)  E[IQ] = +0.0004
  E|z|^2 = 0.9989  |E z^2| = 0.0011
```

Each number lies within three standard errors of its expected value. The
standard error of a mean of `n` values is `sd/√n`, here 0.0007; that of a
Gaussian sample variance is `σ²√(2/n)`, also 0.0007; and each part of
`E z²` has a standard error of 0.001, so 0.0011 is what perfectly circular
noise gives. A receiver with unequal channel gains would fail this test.

#### Polar Coordinates and the Jacobian Determinant

A detector looks at the length of the phasor, the *envelope* `r = |z|`, or
its square. To find their laws, change to polar coordinates,
`I = r cos φ`, `Q = r sin φ`. In several dimensions the rule of
[§1.2.3](#123-change-of-variables) keeps its form, with the *Jacobian
determinant*, the factor by which the map changes small areas:

    p_{U,V}(u, v) = p_{X,Y}(x(u, v), y(u, v)) · |det ∂(x, y)/∂(u, v)|.

For polar coordinates `det [[cos φ, −r sin φ], [sin φ, r cos φ]] = r`, the
familiar `dI dQ = r dr dφ`, so

    p(r, φ) = (r/(2πσ²)) e^{−r²/(2σ²)},     r ≥ 0,  0 ≤ φ < 2π.

Integrating out the phase gives the Rayleigh density,

    p(r) = (r/σ²) e^{−r²/(2σ²)},     P(r > a) = e^{−a²/(2σ²)}.

The factor `r` is the circumference of a ring. The joint density is
largest at the origin, but there is one way to be at the origin and a whole
circle of ways to be at distance `r`; so the envelope density vanishes at
0 and peaks at `σ` (Example 1.8). The envelope is the length of a random
walk of two steps, one along `I` and one along `Q`: both would have to be
nearly zero to end near the start.

**Example 1.14** (The polar Jacobian). The program differentiates the polar
map numerically, integrates the joint density over the phase and over
everything, and compares `statkit.Rayleigh(1/√2).pdf` with SciPy:

```text
--- Example 1.14: The polar Jacobian
(r, phi) -> (r cos phi, r sin phi) at r = 0.8, phi = 1.1: |det J| = 0.80000000
integral of p(r, phi) over phi at r = 0.7: 0.85767695;  Rayleigh p(0.7) = 0.85767695
integral of p(r, phi) over both: 1.00000000
statkit.Rayleigh(1/sqrt 2).pdf vs scipy.stats.rayleigh on [0, 6]: max relative difference < 1e-13: True
```

The determinant is `r`, the phase marginal is the module's density, and the
joint density has unit mass.

#### The Phase Is Uniform and Independent

`p(r, φ)` is a function of `r` times the constant `1/(2π)`. A joint density
that factorizes means independence (the product rule of
[§1.1.2](#112-conditioning-independence-and-bayes-theorem) holds for every
pair of intervals), and the constant factor means the phase is uniform on
`[0, 2π)`. A large noise sample says nothing about its phase. This is
circularity again, in polar coordinates.

**Example 1.15** (The phase is uniform and independent of the envelope).
The program sorts the `10⁶` samples into eight phase sectors and measures,
in each, the fraction of samples and the fraction with envelope above 1:

```text
--- Example 1.15: The phase is uniform and independent of the envelope
sector (rad)        fraction   P(|z| > 1 | sector)
  [-3.142, -2.356)  0.1251     0.3702
  [-2.356, -1.571)  0.1252     0.3663
  [-1.571, -0.785)  0.1246     0.3670
  [-0.785, +0.000)  0.1247     0.3686
  [+0.000, +0.785)  0.1252     0.3684
  [+0.785, +1.571)  0.1245     0.3668
  [+1.571, +2.356)  0.1257     0.3666
  [+2.356, +3.142)  0.1250     0.3675
theory: 1/8 = 0.1250 and e^-1 = 0.3679 in every sector
```

Each sector holds an eighth of the samples, and in each
`P(|z| > 1 | sector)` is `e⁻¹`, within three standard errors (0.0003 and
0.0014). With
sixteen comparisons the program allows four standard errors each, since one
honest number in sixteen beyond three is not rare.

#### Exercises

**Exercise 1.16.** Show from `p(r, φ)` that the phase is uniform and
independent of the envelope. With unit noise power, what is `P(|z| > 1)`?

<details><summary>Answer</summary>

`p(r, φ)` is a function of `r` times `1/(2π)`, so the two are independent
and `φ` is uniform. With `σ² = ½`, `P(|z| > a) = e^{−a²}`, and
`P(|z| > 1) = e⁻¹ = 0.3678794`, as Example 1.15 measures in every sector.

</details>

**Exercise 1.17.** In the radar engineering book's convention, `σ² = 1` per
quadrature. Find the mean and median envelope and the envelope threshold
for `P_fa = 10⁻⁶` there, in units of `σ`.

<details><summary>Answer</summary>

`Rayleigh(1)` has mean `√(π/2) = 1.253314` and median `√(2 ln 2) =
1.177410`. The threshold solves `e^{−a²/2} = 10⁻⁶`: `a = 5.2565`. Here,
`√(ln 10⁶) = 3.716922` with `σ = 1/√2` is again `5.2565σ`, because the
tail `e^{−(a/σ)²/2}` depends only on `a/σ`.

</details>

**Exercise 1.18.** A faulty receiver has `Var I = 0.6`, `Var Q = 0.4`,
still independent. Is the phase uniform? What is `E z²`?

<details><summary>Answer</summary>

No: the density depends on `I²/0.6 + Q²/0.4`, so phases near 0 and `π`
are favoured. `E z² = 0.6 − 0.4 = 0.2`. The program simulates it (seed
109) and finds 56.5 % of phases within 45° of the `I` axis, against 50 %
for circular noise.

</details>

### 1.3.2 Moments, Power and Thresholds

With the laws of the envelope and the power in hand, a radar engineer's
questions have answers: what a noise sample looks like, how often it
exceeds a level, and where to put the threshold.

#### Envelope Moments from a Million Samples

With `2σ² = 1`, the substitution `u = r²` turns `E rᵏ = ∫ rᵏ 2r e^{−r²} dr`
into `Γ(1 + k/2)`. The mean is `Γ(3/2) = σ√(π/2) = 0.886227`, `E r² = 1`
is the power, the variance is `(2 − π/2)σ² = 0.214602`, and the fourth
central moment, from the raw moments, is `μ₄ = 0.149449`. The median solves
`1 − e^{−m²} = ½`, so `m = √(ln 2) = 0.8325546`, below the mean because the
law is skewed right.

A simulated average is only as good as its error bar. The mean of `n`
values has standard error `sd/√n` ([§1.2.2](#122-expectation-and-variance)).
A sample variance has, for large `n`, standard error `√((μ₄ − σ_r⁴)/n)`,
with `σ_r²` the variance estimated; for a Gaussian this is the `σ²√(2/n)`
of Example 1.13.

**Example 1.16** (Envelope moments from a million samples). The program
computes the mean, variance and median of the `10⁶` envelopes of seed 103,
with three-standard-error tolerances, and `μ₄` by quadrature:

```text
--- Example 1.16: Envelope moments from a million samples
1000000 complex samples (seed 103), sigma^2 = 1/2 per quadrature:
  fourth central moment of the Rayleigh law (quadrature) mu4 = 0.149449
  mean |z| = 0.8857   (sigma sqrt(pi/2) = 0.886227; 3 s.e. = 0.0014)
  var |z|  = 0.2144   ((2 - pi/2) sigma^2 = 0.214602; 3 s.e. = 0.00096)
  median |z| = 0.8320   (sqrt(ln 2) = 0.8325546)
```

The mean is about one standard error low and the variance two thirds of
one; the median is within its standard error `1/(2p(m)√n)` ([Chapter 5](05-order-statistics.md)).

#### The Power Is Exponential

The power `|z|²` is exponential with mean 1 ([§1.2.3](#123-change-of-variables)):

    P(|z|² > x) = e^{−x},     E|z|² = 1,     Var |z|² = 1.

The exponential law is *memoryless*: `P(|z|² > x + y | |z|² > x) = e^{−y}`.
A sample that already exceeds 10 is as likely to exceed 12 as a fresh one
is to exceed 2. The tail falls by a factor 10 for every 2.3 units of power,
and that steady fall is what makes thresholds work. `|z|²/σ²`, a sum of two
squared standard Gaussians, is chi-square with two degrees of freedom.

**Example 1.17** (Noise power is exponential). The program measures the
`10⁶` simulated powers:

```text
--- Example 1.17: Noise power is exponential
  mean |z|^2 = 0.9989   (1; 3 s.e. = 0.0030)
  var |z|^2  = 0.9959   (1)
  level x        P(|z|^2 > x) simulated   e^(-x)
  1 (mean)       0.367665               0.367879
  ln 100         0.009871               0.010000
  ln 1e4         0.000095               0.000100
```

Every tail matches `e^{−x}` within two binomial standard errors
`√(p(1 − p)/n)`. The relative error grows as the probability shrinks: at
`10⁻²` the frequency is good to 1 %, at `10⁻⁴` it rests on 95 samples and
is good to 10 %.

#### A Threshold for a False-Alarm Probability

A *square-law detector* declares a target when the power exceeds `T`. With
noise alone this happens with the false-alarm probability, and the tail
inverts in one line:

    P_fa = e^{−T}     ⇔     T = ln(1/P_fa).

For `P_fa = 10⁻⁶`, `T = 13.8155`; an envelope detector uses
`√T = 3.716922`, the same test. In units of `σ = 1/√2` that is `5.2565σ`,
the number of the radar engineering book, §4.3.2. The module's
`Exponential(1).isf(1e-6)` and `Rayleigh(1/√2).isf(1e-6)` return the two
thresholds. Among a million noise samples the number of crossings is
binomial with mean 1, very nearly Poisson, `P(k) = e^{−1}/k!` ([Chapter 2](02-counting-noise.md)).

**Example 1.18** (A threshold for P_fa = 1e-6). The program computes the
thresholds, counts the crossings among the `10⁶` samples, and asks Poisson
whether the count is plausible:

```text
--- Example 1.18: A threshold for P_fa = 1e-6
power threshold T = ln 1e6 = 13.815511;  Exponential(1).isf(1e-6) = 13.815511
envelope threshold sqrt(T) = 3.716922 = 5.2565 sigma;  Rayleigh.isf(1e-6) = 3.716922
samples above T among the 1000000: 2 (expected 1)
Poisson(1): P(count >= 2) = 0.2642, P(count > 6) = 8.3e-05
```

Two crossings is unremarkable: a quarter of million-sample runs have two or
more. But a million samples cannot measure a probability of `10⁻⁶`; the
estimate is 0, 1, 2 or 3 in a million, with 100 % relative error. [Chapter 4](04-monte-carlo.md)
estimates such tails by importance sampling: fishing where the fish are,
and correcting for the bait.

#### Exercises

**Exercise 1.19.** Find the median of the Rayleigh envelope for unit noise
power and its ratio to the mean.

<details><summary>Answer</summary>

`1 − e^{−m²/(2σ²)} = ½` gives `m = σ√(2 ln 2) = √(ln 2) = 0.8325546`; the
ratio `√(2 ln 2)/√(π/2) = 0.9394` holds for every `σ`. A few target cells
barely move the median but pull the mean up, which is why noise-level
estimators built on order statistics are robust ([Chapter 5](05-order-statistics.md)).

</details>

**Exercise 1.20.** Find the power thresholds for `P_fa = 10⁻⁴` and `10⁻⁸`,
and the envelope threshold for `10⁻⁴`. How many dB does each factor of 100
in `P_fa` cost?

<details><summary>Answer</summary>

`T = 9.2103404` (`√T = 3.0348543`) and `18.4206807`. Each factor of 100
adds `ln 100 = 4.61` to `T`, that is `1.76 dB` from `10⁻⁴` to `10⁻⁶` and
`1.25 dB` from `10⁻⁶` to `10⁻⁸`. The threshold grows only like
`ln(1/P_fa)`, so rare false alarms are cheap.

</details>

**Exercise 1.21.** A brute-force simulation estimates `P_fa = 10⁻⁶` by the
fraction of `N` noise samples above `T`. Find its relative standard error
for `N = 10⁶` and `10⁸`.

<details><summary>Answer</summary>

`√(p(1 − p)/N)/p ≈ 1/√(Np)`: 1.0 and 0.1. The relative error depends only
on the expected number of crossings; 10 % needs about a hundred.

</details>

## 1.4 Born's Rule and the Limits of a Single Probability Space

Quantum mechanics hands statistics a probability law of unusual purity: no
unknown gains, just a state, an axis and Born's rule. This sub chapter
treats Born's rule as a probability law, shows where a single Kolmogorov
sample space stops describing quantum measurements, and ends at the radar
with the most practical use of Bayes' theorem in the book.

### 1.4.1 Born's Rule as a Probability Law

For a fixed axis, a qubit is a coin. Quantum mechanics supplies the rule
that sets the coin's bias.

#### States, Projectors and Probabilities

A qubit's state is a 2 × 2 *density matrix* `ρ`: Hermitian, of trace one,
with non-negative eigenvalues. Every such matrix is

    ρ = (1 + r·σ)/2,     σ = (σ_x, σ_y, σ_z),

with the Pauli matrices `σ` and a real *Bloch vector* `r`. The eigenvalues
of `ρ` are `(1 ± |r|)/2`, so they are non-negative exactly when `|r| ≤ 1`.
Pure states lie on the surface of the *Bloch ball*, mixed states inside
(the quantum mechanics book, §8.3.2). Measuring the spin along a unit
vector `n` has outcomes `±1` with *projectors* `Π_± = (1 ± n·σ)/2`, and
*Born's rule* (Born 1926), with `tr σᵢ = 0` and `tr σᵢσⱼ = 2δᵢⱼ`, gives

    P(±1) = tr(ρ Π_±) = (1 ± r·n)/2.

For a fixed axis this is an ordinary probability space on `{+1, −1}`, and
all of [§1.1](#11-probability-as-bookkeeping) applies. The module computes
it two independent ways: `born_probability(bloch, axis)` evaluates
`(1 + r·n)/2` after normalizing the axis, while `density_matrix` and
`projector` build the matrices from the tuple `PAULI`. The running qubit
has polar angle `θ = π/3` and azimuth `φ = 0`, so
`r = (sin θ cos φ, sin θ sin φ, cos θ) = (0.8660254, 0, 0.5)`, a pure
state.

**Example 1.19** (Born probabilities for the running qubit). The program
builds `ρ` and computes the probabilities along `z`, `x` and `y` from the
formula and from the traces:

```text
--- Example 1.19: Born probabilities for the running qubit
r = (0.8660254, 0.0000000, 0.5000000), |r| = 1.0000000
rho = [[0.7500000, 0.4330127], [0.4330127, 0.2500000]]  eigenvalues 0.0000000, 1.0000000
axis   (1 + r.n)/2   tr(rho Pi_+)   tr(rho Pi_-)
  z    0.7500000     0.7500000      0.2500000
  x    0.9330127     0.9330127      0.0669873
  y    0.5000000     0.5000000      0.5000000
```

`p_z = 0.75`, `p_x = (1 + sin 60°)/2 = 0.9330127` and `p_y = 0.5` are the
numbers used throughout the book. The diagonal of `ρ` holds the `z`
probabilities, the off-diagonal elements `r_x/2`; those off-diagonal
elements are where quantum mechanics departs from a classical mixture
([§1.4.2](#142-outcomes-that-were-not-measured)).

#### A Loaded Coin Whose Bias Is Geometry

`(1 + r·n)/2 = (1 + |r| cos Θ)/2`, with `Θ` the angle between `r` and `n`;
for a pure state, `cos²(Θ/2)`. Point the analyzer along the Bloch vector
and the coin always lands `+1`, opposite and it always lands `−1`,
perpendicular and it is fair. A Stern–Gerlach magnet, a polarizer and the
readout of a superconducting qubit all toss this coin.

**Example 1.20** (Sweeping the measurement axis). The program rotates the
axis through the `x`–`z` plane, `n = (sin α, 0, cos α)`:

```text
--- Example 1.20: Sweeping the measurement axis
axis angle from z (x-z plane)   P(+1) = born_probability   (1 + cos(alpha - 60 deg))/2
    0 deg                       0.7500000                  0.7500000
   30 deg                       0.9330127                  0.9330127
   60 deg                       1.0000000                  1.0000000
   90 deg                       0.9330127                  0.9330127
  120 deg                       0.7500000                  0.7500000
  150 deg                       0.5000000                  0.5000000
  180 deg                       0.2500000                  0.2500000
  210 deg                       0.0669873                  0.0669873
  240 deg                       0.0000000                  0.0000000
  270 deg                       0.0669873                  0.0669873
  300 deg                       0.2500000                  0.2500000
  330 deg                       0.5000000                  0.5000000
  max at 60 deg: 1.0000000;  min at 240 deg: 0.0000000
```

A raised cosine, peaked at the Bloch vector's own direction (60°) and zero
at its antipode (240°); the notebook overlays 1000-shot frequencies at 25
angles. The axes at 0° and 120° give the same coin, since both are 60° from
`r`: one axis measures one component of the Bloch vector, and three axes
are needed for all of it.

#### Shots, Counts and the Inverted Bloch Vector

*State tomography* reconstructs `r` from shots: count the ups `kᵢ` in `N`
shots along each of `x`, `y`, `z`, and invert `pᵢ = (1 + rᵢ)/2` with the
frequencies, giving the *linear-inversion* estimate `r̂ᵢ = 2kᵢ/N − 1`.
Each count is binomial ([§1.2.2](#122-expectation-and-variance)), so each
`r̂ᵢ` scatters about `rᵢ` with standard deviation `2√(pᵢ(1 − pᵢ)/N)`. For a
pure state on the surface of the ball, that scatter pushes the estimate
outside about half the time.

**Example 1.21** (1000 shots per basis and the inverted Bloch vector). The
program draws 1000 shots of `BornOutcomes` along `z`, `x` and `y`, in that
order, from one generator with seed 101, and prints each count with its
*z-score* `(k − Np)/sd`:

```text
--- Example 1.21: 1000 shots per basis and the inverted Bloch vector
1000 shots per basis, seed 101:
  basis   p        up    N p     sd     z-score   r_est = 2 k/N - 1
  z     0.7500    756   750.0  13.69   +0.44     +0.512
  x     0.9330    942   933.0   7.91   +1.14     +0.884
  y     0.5000    490   500.0  15.81   -0.63     -0.020
estimated Bloch vector (0.884, -0.020, 0.512), length 1.022
density_matrix of the estimate: eigenvalues -0.0109, +1.0109
```

Every count is within about one standard deviation of its mean, yet the
estimate has length 1.022, and no state has `|r| > 1`: its "density
matrix" has the negative eigenvalue `(1 − 1.022)/2 = −0.0109`, a negative
probability. Most of the excess comes from the `x` count, 1.14 standard
deviations high along the Bloch vector's largest component. The plain
inversion of noisy frequencies does not know that the answer must lie in
the ball; [Chapter 6](06-maximum-likelihood.md) replaces it with a maximum-likelihood estimate that
does.

#### Exercises

**Exercise 1.22.** For the running qubit, what is the probability of `+1`
along `n = (1, 1, 0)/√2`? Along which axis is `+1` certain?

<details><summary>Answer</summary>

`r·n = sin(π/3)/√2 = 0.6123724`, so `P = 0.8061862`. Along `r/|r|`, here
`r` itself, the probability is 1.

</details>

**Exercise 1.23.** For the mixed state `r/2`, find `p_z`, `p_x` and the
largest probability of `+1` over all axes.

<details><summary>Answer</summary>

`p_z = 0.625`, `p_x = 0.7165064`, and along `r` the largest is
`(1 + |r|/2)/2 = 0.75`: a mixed state is uncertain along every axis, and
its raised cosine is flattened toward ½.

</details>

**Exercise 1.24.** Find the standard deviation of each `r̂ᵢ` in Example
1.21. With the first-order rule `sd(|r̂|) ≈ √(Σ rᵢ² sd(r̂ᵢ)²)/|r|`, how
far outside the ball is 1.022, and how often does the inversion leave it?

<details><summary>Answer</summary>

0.0274 (`z`), 0.0158 (`x`), 0.0316 (`y`), and `sd(|r̂|) ≈ √(0.75 · 0.0158² +
0.25 · 0.0274²) = 0.0194`: 1.022 is about one standard deviation out. To
first order `|r̂|` scatters symmetrically about 1, so half the estimates
leave the ball, and the squared `y` error tips it further. Summing over
the three binomial laws gives exactly `P(|r̂| > 1) = 0.5189` (as in
Example 6.26); 100,000 simulated experiments (seed 107) give 0.522.

</details>

### 1.4.2 Outcomes That Were Not Measured

The law of total probability needs one sample space in which every cause
summed over is an event. For the qubit that assumption fails, measurably.

#### Total Probability over an Unread Outcome

Measured along `z`, the running qubit gives `P(z = +) = 0.75`. Suppose,
classically, that each qubit "has" an `x` value even when only `z` is
measured. Then "the `x` outcome was `s`" is an event, and

    P(z = +) = Σ_s P(x = s) P(z = + | x = s) = ½,

because an `x` eigenstate gives `z = +` with probability ½, whatever the
weights. Born's rule says 0.75. When the `x` measurement is actually made
and its result discarded, ½ is right: the state becomes `Σ_s Π_s ρ Π_s`
(the projection postulate, von Neumann 1932), which deletes the
off-diagonal elements in the `x` basis and turns `r` into `(r_x, 0, 0)`.
The module's version is one line:

```python
def measure_unread(rho, axis) -> np.ndarray:
    return sum(projector(axis, s) @ rho @ projector(axis, s) for s in (+1, -1))
```

**Example 1.22** (Summing over an x outcome that was not measured). The
program computes `P(z = +)` directly, by the classical sum, and after an
unread `x` measurement:

```text
--- Example 1.22: Summing over an x outcome that was not measured
P(z+) measured directly: 0.750000
sum over x outcomes of P(x = s) P(z+ | x = s) = 0.500000
P(z+) after an unread x measurement: 0.500000
difference = 0.250000 = r_z/2 (interference)
rho after the unread x measurement = [[0.5000000, 0.4330127], [0.4330127, 0.5000000]]
```

The difference, `r_z/2 = 0.25`, is *interference*: in the direct
measurement the two `x` "paths" are not alternatives of which one happened,
and their amplitudes combine before probabilities are taken. The last line
is `(1 + r_x σ_x)/2` written in the `z` basis. Contrast Example 1.5, where
total probability worked because the coin was really tossed.

#### The Projection Postulate, Shot by Shot

The two experiments, `z` directly and `x`-then-`z`, have different sample
spaces, and each can be simulated with classical random numbers: for the
second, draw the `x` outcome, then the `z` outcome from the eigenstate
`±x` it left. An unread measurement along `n` turns `r` into `(r·n) n`, so
a following `z` measurement gives `P(z = +) = (1 + (r·n) n_z)/2`, or
`(1 + cos(β − 60°) cos β)/2` for `n` at angle `β` from `z` in the `x`–`z`
plane.

**Example 1.23** (Unread measurements, shot by shot and along other axes).
The program simulates 100,000 shots of each experiment (seed 102) and
sweeps the intermediate axis:

```text
--- Example 1.23: Unread measurements, shot by shot and along other axes
Monte Carlo, 100000 shots each (seed 102): direct 0.7524, via x 0.5028 (3 s.e. = 0.0041, 0.0047)
intermediate axis beta (x-z plane)   P(z+) after it, unread   (1 + cos(beta - 60) cos beta)/2
    0 deg                            0.750000                 0.750000
   30 deg                            0.875000                 0.875000
   60 deg                            0.750000                 0.750000
   90 deg                            0.500000                 0.500000
  120 deg                            0.375000                 0.375000
  150 deg                            0.500000                 0.500000
  180 deg                            0.750000                 0.750000
```

The simulations agree with 0.75 and 0.5. In the sweep, a measurement along
`z` (0°) or along `r` (60°) changes nothing, at 90° the probability falls
to ½, and at 30° it *rises* to 0.875. An unread intermediate measurement
can make `z = +` more likely; the three-magnet experiment of the quantum
mechanics book, §8.3.3, in which a filter that only removes atoms creates
`−z` atoms, is the extreme case. A measurement that merely revealed a
pre-existing value could not do this.

#### One Context, One Probability Space

The resolution is to apply Kolmogorov honestly. Each *measurement
context*, a choice of what to measure in which order, has its own sample
space, and within each all of [§1.1](#11-probability-as-bookkeeping) holds.
Quantum mechanics is a *family* of Kolmogorov models, one per context, not
one joint model. For one qubit a joint model with the right marginals can
still be built by hand (independent `x` and `z` coins of biases 0.933 and
0.75), though it gets the post-measurement behaviour wrong. For entangled
pairs none exists. In the *singlet* state, Alice's and Bob's `±1` outcomes
along axes at angles `a` and `b` have correlation `E(a, b) = −cos(a − b)`.
If one sample space carried all four outcomes `A(a), A(a′), B(b), B(b′)`,

    S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′) = E[A(B − B′) + A′(B + B′)],

and since one bracket is 0 and the other `±2`, `|S| ≤ 2`: the *CHSH
inequality* (Clauser et al. 1969), the statistical form of Bell's theorem
(Bell 1964).

**Example 1.24** (No joint model for the singlet). The program computes
the singlet correlations from the state vector and the Pauli matrices, the
values of `S` for the sixteen deterministic assignments of the four
outcomes, and 20,000 random mixtures of them (seed 106):

```text
--- Example 1.24: No joint model for the singlet
singlet, a = 0, a' = pi/2, b = pi/4, b' = 3pi/4 (x-z plane):
  E(a, b) = -0.707107  E(a, b') = +0.707107  E(a', b) = -0.707107  E(a', b') = -0.707107
  S = E(a,b) - E(a,b') + E(a',b) + E(a',b') = -2.828427   (2 sqrt 2 = 2.828427)
16 deterministic assignments (A, A', B, B'): S takes only the values -2 and +2
20000 random mixtures of them (seed 106): max |S| = 1.6857
```

Any joint law of the four outcomes is a mixture of the sixteen assignments,
each with `S = ±2`, so `|S| ≤ 2`; quantum mechanics gives `2√2 = 2.828427`.
The quantum mechanics book, §12.4.2, tells the physics; [Chapter 8](08-detection.md) turns it
into a hypothesis test on a finite number of pairs.

#### Exercises

**Exercise 1.25.** Explain on the Bloch sphere why an unread measurement at
`β = 30°` raises `P(z = +)` to 0.875.

<details><summary>Answer</summary>

It replaces `r` by `(r·n) n`. With `r·n = cos 30° = 0.866`, the projected
vector has `z`-component `0.866 cos 30° = 0.75 > r_z = 0.5`: projection
shortens `r` but rotates it toward `z`. `P = (1 + 0.75)/2 = 0.875`.

</details>

**Exercise 1.26.** Repeat Example 1.22 for the mixed state `r/2`, and for
`r = 0`. What is the interference term?

<details><summary>Answer</summary>

Direct 0.625, after the unread `x` measurement 0.5: the term `r_z/2` is
0.125, half as large. For `r = 0` it vanishes: the completely mixed state
has no coherence to destroy and behaves as a classical fair coin in every
context.

</details>

**Exercise 1.27.** A student concludes from Example 1.22 that "quantum
mechanics violates the axioms of probability." Correct the statement.

<details><summary>Answer</summary>

Every probability quantum mechanics predicts, in every context, obeys the
axioms. What fails is the extra assumption that outcomes of incompatible
measurements are events in one common sample space. Without it the sum over
`x` outcomes does not apply to the direct `z` measurement, because "the `x`
outcome was `s`" is not an event of that experiment.

</details>

### 1.4.3 Bayes in the Radar: What an Alarm Means

A detector with an excellent false-alarm probability raises an alarm. How
likely is it that a target is there?

#### The Base Rate

A search radar tests `10⁶` cells per scan at `P_fa = 10⁻⁶`, and one cell
holds a target, detected with *detection probability* `P_d = 0.9`. For a
given cell the hypotheses are `H₁` "target" and `H₀` "noise only", and the
prior is the *base rate* `P(H₁) = 10⁻⁶`. An alarm has likelihood ratio

    Λ = P_d/P_fa = 0.9/10⁻⁶ = 9 × 10⁵,

overwhelming evidence; but the prior odds are `10⁻⁶/(1 − 10⁻⁶)`, and the
posterior odds are 0.900001.

**Example 1.25** (What an alarm means). The program computes the alarm
probability by total probability, the posterior with
`bayes_posterior(1e-6, 0.9, 1e-6)`, and the odds form:

```text
--- Example 1.25: What an alarm means
prior 1e-6, P_d = 0.9, P_fa = 1e-6
  P(alarm) = P_d prior + P_fa (1 - prior) = 1.8999990e-06
  P(target | alarm) = 0.4736845
  likelihood ratio P_d/P_fa = 900000; prior odds 1.0000010e-06; posterior odds = 0.900001
```

The detector is excellent and the alarm is a coin toss, 0.4736845. Counted,
it is plain: each scan has about one false alarm (`10⁶ × 10⁻⁶`) and about
0.9 target detections, and an alarm is one of the two, nearly equally
often. The strength of the evidence is matched by the rarity of what it is
evidence for: the arithmetic of a test for a rare disease, and the
prosecutor's fallacy again, since `P(alarm | noise) = 10⁻⁶` while
`P(noise | alarm) = 0.53`.

#### Twenty Thousand Scans

A sceptic would run many scans and count which alarms were real. Over many
scans the alarm totals are binomial, so the program draws two binomial
counts instead of `2 × 10¹⁰` cells. The fraction `f = t/(t + n)` of real
alarms (`t` target, `n` false) is a ratio of random counts; its standard
error follows from the first-order *delta method*,
`Var f ≈ Σ (∂f/∂xᵢ)² Var xᵢ` ([§5.1.2](05-order-statistics.md#512-the-delta-method-and-the-fano-factor)), which gives
`sd(f) ≈ √(n̄² Var t + t̄² Var n)/(t̄ + n̄)²`.

**Example 1.26** (Twenty thousand simulated scans). With seed 104:

```text
--- Example 1.26: Twenty thousand simulated scans
20000 scans of 10^6 cells, one target (seed 104):
  target alarms 17985 (expected 18000), false alarms 19921 (expected 20000)
  fraction of alarms that are real 0.4745 (Bayes 0.4737; 3 s.e. = 0.0056)
```

Of 37,906 alarms, 17,985 came from the target: 0.4745, 0.0008 from Bayes'
0.4737 and well inside the band of ±0.0056. "A little under half the
alarms are real" is a statement about counts in a long run, which is how an
operator experiences it.

#### Two Looks and Confirmation

The cure is more evidence. If the same cell alarms on two independent
scans, the likelihoods multiply, `Λ` squares to `8.1 × 10¹¹`, and the
posterior becomes 0.99999877. This is why trackers confirm a detection
over several scans (M-of-N logic, the radar engineering book, §11.4.3;
[Chapter 2](02-counting-noise.md) computes its probabilities), and why radar engineers specify a
false-alarm *rate*, per second or per scan, rather than a probability per
cell.

**Example 1.27** (Two looks, and the number of cells per target). The
prior is one over the number of cells searched per target:

```text
--- Example 1.27: Two looks, and the number of cells per target
cells per target   P(target | 1 alarm)   P(target | 2 alarms)   [P_d = 0.9, P_fa = 1e-6]
     1e+03         0.9988912             1.00000000
     1e+04         0.9890121             0.99999999
     1e+05         0.9000009             0.99999988
     1e+06         0.4736845             0.99999877
     1e+07         0.0825688             0.99998765
     1e+08         0.0089197             0.99987656
     1e+09         0.0008992             0.99876695
```

A radar cued to a thousand cells per target can trust one alarm; a search
of a billion cells per target finds 999 of 1000 single alarms are noise.
One alarm's posterior passes ½ at `Λ + 1 = 900,001` cells per target,
where prior odds and likelihood ratio cancel. Two looks restore confidence
across the table.

#### Exercises

**Exercise 1.28.** The radar alarms in the same cell on two scans,
independent under both hypotheses. What is the probability of a target?

<details><summary>Answer</summary>

`Λ = (0.9/10⁻⁶)² = 8.1 × 10¹¹`, and the posterior is 0.99999877, the
fourth row of Example 1.27: the case for M-of-N confirmation.

</details>

**Exercise 1.29.** Another sensor cues the radar to a region with prior
`10⁻³` per cell. What does one alarm mean?

<details><summary>Answer</summary>

`0.9 × 10⁻³/(0.9 × 10⁻³ + 0.999 × 10⁻⁶) = 0.9988912`: the prior does the
work a second look did.

</details>

**Exercise 1.30.** What `P_fa` would make one alarm mean a target with
probability 0.99, with one target per `10⁶` cells and `P_d = 0.9`? What
power threshold is that?

<details><summary>Answer</summary>

Posterior odds 99 need `(0.9/P_fa) · 10⁻⁶/(1 − 10⁻⁶) = 99`, so
`P_fa = 9.0909 × 10⁻⁹` and `T = ln(1/P_fa) = 18.5160`, against 13.8155. A
higher threshold costs detection probability at a given SNR (the radar
engineering book, §4.3.3); a second look is cheaper.

</details>

## Further reading

- A. N. Kolmogorov, *Grundbegriffe der Wahrscheinlichkeitsrechnung*, Springer, 1933.
- M. Born, *Zur Quantenmechanik der Stoßvorgänge*, Zeitschrift für Physik, 1926.
- J. von Neumann, *Mathematische Grundlagen der Quantenmechanik*, Springer, 1932.
- J. S. Bell, *On the Einstein Podolsky Rosen paradox*, Physics, 1964.
- J. F. Clauser, M. A. Horne, A. Shimony and R. A. Holt, *Proposed experiment to test local hidden-variable theories*, Physical Review Letters, 1969.
- W. Feller, *An Introduction to Probability Theory and Its Applications*, Vol. I, 3rd ed., Wiley, 1968.
- G. Casella and R. L. Berger, *Statistical Inference*, 2nd ed., Duxbury, 2002.
- L. Wasserman, *All of Statistics*, Springer, 2004.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
