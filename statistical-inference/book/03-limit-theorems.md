# Chapter 3 — Limit Theorems

Every experiment in this book ends by adding things up. The qubit is
measured a thousand times and the `+1` outcomes are counted. A radar adds
the powers of ten pulses before comparing them with a threshold. A
physicist reports the mean of many shots as "the" expectation value, and
an engineer quotes a false-alarm probability of `10⁻⁶` for a sum whose
distribution nobody wrote down. Each step leans on a limit theorem: a
statement about what happens to a sum or an average of many random
variables as their number grows.

There are three such theorems, and each answers a different question. The
*law of large numbers* says that an average settles down to the mean. The
*central limit theorem* (CLT) says that the scatter of the average is
Gaussian, whatever the shape of the parts. The *large-deviation* theorems
of Chernoff and Cramér say how fast the probability of a big miss falls,
which is what a detection threshold needs. Between them sit two questions
the theorems leave open: how fast the Gaussian shape arrives
(Berry–Esseen and Edgeworth), and when the theorems do not apply at all
(a variable with no mean, and samples that are not independent).

After this chapter you can bound the probability that an average misses
its mean by Chebyshev's, Hoeffding's and Chernoff's inequalities and say
which bound to trust; compare the exact tail of a binomial count or a
noncoherent radar sum with the normal approximation; say how far from
Gaussian a sum of `N` terms still is; set a `10⁻⁶` threshold that is never
too low; and recognize a ratio of noisy quantities whose average does not
converge. [Chapter 1](01-probability-born-rule.md) built the Born-rule and
Rayleigh laws used here, and [Chapter 2](02-counting-noise.md) the
binomial and Gamma laws whose limits this chapter takes. Monte Carlo
([Chapter 4](04-monte-carlo.md)), robust statistics ([Chapter
5](05-order-statistics.md)), detectors ([Chapter 8](08-detection.md)) and
intervals ([Chapter 9](09-confidence-intervals.md)) build on its results.

Every number below is printed and checked by `book/examples/ch03.py`
through `statkit.py`; the notebook `notebooks/ch03-limit-theorems.ipynb`
plots the curves.

## 3.1 The Law of Large Numbers

Averaging is the oldest trick in experimental science. This sub chapter
asks how the spread of an average shrinks, how to bound the chance that
it misses by more than a given amount, and what it means for an average
to "converge".

### 3.1.1 Averages and Their Spread

Two facts about variances and one inequality prove the first limit
theorem.

#### The Sample Mean and the 1/√N Law

Let `X₁, …, X_N` be *independent* (the value of one tells nothing about
the others) and *identically distributed* (all drawn from the same law),
abbreviated *i.i.d.* Every limit theorem of this chapter assumes this;
[§3.4.2](#342-medians-correlations-and-the-fine-print) shows what changes
when it fails. Write `μ = E X` and `σ² = Var X`. The *sample mean* is

    X̄_N = (X₁ + X₂ + … + X_N)/N = S_N/N,

with `S_N` the sum. Expectation is linear, so `E X̄_N = μ`. For the
variance, expand the square:

    Var S_N = Σᵢ Var Xᵢ + Σ_{i≠j} Cov(Xᵢ, Xⱼ).

Independence makes every covariance `Cov(Xᵢ, Xⱼ) = E(Xᵢ − μ)(Xⱼ − μ)`
vanish, so `Var S_N = Nσ²`, and dividing by `N` divides the variance by
`N²`:

    Var X̄_N = σ²/N,     sd X̄_N = σ/√N.

This is the *1/√N law*. Variances of independent terms add; standard
deviations do not. The sum's centre grows like `N` and its spread like
`√N`, so relative to the centre the spread shrinks like `1/√N`, and
halving an error bar costs four times the data. An opinion poll of 1000
voters is accurate to about three points whether the country has ten
million voters or a hundred million: the accuracy depends on the number
asked, not on the number who could have been.

For the qubit, the course's Bloch vector is `r = (sin 60°, 0, cos 60°)`,
so Born's rule gives `p = (1 + r_z)/2 = 0.75` for up along `z`
([§1.4.1](01-probability-born-rule.md#141-borns-rule-as-a-probability-law);
the quantum mechanics book, §8.3.2, derives the same `cos²(Θ/2)` law). One
shot, scored 1 for up and 0 for down, is a *Bernoulli* variable with mean
`p` and variance `p − p² = pq`, `q = 1 − p`. The count `K` of `N` shots has
mean `Np` and variance `Npq`, and the fraction `K/N` has standard deviation
`√(pq/N)`.

**Example 3.1** (The 1/√N law for the z-up fraction). The program draws
2000 experiments of `N` shots with `BornOutcomes(r, z).sample`, scores
them 0 and 1, and compares the scatter of the 2000 fractions with
`√(pq/N)`:

```text
--- Example 3.1: The 1/sqrt(N) law for the z-up fraction
p_z = 0.75; 2000 experiments of N shots each (seed 311)
     N   mean fraction   sd observed   sqrt(pq/N)
    10   0.75295         0.13609       0.13693
   100   0.74951         0.04461       0.04330
  1000   0.75004         0.01383       0.01369
K = 750 +- 13.693 counts at N = 1000
```

Each tenfold increase in `N` shrinks the scatter by `√10`, and the
observed standard deviations agree with the formula within two of their
standard errors. At `N = 1000` the count is `750 ± 13.69`, a number every
later qubit example uses.

#### Markov's and Chebyshev's Inequalities

The variance says how wide the scatter is. A *tail bound* says how likely
a large miss is. *Markov's inequality* states that for `Y ≥ 0` and
`t > 0`,

    P(Y ≥ t) ≤ E Y / t.

The indicator `1{Y ≥ t}` (1 on the event, 0 off it) is at most `Y/t`
everywhere, and taking expectations gives the inequality. A non-negative
quantity cannot often be ten times its mean: if a town's average income
is 40,000, at most a tenth of its residents earn 400,000 or more.

Applied to `Y = (X − μ)²` with `t = ε²`, Markov gives *Chebyshev's
inequality*:

    P(|X − μ| ≥ ε) ≤ σ²/ε².

It holds for every law with a finite variance. That is its strength and
its weakness: a bound valid for every law must hold for the worst one, so
it is loose for any particular one.

**Example 3.2** (Markov and Chebyshev at a radar threshold). The power of
receiver noise in one cell is a unit-mean exponential
([§1.3.2](01-probability-born-rule.md#132-moments-power-and-thresholds); the
radar engineering book, §4.2.1), and a square-law detector with
`P_fa = 10⁻⁶` thresholds it at `T = ln 10⁶`:

```text
--- Example 3.2: Markov and Chebyshev at a radar threshold
unit-mean exponential power, threshold T = ln 1e6 = 13.8155
  Markov     P(X >= T) <= E X / T        = 0.072382
  Chebyshev  P(|X - 1| >= T - 1) <= 1/(T - 1)^2 = 0.006089
  exact      e^-T                        = 1.0e-06
  threshold Chebyshev needs for 1e-6: 1 + 1/sqrt(1e-6) = 1001 (30.0 dB); exact 11.40 dB
```

Markov says the false-alarm probability is below 7 %, Chebyshev below
0.6 %; the truth is one in a million. A designer who trusted only
Chebyshev would set the threshold at 30 dB above the mean noise, where
11.40 dB suffices. Distribution-free bounds are insurance policies: they
always pay out, but the premium is high.

#### The Weak Law

Chebyshev applied to the sample mean, whose variance is `σ²/N`, gives

    P(|X̄_N − μ| ≥ ε) ≤ σ²/(Nε²) → 0     as N → ∞,

for every fixed `ε > 0`. This is the *weak law of large numbers*: the
probability of missing the mean by more than any fixed amount goes to
zero, and `X̄_N` *converges in probability* to `μ`. The proof needed a
finite variance and vanishing covariances, nothing about the shape of the
law. Setting the bound to `δ` gives a guaranteed radius `σ/√(Nδ)`; for
`δ = 0.05` it is `√20 = 4.47` standard deviations, against 1.96 for a
Gaussian ([§3.2](#32-the-central-limit-theorem)).

**Example 3.3** (The weak law along one record of shots). The program
follows the running fraction `K_n/n` of 100,000 shots along `z`:

```text
--- Example 3.3: The weak law along one record of shots
one record of 100000 z shots (seed 312)
       n     K_n/n     |K_n/n - p|   sqrt(pq/n)   Chebyshev 95 % radius
      10   0.80000    0.05000       0.13693      0.61237
     100   0.77000    0.02000       0.04330      0.19365
    1000   0.76300    0.01300       0.01369      0.06124
   10000   0.75530    0.00530       0.00433      0.01936
  100000   0.74980    0.00020       0.00137      0.00612
Chebyshev radius / sd = sqrt(20) = 4.472; the normal 95 % radius is 1.960 sd
```

The deviation shrinks roughly like `√(pq/n)` and stays well inside the
Chebyshev radius.

#### Exercises

**Exercise 3.1.** Derive `Var X̄_N = σ²/N` for i.i.d. variables, then
find it for identically distributed variables with
`Cov(Xᵢ, Xⱼ) = σ²ρ^{|i−j|}`. What happens to the `1/√N` law?

<details><summary>Answer</summary>

With independence only the `N` diagonal terms `σ²` of `Σᵢⱼ Cov(Xᵢ, Xⱼ)`
survive, so `Var X̄_N = σ²/N`. With the correlations, the `2(N − k)` pairs
at distance `k` add `σ²ρᵏ` each, so
`Var X̄_N = (σ²/N)[1 + 2Σ_{k=1}^{N−1}(1 − k/N)ρᵏ] → (σ²/N)(1 + ρ)/(1 − ρ)`.
The `1/√N` law survives with `N` replaced by a smaller effective number
(Example 3.29).

</details>

**Exercise 3.2.** How many shots does Chebyshev's inequality require to
guarantee the `y`-up fraction (`p_y = 0.5`) within ±0.01 with probability
at least 95 %?

<details><summary>Answer</summary>

`0.25/(N × 10⁻⁴) ≤ 0.05` gives `N ≥ 50,000`. Hoeffding needs 18,445 and
the normal approximation 9604 (Exercise 3.4).

</details>

**Exercise 3.3.** Show that Markov's inequality cannot be improved without
more information: for `E Y = m` and `t > m`, find a non-negative law with
`P(Y ≥ t) = m/t`.

<details><summary>Answer</summary>

Put mass `m/t` at `t` and the rest at 0. Any improvement must use more
than the mean: the variance (Chebyshev) or the whole moment generating
function ([§3.3.2](#332-chernoffs-bound-and-the-rate-function)).

</details>

### 3.1.2 Exponential Bounds and the Exact Tail

Chebyshev's bound falls like `1/N`. For bounded variables the true tail
falls exponentially, and Hoeffding (1963) captured that.

#### Hoeffding's Inequality

Let the `Xᵢ` be i.i.d. in `[0, 1]`, as qubit shots are. For any `θ > 0`,
the event `S_N − Nμ ≥ Nε` is the event `e^{θ(S_N − Nμ)} ≥ e^{θNε}`, and
Markov's inequality gives

    P(S_N − Nμ ≥ Nε) ≤ e^{−θNε} E e^{θ(S_N − Nμ)} = e^{−θNε} [E e^{θ(X − μ)}]^N.

Independence enters in the last step: the expectation of a product of
independent factors is the product of expectations. This is the idea
behind every exponential bound in this chapter. *Hoeffding's lemma* bounds
the single factor: for `X` in `[0, 1]`,

    K(θ) = ln E e^{θ(X − μ)} ≤ θ²/8.

`K` is the *cumulant generating function* of `X − μ`; its series begins
`σ²θ²/2`, so near `θ = 0` the lemma says `σ² ≤ ¼`, the largest variance
of a variable confined to `[0, 1]` (half the mass at each end). Hoeffding
showed the parabola stays above `K` for every `θ`. Then
`P ≤ exp(−θNε + Nθ²/8)`, smallest at `θ = 4ε`, and adding the lower tail
gives *Hoeffding's inequality*:

    P(|X̄_N − μ| ≥ ε) ≤ 2 e^{−2Nε²}.

**Example 3.4** (Hoeffding's lemma for one shot). For `p = 0.75`,
`K(θ) = ln(q + p e^θ) − θp`. The program tabulates it against `pqθ²/2`,
which uses the true variance, and Hoeffding's `θ²/8`:

```text
--- Example 3.4: Hoeffding's lemma for one shot
Bernoulli(0.75): K(theta) = ln E exp(theta (X - p)) against theta^2/8 and pq theta^2/2
  theta   K(theta)    pq theta^2/2   theta^2/8
   0.5    0.021452    0.023438       0.031250
   1.0    0.077989    0.093750       0.125000
   2.0    0.256442    0.375000       0.500000
   4.0    0.718405    1.500000       2.000000
   8.0    1.712430    6.000000       8.000000
K''(0) = 0.18750 = pq; the lemma uses the largest Bernoulli variance, 1/4
```

`K` stays below both parabolas and grows only linearly for large `θ`,
because a shot cannot exceed 1. Hoeffding pays twice for generality:
it replaces `pq = 0.1875` by `¼`, and the true `K` by a parabola.

#### Four Answers to One Question

The qubit is measured 1000 times along `z`. What is the probability that
the fraction misses `p = 0.75` by 0.05 or more, that is, `K ≤ 700` or
`K ≥ 800`? The *exact* answer is a binomial sum
([§2.1.1](02-counting-noise.md#211-the-binomial-law-of-spin-shots)),

    P(|K − 750| ≥ 50) = 1 − Σ_{k=701}^{799} C(1000, k) pᵏ q^{1000−k},

which `statkit.Binomial(1000, 0.75)` evaluates with `cdf` and `sf`.
Chebyshev gives `pq/(Nε²)`, Hoeffding `2e^{−2Nε²}`, and the *normal
approximation*, justified by the CLT of
[§3.2](#32-the-central-limit-theorem), replaces the count by a Gaussian of
the same mean and variance.

**Example 3.5** (Four answers to one question). The program evaluates all
four and checks the exact value with 400,000 simulated experiments:

```text
--- Example 3.5: Four answers to one question
N = 1000 shots, p = 0.75: P(|K/N - p| >= 0.05)
  Chebyshev  <= 0.0750
  Hoeffding  <= 0.013476
  exact         3.026e-04
  normal        3.004e-04  (continuity-corrected)
50 counts = 3.65 sd; Chebyshev/exact = 248, Hoeffding/exact = 44.5, normal/exact = 0.9928
Monte Carlo, 400000 repetitions (seed 301): 3.250e-04 (3 s.e. = 8.2e-05)
```

| Method | What it uses | Value | Ratio to exact |
|---|---|---|---|
| Chebyshev | variance only | 0.0750 | 248 |
| Hoeffding | range `[0, 1]` only | 0.013476 | 44.5 |
| normal (corrected) | mean, variance, Gaussian shape | `3.004 × 10⁻⁴` | 0.9928 |
| exact binomial | the whole law | `3.026 × 10⁻⁴` | 1 |

Fifty counts is 3.65 standard deviations, the CLT's home ground, and the
normal approximation is within 1 % of the exact tail, which the Monte
Carlo confirms within its standard error. The bounds answer a harder
question, the worst case over every law with this range or variance. The
table is the chapter in miniature: the more a method knows about the law,
the closer it gets, and only the bounds are guaranteed.

#### The Continuity Correction

A count lives on the integers, a Gaussian on the line. `P(K ≥ 800)` is the
sum of histogram bars whose bar for `k` covers `[k − ½, k + ½]`, so the
Gaussian area that belongs to it starts at 799.5. This half-count shift is
the *continuity correction*; for `|K − 750| ≥ 50` it uses `49.5/13.693`
standard deviations instead of `50/13.693`.

**Example 3.6** (The continuity correction and the two tails). The program
splits the exact answer into its tails and compares the normal
approximation with and without the correction:

```text
--- Example 3.6: The continuity correction and the two tails
exact lower tail P(K <= 700) = 1.9359e-04
exact upper tail P(K >= 800) = 1.0898e-04   (lower/upper = 1.776)
normal, one tail, z = 49.5/13.693: 1.5019e-04
normal two-sided without correction (z = 50/13.693 = 3.6515): 2.607e-04, ratio to exact 0.8617
normal two-sided with correction    (z = 49.5/13.693 = 3.6150): 3.004e-04, ratio to exact 0.9928
```

Without the correction the approximation is 14 % low, with it 0.7 %. Half
a count is 0.037 standard deviations, and at 3.65 standard deviations the
Gaussian tail changes by `e^{3.65 × 0.037} ≈ 1.14` over that distance.

The split reveals what the total hides: the lower tail is 1.78 times the
upper one, with the single normal tail between them. A shot with
`p = 0.75` is skewed (its rare outcome, 0, lies farther from the mean), and
the count inherits a small negative skewness that fattens the lower tail.
The symmetric Gaussian cannot see this; the two-sided sum hides the error
by adding a tail that is too heavy to one that is too light.
[§3.2.3](#323-the-edgeworth-correction) computes the correction.

#### Exercises

**Exercise 3.4.** How many shots measure `p_y = 0.5` to ±0.01 with 95 %
confidence by the normal approximation? How many does Hoeffding's
inequality guarantee?

<details><summary>Answer</summary>

The normal approximation needs `1.959964 √(pq/N) ≤ 0.01`, so
`N = 1.959964² × 0.25/10⁻⁴ = 9603.6`, rounded up to 9604. Hoeffding needs
`2e^{−2Nε²} ≤ 0.05`, `N ≥ ln 40/(2 × 10⁻⁴)`, or 18,445: roughly twice as
many, but valid for every `N` with no approximation.

</details>

**Exercise 3.5.** Repeat Example 3.5 for `ε = 0.03`. Which bound is
tighter, and above what `ε` does Hoeffding beat Chebyshev at `N = 1000`?

<details><summary>Answer</summary>

Hoeffding gives `2e^{−1.8} = 0.3306`, Chebyshev
`0.1875/(1000 × 0.0009) = 0.2083`, and the exact tail is 0.0311. For small
deviations Chebyshev wins, because it uses the true variance. Solving
`2e^{−2000ε²} = 0.1875/(1000ε²)` gives the crossover `ε = 0.0364`.

</details>

**Exercise 3.6.** Why can Hoeffding's inequality not be applied to a sum
of radar pulse powers? What bound can?

<details><summary>Answer</summary>

An exponential power is unbounded, and its moment generating function
`1/(1 − θ)` is infinite for `θ ≥ 1`, so no parabola dominates its
cumulant generating function. Chebyshev applies, and so does Chernoff's
bound ([§3.3.2](#332-chernoffs-bound-and-the-rate-function)), which uses
the exact moment generating function for `θ < 1`.

</details>

### 3.1.3 The Strong Law and Long-Run Frequencies

The weak law speaks about one `N` at a time. A physicist who says that a
frequency "tends to" a probability means more: that the running fraction
of one long experiment eventually stays close for good.

#### Two Kinds of Convergence

- *Weak law (convergence in probability).* For each fixed large `N`, a
  miss `|X̄_N − μ| ≥ ε` is improbable.
- *Strong law (almost-sure convergence).* With probability 1, the
  sequence `X̄₁, X̄₂, …` of one experiment converges to `μ`. Equivalently,
  the probability of leaving the band `μ ± ε` at *any* `n ≥ N` tends to
  zero as `N` grows.

The second controls a whole tail of the sequence at once. Without it, the
running average could make ever rarer but never-ending excursions, fine at
each single `N` yet leaving the band again on every path. Kolmogorov
proved the strong law for i.i.d. variables under the sole condition
`E|X| < ∞`. For bounded variables Hoeffding gives a short proof: the
probability of leaving the band at some `n ≥ N` is at most
`Σ_{n≥N} 2e^{−2nε²}`, a convergent geometric tail that tends to zero. A
car's fuel gauge is a picture: the weak law says the needle is probably
right at any given moment; the strong law says that after a while it
stops wandering off.

**Example 3.7** (The strong law: does the fraction ever leave the band?).
The program follows 1000 records of 20,000 shots and asks whether the
running fraction is outside `|K_n/n − 0.75| ≥ 0.03` at `n = 1000`, and
whether it is outside at *some* `n` between `n₀` and 20,000:

```text
--- Example 3.7: The strong law: does the fraction ever leave the band?
1000 paths of 20000 shots (seed 313), band |K_n/n - 0.75| < 0.03
  outside at n = 1000:            0.031   (exact binomial 0.0311)
  outside at some n in [n0, 20000]:
    n0 =  1000   0.057   (at n0 alone, exact 3.11e-02)
    n0 =  2000   0.005   (at n0 alone, exact 2.12e-03)
    n0 =  4000   0.000   (at n0 alone, exact 1.30e-05)
    n0 =  8000   0.000   (at n0 alone, exact 6.84e-10)
    n0 = 16000   0.000   (at n0 alone, exact 3.00e-18)
```

At `n = 1000`, 3.1 % of the records are outside, as the binomial tail
predicts. The probability of being outside *somewhere* after 1000 shots is
nearly twice as large, because each record gets many chances, but it falls
fast as `n₀` grows: 0.5 % after 2000 shots, and no record leaves the band
after 4000.

#### Expectation Values as Long-Run Averages

Quantum mechanics predicts probabilities and expectation values, which are
statements about many identically prepared systems (the quantum mechanics
book, §3.1.2). The strong law links them to a laboratory record. If each
shot is an independent preparation and measurement, the outcomes `±1`
along `n` are i.i.d. with mean `r·n` and variance `1 − (r·n)²`
(`BornOutcomes(r, n)`), and their running mean converges to `⟨σ·n⟩ = r·n`
with probability 1. The independence is an assumption about the
apparatus: if the source drifts or one shot heats the trap for the next,
neither law applies as stated.

**Example 3.8** (Expectation values as long-run averages). The program
estimates the three Bloch components from 1000 shots along each axis:

```text
--- Example 3.8: Expectation values as long-run averages
1000 shots along each axis (seed 314); outcome +-1, estimate of r.n = mean outcome
  axis   r.n (true)   estimate   sd sqrt(1 - (r.n)^2)/sqrt(1000)   error/sd
   x     +0.86603     +0.848       0.01581                     -1.14
   y     +0.00000     +0.000       0.03162                     +0.00
   z     +0.50000     +0.474       0.02739                     -0.95
```

Each estimate is within about one standard deviation. Along `x`, where
`r_x = 0.866`, the outcomes are mostly `+1` and vary little, so the
estimate is twice as precise as along `y`, where each shot is a fair coin.
Combining such estimates into one state is the tomography problem of
[§6.4.3](06-maximum-likelihood.md#643-the-spin-direction-and-the-qubit-state).

#### Exercises

**Exercise 3.7.** Let `Yₙ` be 1 with probability `1/n` and 0 otherwise,
independently. Does `Yₙ → 0` in probability? Almost surely?

<details><summary>Answer</summary>

`P(Yₙ ≠ 0) = 1/n → 0`, so yes in probability. But `Σ 1/n` diverges, and
for independent events the second Borel–Cantelli lemma says infinitely
many `Yₙ` equal 1 with probability 1, so not almost surely. With
probabilities `1/n²`, whose sum converges, the first Borel–Cantelli lemma
gives almost-sure convergence.

</details>

**Exercise 3.8.** What is the standard deviation of the estimate of
`⟨σ_z⟩` from 1000 shots? Relate it to that of the `z`-up fraction.

<details><summary>Answer</summary>

`√(1 − r_z²)/√1000 = 0.02739`, the `z` row of Example 3.8. The outcome is
`2X − 1`, so its standard deviation is twice the fraction's 0.01369.

</details>

**Exercise 3.9.** How many shots along `x` give `r_x` with a standard
deviation of 0.01? Along `y`?

<details><summary>Answer</summary>

`(1 − r_x²)/0.01² = 2500` along `x` and `1/10⁻⁴ = 10,000` along `y`. The
closer a component is to ±1, the cheaper it is to measure.

</details>

## 3.2 The Central Limit Theorem

The law of large numbers says where the average goes. The central limit
theorem says what its scatter looks like on the way: Gaussian, whatever
the parts were. This sub chapter states the theorem, shows why the
Gaussian appears, and measures how fast it appears for a sum of radar
pulse powers, a strongly skewed case.

### 3.2.1 Sums Forget Their Parts

A pulse power is exponential, a shot is a coin; their sums are Gamma and
binomial. Rescaled, all of them approach the same bell curve.

#### Standardizing a Sum

To compare sums of different lengths, remove the growth of the centre and
of the spread. The *standardized sum*

    Z_N = (S_N − Nμ)/(σ√N) = √N (X̄_N − μ)/σ

has mean 0 and variance 1 for every `N`: the factor `√N` magnifies the
shrinking deviation `X̄_N − μ` exactly enough to keep it of order one.
The question is the shape of its law.

The radar's noncoherent integrator adds the square-law powers of `N`
pulses (the radar engineering book, §4.4.2). Under noise alone each is a
unit exponential, with `μ = σ = 1`, and the sum is Gamma(`N`, 1)
([§2.3.1](02-counting-noise.md#231-gaussian-chi-square-and-gamma-laws)),
which `statkit.Gamma(N)` evaluates with SciPy's regularized incomplete
gamma functions, so that its tails keep their digits:

```python
def cdf(self, x):
    return special.gammainc(self.k, np.maximum(np.asarray(x, float), 0) / self.s)

def isf(self, q):
    return self.s * special.gammainccinv(self.k, q)
```

The exponential is far from Gaussian: no negative values, mode at zero, a
long right tail. Its *skewness*, the standardized third moment
`γ = E(X − μ)³/σ³`, is 2; a Gaussian's is 0.

**Example 3.9** (Standardizing the sum of ten pulse powers). The program
compares `P(S₁₀ ≤ 10)`, the probability that the sum is below its mean,
with the Gaussian ½, and checks it with 200,000 simulated sums:

```text
--- Example 3.9: Standardizing the sum of ten pulse powers
S_10 = sum of 10 unit exponentials: mean 10, variance 10, sd 3.1623
P(S_10 <= 10) = 0.5420703 (normal: 0.5); median 9.6687
Monte Carlo, 200000 sums (seed 302): P(S_10 <= 10) = 0.5399, mean 10.0090, variance 10.013
```

After ten pulses the sum is still below its mean 54 % of the time, and its
median sits a tenth of a standard deviation below the mean: the long right
tail of each power survives as a lean. The program also checks the
identity `P(S₁₀ ≤ 10) = 1 − e^{−10} Σ_{j<10} 10ʲ/j!`, the probability that
a unit-rate Poisson process has at least 10 events by time 10.

#### Characteristic Functions

Why the Gaussian? The cleanest argument uses the *characteristic function*
`φ_X(t) = E e^{itX}`, the Fourier transform of the density (with the
`+itx` sign of probability). It exists for every law, and it turns sums
into products: for independent `X` and `Y`, `φ_{X+Y} = φ_X φ_Y`. This is
the convolution theorem of a signals course, since the density of a sum
of independent variables is the convolution of their densities.

With `Y = (X − μ)/σ`, the standardized sum is `N` copies of `Y/√N`, so
`φ_{Z_N}(t) = [φ_Y(t/√N)]^N`. Expanding `φ_Y(s) = 1 + isE Y − s²E Y²/2 + …`
with `E Y = 0`, `E Y² = 1`,

    ln φ_{Z_N}(t) = N ln(1 − t²/(2N) + o(1/N)) → −t²/2,

and `e^{−t²/2}` is the characteristic function of `N(0, 1)`. Lévy's
continuity theorem turns this into convergence of distribution functions.
Only the first two moments survived; everything else about `Y` was
divided by a power of `√N` and lost. That is the sense in which *the sum
forgets the shape of its parts*, as a crowd's murmur sounds the same
whatever the individual voices are saying.

**Example 3.10** (Characteristic functions converge). A unit exponential
has `φ_X(t) = ∫₀^∞ e^{itx}e^{−x} dx = 1/(1 − it)` (checked by quadrature),
so the standardized sum has `φ_N(t) = [e^{−it/√N}/(1 − it/√N)]^N`. At
`t = 1`:

```text
--- Example 3.10: Characteristic functions converge
standardized sum of N unit exponentials: phi_N(t) = [exp(-it/sqrt N)/(1 - it/sqrt N)]^N at t = 1
target exp(-1/2) = 0.606531; Edgeworth: sqrt(N)|phi_N - exp(-1/2)| -> (gamma/6) e^-1/2 = 0.202177
       N    Re phi_N     Im phi_N    |phi_N - e^-1/2|   sqrt(N) x
       1   0.690887   -0.150584    0.172602           0.172602
      10   0.617850   -0.061682    0.062712           0.198314
     100   0.607705   -0.020144    0.020178           0.201777
    1000   0.606649   -0.006391    0.006392           0.202137
   10000   0.606542   -0.002022    0.002022           0.202173
```

The distance from `e^{−1/2}` falls like `1/√N` and is almost purely
imaginary. The next term of the expansion explains both: with the cubic
term, `ln φ_Y(s) = −s²/2 + γ(is)³/6 + …`, so

    φ_{Z_N}(t) ≈ e^{−t²/2} [1 − iγt³/(6√N)],

an imaginary correction of size `e^{−1/2}/3 = 0.202177` over `√N` at
`t = 1` with `γ = 2`. [§3.2.3](#323-the-edgeworth-correction) turns it into
a correction to the distribution function.

#### The Lindeberg–Lévy Theorem

The result is the *Lindeberg–Lévy central limit theorem*: if
`X₁, X₂, …` are i.i.d. with finite variance `σ² > 0`, then

    P(√N (X̄_N − μ)/σ ≤ x) → Φ(x)     for every x,

where `Φ` is the standard normal distribution function and
`φ(u) = e^{−u²/2}/√(2π)` its density. This *convergence in distribution*
is weaker than the laws of [§3.1](#31-the-law-of-large-numbers): it is a
statement about the histogram over many experiments, not about one
experiment's sequence.

Versions exist for independent terms that are not identically distributed
(Lindeberg's condition: no single term dominates the variance of the sum)
and for weakly dependent ones. Receiver noise is Gaussian because it sums
the tiny independent current pulses of many electrons; a target of many
comparable scatterers has a circular Gaussian echo because its phasor sums
many independent random phasors (the radar engineering book, §3.4.1). When
one scatterer dominates, the condition fails and the Swerling 3 model of
[§2.4.1](02-counting-noise.md#241-swerling-targets-as-chi-square-snrs)
replaces the Gaussian.

**Example 3.11** (The CLT for the z-up count). The program compares exact
binomial window probabilities around 750 with the continuity-corrected
normal approximation, for windows of about one, two, three and 3.65
standard deviations:

```text
--- Example 3.11: The CLT for the z-up count
K ~ Binomial(1000, 0.75): exact window probabilities against the normal law (continuity-corrected)
  window            exact      normal     normal/exact
  736 <= K <= 764   0.710405   0.710368   0.999948
  723 <= K <= 777   0.955480   0.955390   0.999906
  709 <= K <= 791   0.997567   0.997560   0.999994
  700 <= K <= 800   0.999772   0.999774   1.000002
```

Over the bulk of the distribution the approximation is good to `10⁻⁴` or
better. The ±1 standard deviation window holds 71.0 %, not 68.3 %,
because the integers `736…764` span `±14.5/13.69 = ±1.06` standard
deviations once each bar has its full width.

#### Exercises

**Exercise 3.10.** Show that the count `K` of `N` shots has characteristic
function `(q + p e^{it})^N`, and that the standardized count's tends to
`e^{−t²/2}`.

<details><summary>Answer</summary>

One shot has `E e^{itX} = q + p e^{it}`; independence multiplies `N` of
them. With `s = √(Npq)`, the standardized count has
`ln φ(t) = N ln(q e^{−itp/s} + p e^{itq/s})`, and the bracket is
`1 − pq t²/(2s²) + O(s⁻³)`, so `ln φ → −t²/2`.

</details>

**Exercise 3.11.** Why is clutter from a patch of rain circular Gaussian,
while sea clutter at low grazing angle is not? Which condition of the CLT
fails?

<details><summary>Answer</summary>

Rain is a huge number of comparable drops with independent phases, so
Lindeberg's condition holds and the phasor sum is circular Gaussian, with
an exponential power. Low-angle sea clutter is dominated by a few strong,
intermittent scatterers that carry much of the variance, so the condition
fails; the power is spikier than exponential, which is why the course
models it with a Weibull law
([§2.4.2](02-counting-noise.md#242-weibull-clutter)).

</details>

**Exercise 3.12.** Using the lean of Example 3.9 and the correction of
Example 3.10, predict `P(S₁₀₀ ≤ 100)`, then check it with
`statkit.Gamma(100).cdf(100)`.

<details><summary>Answer</summary>

The lean is `γφ(0)/(6√N) = 0.132981/√N`
([§3.2.3](#323-the-edgeworth-correction)), so
`P(S₁₀₀ ≤ 100) ≈ 0.5 + 0.0132981 = 0.51330`, which the Gamma
distribution function confirms to better than `10⁻⁴`.

</details>

### 3.2.2 How Fast: the Berry–Esseen Bound

The CLT is a statement about `N → ∞`. A radar integrates ten pulses and a
lab takes a thousand shots; using the theorem at finite `N` needs a bound
on its error.

#### The Kolmogorov Distance

The largest vertical gap between two distribution functions is the
*Kolmogorov distance*,

    D_N = sup_x |F_N(x) − Φ(x)|,

with `F_N` the distribution function of `Z_N`. If `D_N = 0.01`, no
probability `P(Z_N ≤ x)` is off by more than 0.01. The module's
`kolmogorov_distance(cdf_a, cdf_b, x)` evaluates it on a grid in one line,

```python
return float(np.max(np.abs(cdf_a(x) - cdf_b(x))))
```

and the book uses 160,001 points from −8 to 8.

The bound below needs the *third absolute central moment*
`ρ = E|X − μ|³`. For the unit exponential, split at the mean. Above it,
`∫₁^∞ (x − 1)³e^{−x} dx = 3!/e = 6/e`. The signed moment
`E(X − 1)³ = 2` is the part above minus the part below, so the part below
is `6/e − 2`, and

    ρ = 6/e + (6/e − 2) = 12/e − 2 = 2.4145533.

**Example 3.12** (The third absolute moment of a pulse power). The program
evaluates `ρ` and the skewness by quadrature and the distance at `N = 1`:

```text
--- Example 3.12: The third absolute moment of a pulse power
E|X - 1|^3 = 2.4145533 (12/e - 2 = 2.4145533); E(X - 1)^3 = 2.000000 (skewness 2)
N = 1: sup|F_1 - Phi| = 0.158655; Phi(-1) = 0.158655
```

The single exponential is at distance `Φ(−1)` from the Gaussian, attained
at the standardized value −1, the power 0: the exponential has no
probability below it, the Gaussian already 15.9 %.

#### The Berry–Esseen Inequality

Berry (1941) and Esseen (1942) proved independently that for i.i.d. terms

    D_N ≤ C ρ/(σ³√N),

with a universal constant `C`. The `1/√N` rate cannot be improved in
general, and the best `C` is still unknown: Esseen (1956) found a
two-point law that forces `C ≥ (√10 + 3)/(6√(2π)) = 0.40973`, and
Shevtsova (2011) proved that `C = 0.4748` suffices, the module's
`BERRY_ESSEEN_C`. `berry_esseen_bound(rho, sigma, n)` returns
`C ρ/(σ³√n)`. The ratio `ρ/σ³` is at least 1 for every law (by
Lyapunov's inequality `E|Y|³ ≥ (E Y²)^{3/2}`), equal to 1 for a fair
coin, and large for lopsided or heavy-tailed laws, whose shape takes more
terms to forget.

**Example 3.13** (Kolmogorov distance against the Berry–Esseen bound). The
program computes the exact distance of the standardized Gamma(`N`, 1) sum
from `Φ`, and the bound:

```text
--- Example 3.13: Kolmogorov distance against the Berry-Esseen bound
       N    sup|F_N - Phi|   sqrt(N) x sup   Berry-Esseen bound   bound/actual
       1    0.158655         0.158655        1.146430             7.23
      10    0.042114         0.133176        0.362533             8.61
     100    0.013300         0.133002        0.114643             8.62
    1000    0.004205         0.132983        0.036253             8.62
C = 0.4748 (Shevtsova 2011); Esseen's lower limit (sqrt(10) + 3)/(6 sqrt(2 pi)) = 0.40973
```

The bound holds and both fall like `1/√N` (`√N D_N` settles at 0.133),
but the bound is 8.6 times too pessimistic: at `N = 10`, where the
distance is 0.042, it promises only 0.36. Berry–Esseen guarantees every
law with the given `ρ` and `σ`, and the worst of them is much worse than
the exponential.

#### Lattice Laws

A *lattice* law lives on an evenly spaced grid, like the binomial count.
Its distribution function is a staircase that jumps by `P(K = k)` at each
integer while `Φ` is continuous, so `Φ` misses one side of every jump by
at least half of it, and `D_N` is at least half the largest jump. By the
local CLT that jump is about `φ(0)/√(Npq)`, also of order `1/√N`: a
lattice adds an error as large as the skewness's, which is why the
continuity correction is needed.

**Example 3.14** (A lattice law: the z-up count of 100 shots). The program
computes the distance on both sides of every jump, the bound with
`ρ/σ³ = (p² + q²)/√(pq)` for a Bernoulli term, and half the largest jump:

```text
--- Example 3.14: A lattice law: the z-up count of 100 shots
Bernoulli(0.75), N = 100: rho/sigma^3 = (p^2 + q^2)/sqrt(pq) = 1.443376
  Berry-Esseen bound 0.06853; actual sup distance 0.05347 (at k = 75); half the largest jump 0.04590
  the jump at k = 75 is P(K = 75) = 0.09180; normal density x 1/sd = 0.09213
```

The distance is attained at the central jump and is just above half of it:
the staircase dominates the error. The jump is within half a percent of
the local CLT's `φ(0)/σ_K`. A continuity-corrected approximation avoids
this error by comparing at the half-integers (Example 3.11).

#### Exercises

**Exercise 3.13.** Evaluate the Berry–Esseen bound for the `z`-up count of
`N = 1000` shots (`p = 0.75`), and compare it with the actual Kolmogorov
distance. Why can the distance not be smaller than half the largest
probability `P(K = k)`?

<details><summary>Answer</summary>

`ρ = pq(p² + q²)` and `σ³ = (pq)^{3/2}`, so
`ρ/σ³ = (p² + q²)/√(pq) = 1.443376` and the bound is
`0.4748 × 1.443376/√1000 = 0.02167`. The actual distance is 0.01699.
`F_N` jumps by `P(K = k)` at each integer while `Φ` is continuous, so one
side of the jump misses `Φ` by at least half of it: 0.01456 at `k = 750`.

</details>

**Exercise 3.14.** How many pulses does Berry–Esseen need to guarantee
`D_N ≤ 0.01` for the noncoherent sum? How many does the true distance
need?

<details><summary>Answer</summary>

`0.4748 × 2.4145533/√N ≤ 0.01` gives 13,144 pulses. The true distance is
close to `0.132981/√N`, which reaches 0.01 at `N = 177`, and the program
finds `D₁₇₇ = 0.01000`. The guarantee costs 74 times the pulses.

</details>

### 3.2.3 The Edgeworth Correction

Berry–Esseen says how bad the normal approximation can be; the Edgeworth
expansion says what its error is, to leading order, for a given law.

#### Skewness and the First Correction

Undo the Fourier transform of `e^{−t²/2}[1 + γ(it)³/(6√N)]` term by term.
The first term gives `φ(x)`. Multiplying a characteristic function by
`(−it)` differentiates the density (integrate by parts), so `(it)³`
becomes `−d³/dx³`, and `φ‴(x) = −(x³ − 3x)φ(x)`. The density of `Z_N` is

    f_N(x) ≈ φ(x) [1 + (γ/(6√N))(x³ − 3x)],

and integrating, with `d/dx[(x² − 1)φ(x)] = −(x³ − 3x)φ(x)`, gives the
*Edgeworth expansion*

    F_N(x) = Φ(x) − (γ/(6√N)) (x² − 1) φ(x) + O(1/N).

For positive skewness the correction is positive for `|x| < 1` (the
median lies below the mean) and negative beyond (less probability below
large `x`, so a heavier right tail). It holds for non-lattice laws (more
precisely, under Cramér's condition on the characteristic function); a
lattice law adds the staircase.

**Example 3.15** (The Edgeworth term). The program compares the scaled
error `√N(F_N(x) − Φ(x))` of the noncoherent sum with
`−(1/3)(x² − 1)φ(x)`:

```text
--- Example 3.15: The Edgeworth term
sqrt(N) (F_N(x) - Phi(x)) for the standardized sum of N unit exponentials
       x    N = 10      N = 100     N = 1000    Edgeworth -(1/3)(x^2 - 1) phi(x)
    -1    -0.016502   -0.004343   -0.001305   +0.000000
    +0    +0.133038   +0.132988   +0.132981   +0.132981
    +1    +0.010426   +0.003766   +0.001247   +0.000000
    +2    -0.044601   -0.051136   -0.053119   -0.053991
    +3    -0.016975   -0.014005   -0.012565   -0.011818
the N = 1000 error changes sign at x = 1.0079 (Edgeworth: x = 1)
```

By `N = 1000` the scaled error matches the curve to about 0.001, the
remainder shrinking like `1/√N`. The error changes sign at `x = 1.0079`,
almost exactly where the curve crosses zero, and at `x = 2` it is
negative: the true sum puts more probability above two standard
deviations than the Gaussian does.

#### Where the Distance Sits

`|x² − 1|φ(x)` is largest at `x = 0`, where it is `φ(0) = 0.39894`
(Exercise 3.15), so for a skewed continuous law the Kolmogorov distance is
attained at the centre:

    D_N ≈ |γ| φ(0)/(6√N) = 0.132981/√N     for γ = 2.

This is the 0.133 of Example 3.13, and the Berry–Esseen overstatement
becomes `Cρ/(γφ(0)/6) = 0.4748 × 2.4145533/0.132981 = 8.62`.

**Example 3.16** (Where the distance sits, and the bound's
overstatement). The program checks that `D₁₀` is attained at the mean:

```text
--- Example 3.16: Where the distance sits, and the bound's overstatement
N = 10: F_10(mean) - 1/2 = 0.0420703; sup distance 0.042114; Edgeworth gamma phi(0)/(6 sqrt 10) = 0.042052
Edgeworth limit sqrt(N) sup = gamma phi(0)/6 = 0.132981; sqrt(1000) D_1000 = 0.132983
bound/Edgeworth = C rho/(gamma phi(0)/6) = 8.62; bound/actual at N = 1000: 8.62
```

`D₁₀ = 0.042114` agrees with `P(S₁₀ ≤ 10) − ½` to `5 × 10⁻⁵`, and the
Edgeworth prediction is nearly as close; at `N = 1000`, `√N D_N` matches
`γφ(0)/6` to five digits. So for ten pulses the normal approximation is
off by about 0.04 in absolute probability, which sounds small.
[§3.3](#33-large-deviations-where-the-sum-remembers) shows why, for a
detector, it is not.

#### Exercises

**Exercise 3.15.** Show that `|x² − 1|φ(x)` has its global maximum at
`x = 0`, and find its other local maxima.

<details><summary>Answer</summary>

For `|x| < 1`, `(1 − x²)φ(x)` decreases in `|x|` from `φ(0) = 0.39894`.
For `|x| > 1`, `(x² − 1)φ(x)` has derivative `(3x − x³)φ(x)`, zero at
`x = √3`, where the value is `2φ(√3) = 0.17803`.

</details>

**Exercise 3.16.** Find the skewness of a single `z` shot (`p = 0.75`) and
of the count of 1000 shots. Which tail is heavier, and does Example 3.6
agree?

<details><summary>Answer</summary>

`E(X − p)³ = pq(q − p)`, so `γ = (q − p)/√(pq) = −1.1547`, and the count's
skewness is `γ/√N = −0.0365`. Negative skewness fattens the lower tail;
Example 3.6 finds `P(K ≤ 700)` 1.78 times `P(K ≥ 800)`.

</details>

**Exercise 3.17.** Show that the Edgeworth density
`φ(x)[1 + (γ/(6√N))(x³ − 3x)]` has integral 1, mean 0, variance 1 and
third moment `γ/√N`. Is it a density for every `x`?

<details><summary>Answer</summary>

`x³ − 3x` is the Hermite polynomial `He₃`, orthogonal under `φ` to `1`,
`x` and `x² − 1`, so the first three moments are unchanged. Since
`x³ = He₃ + 3x` and `∫He₃²φ dx = 3! = 6`, the third moment is `γ/√N`. For
`γ > 0` the bracket is negative at large negative `x`: Edgeworth
expansions are asymptotic approximations, not distributions.

</details>

## 3.3 Large Deviations: Where the Sum Remembers

The CLT describes the bulk of a sum. A detection threshold lives
far out, at `10⁻⁶`. The sum forgets the shape of its parts in the middle,
but the tail is where it remembers. This sub chapter shows how badly the
Gaussian fails there and replaces it with Chernoff's bound, Cramér's rate
function and the Bahadur–Rao refinement.

### 3.3.1 The Normal Approximation in the Tail

A small absolute error can be a huge relative one.

#### Absolute and Relative Error

The Kolmogorov distance bounds the *absolute* error of any probability.
At a threshold the probability itself is `10⁻⁶`, and an absolute error of
`10⁻²`, or even `10⁻⁵`, says nothing. What matters is the *relative*
error, and no form of the CLT controls it far out.

The densities show why. The sum of `N` unit-exponential powers has density
`x^{N−1}e^{−x}/(N − 1)!`, a tail like `e^{−x}` times a power; the Gaussian
of the same mean and variance falls like `e^{−(x−N)²/(2N)}`, eventually
faster than any exponential. Far enough out, the true tail is heavier by
an arbitrarily large factor, so a threshold `N + z√N`, with
`z = 4.753424` the standard normal point for `10⁻⁶`, is too low.

**Example 3.17** (The normal threshold for P_fa = 1e-6). The exact
threshold is `statkit.Gamma(N).isf(1e-6)`, which the program checks with a
root finder and, for `N = 10`, as half the `χ²₂₀` quantile (the radar
engineering book, §4.4.2, finds the same 32.7103). It then asks what the
Gaussian threshold really lets through:

```text
--- Example 3.17: The normal threshold for P_fa = 1e-6
z for 1e-6 = 4.753424; normal threshold N + z sqrt(N) on the sum of N pulse powers
     N   exact T    normal T   P_fa(normal T)   ratio to 1e-6   sup|F_N - Phi|
      1   13.8155    5.7534    3.172e-03         3171.9         0.158655
     10   32.7103   25.0316    2.169e-04          216.9         0.042114
    100  154.9190  147.5342    1.393e-05           13.9         0.013300
```

The Gaussian threshold admits 3172 times the designed false alarms for
one pulse, 217 times for ten and 13.9 times for a hundred, although the
Kolmogorov distance at `N = 100` is only 0.013. At `N = 100` the threshold
is wrong by `1.3 × 10⁻⁵` in probability, a thousand times less than that
distance. The CLT kept its promise and the detector still failed.

#### How Far Out Is the Threshold?

Express the exact threshold in standard deviations of the sum,
`z_eff = (T − N)/√N`, and compare it with `z`. Inverting the Edgeworth
expansion for a quantile (the *Cornish–Fisher* expansion) moves `z` by
`(γ_N/6)(z² − 1)`, where `γ_N = 2/√N` is the skewness of the sum, giving
`z + (z² − 1)/(3√N)`.

**Example 3.18** (The exact threshold in standard deviations). The program
tabulates `z_eff`, the skew-corrected point, and the overshoot of the
Gaussian threshold, up to a million pulses:

```text
--- Example 3.18: The exact threshold in standard deviations
z_eff = (T_exact - N)/sqrt(N) against z = 4.753424 and the skew-corrected z + (z^2 - 1)/(3 sqrt N)
        N     z_eff      corrected   P_fa(normal T)/1e-6
        1   12.815511   11.951772     3171.901
       10   7.181640   7.029742      216.903
      100   5.491905   5.473259       13.925
     1000   4.983051   4.981056        2.752
    10000   4.825612   4.825408        1.410
  1000000   4.760625   4.760623        1.036
```

The true threshold lies 12.8 standard deviations out for one pulse and
7.2 for ten, and approaches 4.75 only slowly: with a million pulses the
Gaussian threshold still admits 3.6 % too many false alarms. From a
thousand pulses on, the skew correction accounts for the gap to within
1 % of it. For any `N` a radar would integrate, the normal threshold is
too low. Extrapolating a tail from the centre is like drawing a coastline
from its average curvature: the far bays are not on the map.

#### Exercises

**Exercise 3.18.** Find the normal and exact `10⁻⁶` thresholds for
`N = 1000` pulses, and the factor by which the normal one overshoots.

<details><summary>Answer</summary>

`1000 + 4.753424√1000 = 1150.32` against `Gamma(1000).isf(1e-6) = 1157.58`;
the normal threshold gives `P_fa = 2.75 × 10⁻⁶` (Example 3.18).

</details>

**Exercise 3.19.** A search radar tests `10⁶` cells per scan, integrating
ten pulses in each. How many false alarms per scan does the normal
threshold produce? Why is the relative error of `P_fa` what a designer
cares about?

<details><summary>Answer</summary>

`10⁶ × 2.169 × 10⁻⁴ ≈ 217` per scan, against 1 with the exact threshold.
The tracker ([§12.2](12-kalman-sequential.md#122-tracking-the-aircraft))
must open and kill a tentative track for each false alarm, so its load
scales with the false-alarm rate, `P_fa` times the number of tests: a
relative error in `P_fa` is the same relative error in the workload.

</details>

### 3.3.2 Chernoff's Bound and the Rate Function

The right scale for rare events is exponential in `N`, and one
application of Markov's inequality gets the exponent right.

#### The Rate Function

For any `θ > 0`, Markov applied to `e^{θS_N}` gives

    P(S_N ≥ Na) ≤ e^{−θNa} M(θ)^N = exp(−N[θa − ln M(θ)]),

with `M(θ) = E e^{θX}` the *moment generating function* of one term. The
best `θ` defines the *rate function*

    I(a) = sup_θ [θa − ln M(θ)],

and *Chernoff's bound* (Chernoff 1952): `P(S_N ≥ Na) ≤ e^{−N I(a)}` for
`a > μ`. The supremum is a *Legendre transform*, the operation that turns
a Lagrangian into a Hamiltonian. *Cramér's theorem* says the exponent is
the truth, `−(1/N) ln P(S_N ≥ Na) → I(a)`: the bound is loose only by a
factor that grows more slowly than any exponential.

For the unit exponential, `M(θ) = 1/(1 − θ)` for `θ < 1`. Setting the
derivative of `θa + ln(1 − θ)` to zero gives `θ* = 1 − 1/a`, and

    I(a) = a − 1 − ln a.

Near the mean, `I(a) ≈ (a − 1)²/2`, the Gaussian's `(a − μ)²/(2σ²)`:
close in, Chernoff and the CLT agree, and far out the rate function, which
knows the whole law through `M`, takes over.
`statkit.chernoff_pfa(threshold, n_pulses)` returns `e^{−N I(T/N)}`.

**Example 3.19** (The rate function of the exponential, by Legendre
transform). The program maximizes `θa − ln M(θ)` numerically:

```text
--- Example 3.19: The rate function of the exponential, by Legendre transform
I(a) = sup_theta [theta a - ln M(theta)], M(theta) = 1/(1 - theta), theta < 1
       a       theta* (numeric)   1 - 1/a     I(a) (numeric)   a - 1 - ln a
    1.5000     0.333333          0.333333    0.094535         0.094535
    2.0000     0.500000          0.500000    0.306853         0.306853
    3.2710     0.694286          0.694286    1.085928         1.085928
   13.8155     0.927618          0.927618    10.189719         10.189719
```

The numerical transform reproduces the closed forms to nine digits. The
row `a = 3.2710` is the ten-pulse threshold over ten; the last is the
one-pulse threshold `ln 10⁶`, where `N I = 10.19` against
`ln 10⁶ = 13.82`, so the exponent alone overstates the probability by
`e^{3.63} = 37.55` (Exercise 3.20).

#### The Rate Function of a Coin

For a 0/1 shot, `M(θ) = q + p e^θ`, and the same maximization gives the
*relative entropy*

    I(a) = D(a ‖ p) = a ln(a/p) + (1 − a) ln((1 − a)/(1 − p)),

the information-theoretic distance between coins of bias `a` and `p` (the
computational-physics book, §9.2.2, derives it from Sanov's theorem). The
more distinguishable the coins, the faster misleading samples become
improbable. Hoeffding's `2(a − p)²` is a quadratic lower bound on
`D(a ‖ p)` (Pinsker's inequality), which is why Hoeffding is weaker.

**Example 3.20** (Chernoff for a coin: relative entropy as the rate). The
upper tail `P(K ≥ 800)` of 1000 shots at `p = 0.75`:

```text
--- Example 3.20: Chernoff for a coin: relative entropy as the rate
P(K >= 800) for 1000 shots at p = 0.75; D(0.8 || 0.75) = 0.007002 nats, 2(a - p)^2 = 0.005000
  Hoeffding  e^(-2N(a - p)^2)  = 6.7379e-03
  Chernoff   e^(-N D)          = 9.0996e-04
  refined    with prefactor    = 1.1480e-04   (term ratio 0.7500)
  exact                        = 1.0898e-04
Hoeffding/exact = 61.8, Chernoff/exact = 8.35, refined/exact = 1.053
```

`D = 0.007002` against Hoeffding's 0.005, a difference worth `e^{2.0} = 7.4`
over 1000 shots. Chernoff is 8.35 times the truth, the missing prefactor.
The refined estimate supplies it as the computational-physics book,
§9.2.2, does for a fair coin: successive tail terms shrink by
`((1 − a)/a)(p/q) = 0.75`, so the tail is `1/(1 − 0.75) = 4` times its first
term, which Stirling's formula gives as `e^{−ND}/√(2πNa(1 − a))`. The
result is within 5.3 %.

#### Chernoff Thresholds

Setting `e^{−N I(T/N)} = P_fa` and solving for `T` gives a threshold whose
true false-alarm probability is *at most* `P_fa`: never too low. It is a
budget that always overestimates costs, so the project never runs over.

**Example 3.21** (Chernoff thresholds for the radar). The program solves
`N(a − 1 − ln a) = ln 10⁶`:

```text
--- Example 3.21: Chernoff thresholds for the radar
     N   exact T    Chernoff T   P_fa(Chernoff T)   excess (dB)
      1   13.8155    17.6884     2.080e-08          1.07
     10   32.7103    36.8613     4.443e-08          0.52
    100  154.9190   162.1518     6.170e-08          0.20
```

The Chernoff threshold is conservative for every `N` and costs 1.07 dB
for one pulse, 0.52 dB for ten and 0.20 dB for a hundred, an amount a
radar can carry. Set against the normal threshold, too low by factors of
14 to 3000, the trade is clear: a slightly high threshold that is
guaranteed beats a slightly low one that is not.

#### Exercises

**Exercise 3.20.** Apply Chernoff's bound to a single exponential power at
`T = ln 10⁶`. By what factor does it overstate `P_fa`?

<details><summary>Answer</summary>

`I(T) = T − 1 − ln T`, so the bound is `e^{−T} · eT`, which overstates
`P_fa = e^{−T}` by `e ln 10⁶ = 37.55`. Without the Bahadur–Rao prefactor
of [§3.3.3](#333-exponential-tilting-and-the-bahadurrao-prefactor), a
Chernoff bound is right in the exponent only.

</details>

**Exercise 3.21.** Show that a Gaussian's rate function is
`(a − μ)²/(2σ²)`, and compare Chernoff's bound with the exact tail four
standard deviations out.

<details><summary>Answer</summary>

`ln M(θ) = μθ + σ²θ²/2`, and `θa − ln M` is largest at
`θ* = (a − μ)/σ²`, where it equals `(a − μ)²/(2σ²)`. Four standard
deviations out the bound is `e^{−8} = 3.35 × 10⁻⁴` against
`Q(4) = 3.17 × 10⁻⁵`, a factor 10.6, most of it the missing prefactor
`1/(z√(2π)) = 1/10.0`.

</details>

**Exercise 3.22.** A source gives on average `λ = 4` photons per counting
window. Bound the probability of 60 or more photons in 10 windows if the
counts are Poisson, and compare with the exact value.

<details><summary>Answer</summary>

`ln M(θ) = λ(e^θ − 1)`, whose Legendre transform is
`I(a) = a ln(a/λ) − a + λ`. With `a = 6`, `I = 6 ln 1.5 − 2 = 0.43279` and
the bound is `e^{−4.3279} = 0.0132`. The total is Poisson(40), with
`P(n ≥ 60) = 0.00188`: the bound holds and is seven times too large.

</details>

### 3.3.3 Exponential Tilting and the Bahadur–Rao Prefactor

Chernoff's bound misses a factor of order `√N`. Finding it needs one more
idea: change the law so that the rare event becomes typical.

#### Tilting the Law

Multiply the density of one term by `e^{θx}` and renormalize:
`f_θ(x) = e^{θx} f(x)/M(θ)`. The *exponentially tilted* law leans toward
larger values; its mean and variance are `K′(θ)` and `K″(θ)`, with
`K = ln M`. At the Chernoff optimum, `d/dθ[θa − K(θ)] = 0` says
`K′(θ*) = a`: the best tilt moves the mean to the threshold, where the
event `S_N ≥ Na` happens about half the time.

For the unit exponential, `e^{θx}e^{−x}` is again exponential, of rate `1
− θ`; at `θ* = 1 − 1/a` the tilted law is the exponential of mean `a` and
standard deviation `σ_θ = a`. Tilting moves the spotlight from the centre
of the stage to the wing where the rare event happens, then corrects the
brightness so the books still balance.
[§4.3.2](04-monte-carlo.md#432-changing-the-measure) uses the same tilt
for importance sampling.

**Example 3.22** (The tilted law). The program differentiates
`K(θ) = −ln(1 − θ)` numerically and computes the probability of the rare
event under the tilt:

```text
--- Example 3.22: The tilted law
tilt the unit exponential by e^(theta x)/M(theta) at theta* = 1 - 1/a: an exponential of mean a
       a     K'(theta*)   K''(theta*)   a^2      P_tilt(S_10 >= 10a)
   1.5000   1.500000     2.2500      2.2500   0.457930
   2.0000   2.000000     4.0000      4.0000   0.457930
   3.2710   3.271034     10.6997      10.6997   0.457930
under the tilt the rare event is typical: P = Q(10, 10) = 0.457930 for every a
```

Under the tilt the ten-pulse sum is Gamma(10) scaled by `a`, so the rare
event has probability `P(Gamma(10) ≥ 10) = 0.457930` for every `a`: the
lean of Example 3.9 seen from the other side. The rare event has become a
coin toss.

#### The Prefactor

The tilt multiplies the joint density of the `N` terms by
`e^{θS_N}/M(θ)^N`, so for the tail

    P(S_N ≥ Na) = e^{−N I(a)} E_θ*[e^{−θ*(S_N − Na)} 1{S_N ≥ Na}].

The expectation is the missing prefactor. Under the tilt, `S_N − Na` has
mean zero and, by the CLT, a nearly Gaussian density of standard deviation
`σ_θ√N`, worth `1/(σ_θ√(2πN))` near zero. The weight `e^{−θ*y}` confines
the integral to `y` of order `1/θ*`, so

    E ≈ ∫₀^∞ e^{−θ*y} dy/(σ_θ√(2πN)) = 1/(θ*σ_θ√(2πN)).

This is the *Bahadur–Rao* approximation (Bahadur and Ranga Rao 1960); for
the exponential `θ*σ_θ = a − 1`, and

    P(S_N ≥ Na) ≈ e^{−N I(a)} / ((a − 1)√(2πN)),

which `statkit.bahadur_rao_pfa(threshold, n_pulses)` returns.

**Example 3.23** (Bahadur–Rao at a fixed deviation). At `a = 2` the
program compares it with the exact Gamma tail as `N` grows:

```text
--- Example 3.23: Bahadur-Rao at a fixed deviation
a = T/N = 2 fixed: Bahadur-Rao/exact against N
       N   exact tail      Bahadur-Rao     ratio     (ratio - 1) x N
       1   1.353353e-01   2.935253e-01   2.16888   1.1689
      10   4.995412e-03   5.864962e-03   1.17407   1.7407
     100   1.843894e-15   1.881315e-15   1.02029   2.0295
    1000   6.847349e-136   6.861575e-136   1.00208   2.0776
```

The ratio tends to 1 with an error falling like `1/N` (about `2.1/N`). At
`N = 1000` the tail is `10⁻¹³⁶` and the approximation is good to 0.2 %.

#### Four Thresholds Side by Side

The radar fixes `P_fa`, not `a`. As `N` grows the `10⁻⁶` threshold moves
toward the mean, `a = T/N → 1`, and the deviation becomes "moderate"
rather than large.

**Example 3.24** (Four thresholds side by side). The exact, normal and
Chernoff thresholds with their true false-alarm probabilities, and
Bahadur–Rao at the exact threshold:

```text
--- Example 3.24: Four thresholds side by side
     N   exact T    normal T   P_fa(normal T)   Chernoff T   P_fa(Chernoff T)   Bahadur-Rao/exact
      1   13.8155    5.7534    3.172e-03        17.6884     2.080e-08          1.1691
     10   32.7103   25.0316    2.169e-04        36.8613     4.443e-08          1.0680
    100  154.9190  147.5342    1.393e-05       162.1518     6.170e-08          1.0486
at fixed P_fa = 1e-6, a -> 1 and the ratio levels off instead of tending to 1:
    N =   1000: a = 1.15758, Bahadur-Rao/exact = 1.0433
    N = 100000: a = 1.01510, Bahadur-Rao/exact = 1.0412
  the limit is the Gaussian tail's own asymptote: (phi(z)/z)/Q(z) at z = 4.7534 is 1.0410
```

Bahadur–Rao is 17 % high for one pulse, 6.8 % for ten and 4.9 % for a
hundred, within 7 % from ten pulses on. At fixed `P_fa` its error does
not vanish, however. As `a → 1` the event sits a fixed `z = 4.75`
standard deviations out, and Bahadur–Rao reduces to the Gaussian tail's
asymptotic form `φ(z)/z`, which overstates `Q(z)` by 4.1 % there; the
ratio levels off at exactly that value. In the moderate regime the better
tool is the skew-corrected Gaussian of Example 3.18; in the large regime,
Bahadur–Rao.

| Threshold | Too low? | Cost at `N = 10` | Needs |
|---|---|---|---|
| normal `N + z√N` | always | 217 × the false alarms | mean, variance |
| Chernoff | never | 0.52 dB | moment generating function |
| Bahadur–Rao | no guarantee | 6.8 % in `P_fa` | MGF and a root |
| exact `Gamma(N).isf` | no | none | the full law |

#### Exercises

**Exercise 3.23.** Show that for one pulse Bahadur–Rao at the exact
threshold `T = ln(1/P_fa)` is `eT/((T − 1)√(2π))` times the truth, and
evaluate it at `10⁻⁶`.

<details><summary>Answer</summary>

With `N = 1`, `a = T`: `e^{−I(T)} = e^{−T}eT` and the prefactor is
`1/((T − 1)√(2π))`. At `T = 13.8155` the factor is
`2.71828 × 13.8155/(12.8155 × 2.50663) = 1.1691`.

</details>

**Exercise 3.24.** Find the tilted law of a 0/1 shot at the Chernoff
optimum for the fraction `a`. Why is it a good law to simulate from to
estimate `P(K ≥ 800)` in Example 3.20?

<details><summary>Answer</summary>

Tilting gives a Bernoulli shot with `p_θ = pe^θ/(q + pe^θ)`, and the
optimum sets its mean to `a`: a coin of bias 0.8. Under it `K ≥ 800`
happens about half the time, and weighting each hit by
`e^{−θ*K}M(θ*)^N`, the ratio of true to tilted probability, gives an
unbiased estimate of the `10⁻⁴` tail with small relative variance. This
is importance sampling
([§4.3](04-monte-carlo.md#43-importance-sampling)).

</details>

## 3.4 When Averaging Fails

Every theorem so far assumed i.i.d. terms with a finite mean, and most a
finite variance. This sub chapter breaks those assumptions and shows what
replaces the average.

### 3.4.1 A Ratio with No Mean

Ratios of noisy quantities are common in signal processing: a phase from
`Q/I`, a monopulse angle from a difference over a sum. Their law can lack
a mean entirely.

#### Q/I Is Cauchy

Receiver noise `z = I + iQ` has a uniform phase `ϕ` independent of its
envelope
([§1.3.1](01-probability-born-rule.md#131-complex-noise-and-the-rayleigh-envelope)),
so `Q/I = tan ϕ` does not depend on the noise power. Take `ϕ` uniform on
`(−π/2, π/2)` (the other half-circle gives the same tangents); the change
of variables `x = tan ϕ`, `dϕ/dx = 1/(1 + x²)`, gives the *standard
Cauchy* density

    p(x) = (1/π) · 1/(1 + x²).

It is a symmetric bell with quartiles at ±1, but its tails fall only as
`1/(πx²)`, so `∫|x| p(x) dx` diverges logarithmically: no mean, let alone
a variance.

Picture a lighthouse one kilometre off a straight coast that turns to a
uniformly random angle and flashes once. The point where the flash hits
the coast is `tan ϕ` kilometres along it: Cauchy. Most flashes land
within a kilometre or two, but a beam nearly parallel to the coast lands
arbitrarily far away, and those rare enormous values destroy the mean.
The noise phasor is the lighthouse; `I` near zero is the beam grazing the
coast.

**Example 3.25** (Q/I of receiver noise is Cauchy). The program draws 2000
rows of 1000 noise samples (the scale cancels in the ratio, so it uses
unit-variance quadratures):

```text
--- Example 3.25: Q/I of receiver noise is Cauchy
2000 x 1000 values of Q/I (seed 303)
  quartiles -1.0029 -0.0003 +1.0005   (standard Cauchy: -1, 0, +1)
  P(|Q/I| < 1) = 0.499426   (1/2)
  P(|Q/I| > 10) = 0.06359   (1 - (2/pi) arctan 10 = 0.06345)
  largest |Q/I| = 2.446e+06
```

The quartiles are ±1, half the values lie in `(−1, 1)`, and 6.3 % lie
beyond ±10, all within two standard errors. The largest of the two
million values is 2.4 million.

#### The Average of Cauchy Variables

The standard Cauchy characteristic function is `e^{−|t|}` (the Fourier
pair of a Lorentzian line and an exponentially damped oscillation). The
average of `N` independent copies has

    φ_{X̄_N}(t) = [φ(t/N)]^N = (e^{−|t|/N})^N = e^{−|t|},

the law of one copy. The average of `N` Cauchy variables is *exactly* as
spread as one of them. The law of large numbers fails because
`E|X| < ∞` fails, and the CLT because the variance is infinite.

**Example 3.26** (Averaging does not narrow the Cauchy law). The
*interquartile range* (IQR), the distance between the quartiles, measures
spread without a variance; for one standard Cauchy value it is 2. The
program averages the first `N` values of each row:

```text
--- Example 3.26: Averaging does not narrow the Cauchy law
IQR of 2000 sample means of the first N values of each row (one Cauchy variable: 2)
       N    IQR of the means   3 s.e.
       1    1.909              0.211
      10    1.959              0.211
     100    2.069              0.211
    1000    2.009              0.211
```

Averages of 1, 10, 100 and 1000 values all have an IQR of 2 within two
standard errors. A thousand-fold average of `Q/I` is as uncertain as a
single value.

#### One Value Moves the Mean

The average of Cauchy values is dominated by its largest term. The
largest `|X|` of `N` is below `x` with probability `((2/π) arctan x)^N`,
so its median is `m = tan((π/2)2^{−1/N}) ≈ 2N/(π ln 2)`, using
`arctan x ≈ π/2 − 1/x`. It grows in proportion to `N`, so its share
`m/N` of the average never shrinks, and the probability that it alone
moves the average by more than 1 tends to `1 − e^{−2/π} = 0.471`.

**Example 3.27** (One value moves the mean). The program measures the
largest `|Q/I|` in each row of 1000:

```text
--- Example 3.27: One value moves the mean
largest |Q/I| in each row of 1000: median over the rows 920.2 (tan(pi/2 x 2^(-1/N)) = 918.8; 2N/(pi ln 2) = 918.4)
rows whose largest |Q/I| exceeds N = 1000, moving the mean by more than 1: 0.4705 (1 - ((2/pi) arctan N)^N = 0.4710; 1 - e^(-2/pi) = 0.4709)
```

In 47 % of the rows one value shifts the average by more than 1, the
half-width of the Cauchy law's central half. In a finite-variance average
the largest term grows more slowly than `√N` (like `√(2 ln N)` standard
deviations for Gaussian terms) while the sum grows like `N`, so no single term matters. A committee that
averages its members' votes works well until one member can shout
arbitrarily loudly.

#### Exercises

**Exercise 3.25.** Derive the Cauchy law directly as the ratio of two
independent `N(0, s²)` variables.

<details><summary>Answer</summary>

The density of `X = Q/I` is `p(x) = ∫ |i| f(i) f(xi) di = 2∫₀^∞ i
(1/(2πs²)) e^{−i²(1 + x²)/(2s²)} di = 1/(π(1 + x²))`; the variance
cancels, as it must for a ratio.

</details>

**Exercise 3.26.** What fraction of `Q/I` values exceed 10 in magnitude?
100? Compare with the tail approximation `2/(πx)`.

<details><summary>Answer</summary>

`1 − (2/π) arctan 10 = 0.06345` and `1 − (2/π) arctan 100 = 0.006366`,
against `2/(πx)` = 0.0637 and 0.006366. A tenfold higher threshold
removes only a factor ten; for a Gaussian it would remove nearly
everything.

</details>

**Exercise 3.27.** Does the average of `Q/(1 + |I|)` converge? The average
of the phase `atan2(Q, I)`?

<details><summary>Answer</summary>

`|Q/(1 + |I|)| ≤ |Q|`, which has finite moments, so both limit theorems
apply and the average converges to 0. The phase is bounded and its
average converges too. The trouble is division by a quantity that can be
arbitrarily close to zero, not the noise itself.

</details>

### 3.4.2 Medians, Correlations and the Fine Print

When the mean fails, the median often works. When independence fails,
the mean still converges, but more slowly than `1/√N` suggests.

#### The Median Settles

The *sample median*, the middle value of the sorted sample, depends only
on *counts*, and counts are binomial. The median is below `m + δ` exactly
when at least half the values are; their number is
Binomial(`N`, `F(m + δ)`) with `F(m + δ) ≈ ½ + f(m)δ`, `f` the density.
By the CLT for this count the median is below `m + δ` with probability
about `Φ(2f(m)δ√N)`: it is approximately Gaussian about `m` with

    sd(median) = 1/(2 f(m) √N).

For the standard Cauchy law `f(0) = 1/π`, so the standard error is
`π/(2√N) = 0.04967` for `N = 1000`. The median is a vote, not a sum: a
huge value counts once, as "above".
[§5.2.1](05-order-statistics.md#521-the-median-and-the-breakdown-point)
and [§5.3](05-order-statistics.md#53-order-statistics) build the theory of
such *order statistics*.

**Example 3.28** (The median settles). The median of each row of 1000
values of `Q/I`:

```text
--- Example 3.28: The median settles
2000 medians of 1000 values of Q/I (seed 303):
  IQR of the medians 0.0647  (normal, sd pi/(2 sqrt N): 0.0670; 3 s.e. = 0.0052)
  sd of the medians  0.0497  (pi/(2 sqrt N) = 0.04967)
  IQR of the means / IQR of the medians = 31
```

The medians scatter with the predicted standard deviation, and their IQR
agrees with the Gaussian's within two standard errors; the averages of the
same rows were 31 times more spread. The median of a thousand values pins
the centre to ±0.05, where the mean pins it to nothing.

#### Correlated Samples

A Monte Carlo chain, a drifting laser or clutter from successive pulses
gives *correlated* sequences, each value resembling the last. The law of
large numbers still holds for stationary, ergodic sequences, but the 1/√N
law does not hold as written. Exercise 3.1 gave, for correlation `ρᵏ` at
lag `k`,

    Var X̄_N = (σ²/N) [1 + 2 Σ_{k=1}^{N−1} (1 − k/N) ρᵏ] → (σ²/N)(1 + ρ)/(1 − ρ).

The bracket is `2τ_int`, with the *integrated autocorrelation time*
`τ_int = ½ + Σ_{k≥1} ρ(k)` (½ for independent draws), and the sample is
worth `N/(2τ_int)` independent draws, its *effective sample size*. A
pundit who repeats yesterday's opinion with small changes provides many
quotes but few independent views. `statkit.ar1_chain(rho, n, rng, n_chains)`
generates the AR(1) process `x_{t+1} = ρx_t + √(1 − ρ²) ε_t` in its
stationary law, with `ρ(k) = ρᵏ` and `τ_int = (1 + ρ)/(2(1 − ρ))`.

**Example 3.29** (Correlated samples: many quotes, few views). 2000 chains
of 1000 steps with `ρ = 0.9`:

```text
--- Example 3.29: Correlated samples: many quotes, few views
AR(1), rho = 0.9, unit variance; 2000 chains of 1000 (seed 316)
  variance of the sample mean: observed 0.01972; exact 0.01882; i.i.d. formula 1/N = 0.00100
  inflation N Var = 19.72; 2 tau_int = (1 + rho)/(1 - rho) = 19; effective sample size N/(2 tau_int) = 52.6
```

The means are 19 times more variable than the i.i.d. formula says (18.8 at
`N = 1000` from the finite sum; the observed 19.7 agrees within two
standard errors). A thousand correlated samples carry the information of 53
independent ones, and an error bar `σ/√N` would be 4.4 times too small.
[§4.4](04-monte-carlo.md#44-correlated-samples) estimates `τ_int` from the
data; the quantum field dynamics book, §12.3.2, and the
computational-physics book, §10.4.1, meet the same problem in lattice and
Ising simulations.

The table collects what each result needs.

| Result | Needs (beyond i.i.d.) | Gives | Fails for |
|---|---|---|---|
| weak law | a finite mean | convergence in probability | Cauchy |
| strong law | a finite mean | convergence with probability 1 | Cauchy |
| Hoeffding | values in `[0, 1]` | `2e^{−2Nε²}` | pulse powers |
| CLT | `σ² < ∞` | Gaussian scatter `σ/√N` | Cauchy; `10⁻⁶` tails |
| Berry–Esseen | finite third absolute moment | `D_N ≤ Cρ/(σ³√N)` | very heavy tails |
| Chernoff, Cramér | `M(θ) < ∞` near 0 | exponent `I(a)` | power-law tails |
| sample median | `f(m) > 0` | scatter `1/(2f(m)√N)` | flat density at `m` |

#### Exercises

**Exercise 3.28.** What is the standard error of the median of 1000 values
of `Q/I`? For Gaussian data, how much larger is the median's standard
error than the mean's?

<details><summary>Answer</summary>

`π/(2√1000) = 0.04967`, the spread of the medians in Example 3.28. For
`N(μ, σ²)`, `f(μ) = 1/(σ√(2π))`, so the median's standard error is
`√(π/2) σ/√N`, larger by `√(π/2) = 1.2533`: the median gives up 25 % in
precision on Gaussian data to stay finite on Cauchy data.

</details>

**Exercise 3.29.** An AR(1) sequence has `ρ = 0.5`. Find `τ_int` and the
effective sample size of 1000 draws.

<details><summary>Answer</summary>

`τ_int = ½ + Σ 0.5ᵏ = 1.5`, so the effective sample size is
`1000/3 = 333`: a mild correlation already costs two thirds of the data.

</details>

**Exercise 3.30.** Name the assumption that fails, if any, for the average
of: (a) the excitation probabilities over a Rabi scan; (b) successive
range estimates of a tracked aircraft; (c) `Q/I`; (d) a thousand
independent noise powers.

<details><summary>Answer</summary>

(a) Not identically distributed; the average converges to the mean
probability and a Lindeberg-type CLT applies. (b) Neither identically
distributed (the range changes) nor independent (the estimates share the
track's errors); [Chapter 12](12-kalman-sequential.md) uses a Kalman
filter. (c) No mean; use the median. (d) Nothing fails, though the `10⁻⁶`
tail of the sum needs
[§3.3](#33-large-deviations-where-the-sum-remembers).

</details>

## Further reading

- W. Feller, *An Introduction to Probability Theory and Its Applications*, Vol. I, 3rd ed., Wiley, 1968.
- G. Casella and R. L. Berger, *Statistical Inference*, 2nd ed., Duxbury, 2002.
- W. Hoeffding, *Probability inequalities for sums of bounded random variables*, Journal of the American Statistical Association, 1963.
- A. C. Berry, *The accuracy of the Gaussian approximation to the sum of independent variates*, Transactions of the American Mathematical Society, 1941.
- C.-G. Esseen, *On the Liapounoff limit of error in the theory of probability*, Arkiv för Matematik, Astronomi och Fysik, 1942.
- C.-G. Esseen, *A moment inequality with an application to the central limit theorem*, Skandinavisk Aktuarietidskrift, 1956.
- I. G. Shevtsova, *On the absolute constants in the Berry–Esseen type inequalities for identically distributed summands*, arXiv:1111.6554, 2011.
- H. Chernoff, *A measure of asymptotic efficiency for tests of a hypothesis based on the sum of observations*, Annals of Mathematical Statistics, 1952.
- R. R. Bahadur and R. Ranga Rao, *On deviations of the sample mean*, Annals of Mathematical Statistics, 1960.
- A. Dembo and O. Zeitouni, *Large Deviations Techniques and Applications*, 2nd ed., Springer, 1998.
