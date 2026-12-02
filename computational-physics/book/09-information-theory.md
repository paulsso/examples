# Chapter 9 — Information Theory: Shannon, KL, Free Energy

A coin, a heat bath, a chaotic map and a Monte Carlo simulation look like
unrelated objects, yet each is described by a probability distribution, and
each distribution carries a definite amount of uncertainty. Information
theory, founded by Shannon (1948), measures that uncertainty with one
number, the entropy, and the mismatch between two distributions with a
second, the relative entropy or Kullback–Leibler divergence (Kullback and
Leibler, 1951). These two numbers answer three questions a computational
physicist asks constantly: how surprising is this data, how far is this
distribution from equilibrium, and how much new information does this
dynamical system produce per step?

Section 9.1 defines entropy, conditional entropy and mutual information, and
computes the capacity of the noisy channel used by the course program
`main.c`. Section 9.2 introduces the relative entropy, proves it is never
negative, and interprets it through coding, rare events and Gaussians.
Section 9.3 proves that relative entropy *is* free energy: any distribution's
free energy exceeds the equilibrium value by exactly `T·D(p ‖ p_eq)`, which
turns the variational principle of statistical mechanics and the approach to
equilibrium of a Markov chain into statements about information. Section 9.4
reads the logistic map of [Chapter 7](07-logistic-map.md) as a stream of
bits: at `r = 4` it manufactures one bit per iteration, its Lyapunov exponent
`λ = ln 2` expressed in bits.

The formula `−Σ p log p` turns up in three settings in this book, under
three names, and much of the chapter's work is to show that it is one
quantity:

| Setting | The distribution is over | Entropy measures | Where |
|---|---|---|---|
| Communication | symbols of a message | bits needed per symbol | Sections 9.1–9.2 |
| Statistical mechanics | microstates at temperature `T` | thermodynamic `S`, in nats | Section 9.3, [Chapter 10](10-ising.md) |
| Dynamics | symbol sequences of an orbit | bits produced per step | Section 9.4, [Chapters 7](07-logistic-map.md) and [8](08-lorenz.md) |

After this chapter you will be able to compute entropies and divergences
with the right units, use the free-energy identity to reason about the
convergence of the Monte Carlo dynamics of [Chapter 10](10-ising.md),
estimate entropy rates and recognise biased estimates, and judge a histogram
against its sampling noise floor rather than against zero. The program
`book/examples/ch09.c` reproduces every number below, calling the course's
own functions where they exist.

## 9.1 Entropy as a Measure of Uncertainty

Entropy takes a probability distribution and returns a number. This sub
chapter defines it, explains its logarithmic form, and extends it to pairs of
variables, where it measures how much one tells us about the other.

Keep the game of twenty questions in mind throughout. One player picks an
outcome according to `p`; the other must identify it with yes/no
questions. With the best strategy the average number of questions is close
to the entropy in bits. For probabilities `½, ¼, ⅛, ⅛`, ask "is it the
first?", then "the second?", then "the third?": the likely outcome is
settled at once, and the average is 1.75 questions, the entropy of the
distribution. It comes back as a code in Example 9.7.

### 9.1.1 Shannon Entropy

Let a discrete random variable `X` take the value `i` with probability `pᵢ`,
`i = 1, …, n`, where `pᵢ ≥ 0` and `Σpᵢ = 1`.

#### Definition and Units

The **Shannon entropy** of `p` is

    H(p) = −Σᵢ pᵢ log pᵢ ,

with the convention `0 log 0 = 0`, the limit of `x log x` as `x → 0⁺`. The
quantity `−log pᵢ` is the **surprisal** of outcome `i`: a certain event
carries none, a rare one carries a lot, and entropy is the average surprisal.
With `log₂` the unit is the **bit**; with `ln` it is the **nat**, and
`1 bit = ln 2 ≈ 0.693 nats`. This chapter uses both and always says which.

The base of the logarithm only chooses the unit. Since `log_b x = ln x/ln b`,
changing the base rescales every entropy by the same factor, as converting
metres to feet rescales every length. Bits suit yes/no questions and
computer memory; nats suit calculus and the thermodynamics of Section 9.3
([Notation and conventions](00-introduction.md#notation-and-conventions)).

The surprisal also explains why a logarithm appears at all. Surprise should
add up over independent events: two independent fair coins both showing
heads is two bits of news, one per coin, yet its probability `¼` is the
*product* of the separate probabilities. The logarithm is the function that
turns products into sums.

Entropy differs from the familiar measure of spread, the variance, in one
essential way: it sees only the probabilities, never the *values* of the
outcomes. Relabel the faces of a die as `1, 2, 3, 4, 5, 1000` and the
variance explodes, while the entropy stays `log₂ 6`. Entropy measures how
hard the outcome is to guess, not how far apart the outcomes lie. That is
why it applies equally to coin faces, spin configurations and words of a
symbol sequence, none of which needs a numerical value.

Every term is non-negative, so `H ≥ 0`, with equality only when one outcome
is certain; and `H ≤ log n`, with equality for the uniform distribution
(Exercise 9.1). The course's implementation skips zero probabilities:

```c
static double entropy_bits(const double *p, int n)
{
    double h = 0.0;
    for (int i = 0; i < n; i++) {
        if (p[i] > 0) h -= p[i] * log2(p[i]);
    }
    return h;
}
```

**Example 9.1** (Fair and biased coins). A fair coin has
`H = −2·½ log₂ ½ = 1` bit. A coin showing heads 90% of the time has the
**binary entropy**

    H₂(p) = −p log₂ p − (1 − p) log₂(1 − p),    H₂(0.1) = 0.4690 bits.

The program evaluates both, converts the second to nats, and scans `H₂(p)`
over 999 grid points for its maximum:

```text
--- Example 9.1: Fair and biased coins
H(fair coin)   = 1.0000 bits
H(90/10 coin)  = 0.4690 bits = 0.3251 nats
max of H2(p) on a grid of 999 points: 1.0000 bits at p = 0.500
```

The biased coin is less than half as uncertain. A long record of its tosses
is mostly heads and can be compressed to about 0.469 bits per toss, which is
Shannon's operational meaning of `H`: the minimum average number of binary
digits per symbol needed to encode a long message.

A short counting argument lies behind the compression claim. In `n` tosses
of the 90/10 coin the number of tails is close to `0.1n`, with relative
fluctuations of order `1/√n`. Every sequence with exactly that composition
has the same probability,

    0.9^{0.9n} · 0.1^{0.1n} = 2^{n(0.9 log₂ 0.9 + 0.1 log₂ 0.1)} = 2^{−n H₂(0.1)},

and since these *typical* sequences carry almost all the probability, there
are about `2^{nH}` of them, and numbering them takes `nH` bits. This is the
**asymptotic equipartition property**. A physicist will recognise
Boltzmann's `S = ln W`: entropy is the logarithm of the number of states
actually visited.

#### Why −Σ p log p: Shannon's Axioms

Why this formula and not, say, `1 − Σpᵢ²`? Shannon required a measure
`H(p₁, …, pₙ)` that is (i) continuous, (ii) increasing in `n` for equally
likely outcomes, and (iii) obeys **grouping**: if a choice is split into two
successive choices, the total uncertainty is that of the first choice plus
the probability-weighted uncertainty of the second. For three outcomes
grouped as `{1}` and `{2, 3}`,

    H(p₁, p₂, p₃) = H₂(p₁) + (1 − p₁)·H(p₂/(1 − p₁), p₃/(1 − p₁)).

The only such functions are `H = −K Σpᵢ log pᵢ`, with `K > 0` fixing the
unit; Khinchin (1957) gave a rigorous version. The argument in brief:
grouping `mn` equal outcomes into `m` groups of `n` gives
`A(mn) = A(m) + A(n)` for `A(n) = H(1/n, …, 1/n)`, whose only monotone
solution is `A(n) = K log n`. For rational `pᵢ = nᵢ/N`, grouping `N` equal
outcomes into blocks of size `nᵢ` gives `K log N = H(p) + Σpᵢ K log nᵢ`,
hence the formula; continuity extends it to all `p`. A consequence is
**additivity**: for independent `X` and `Y`, `H(X, Y) = H(X) + H(Y)`, the
property that makes thermodynamic entropy extensive.

The rival `1 − Σpᵢ²`, the probability that two independent draws differ,
shows what goes wrong without grouping. It is continuous, largest for the
uniform distribution, and a perfectly good index of diversity. But it does
not add: one fair coin gives `½`, and two independent fair coins give `¾`
rather than `1`. A measure that does not add over independent subsystems
cannot serve as a thermodynamic entropy, nor count the bits of a message.
Grouping is the axiom that enforces additivity, and additivity is what
singles out the logarithm.

**Example 9.2** (The grouping axiom). For `p = (½, ¼, ¼)`, first choose
between outcome 1 and "the rest" (1 bit), then half of the time make a second
fair choice (1 bit, weight ½): 1.5 bits, as the direct formula gives. For
`p = (0.5, 0.3, 0.2)` the second choice is between `0.6` and `0.4`:

```text
--- Example 9.2: The grouping axiom
H(1/2,1/4,1/4) = 1.50000 bits;  H2(1/2) + (1/2) H(1/2,1/2) = 1.50000
H(0.5,0.3,0.2) = 1.48548 bits;  H2(0.5) + 0.5 H(0.6,0.4)   = 1.48548
```

Both decompositions agree to `10⁻¹⁴`; the same bookkeeping, symbol by
symbol, underlies the chain rule below.

#### Exercises

**Exercise 9.1.** Prove `H(p) ≤ log n` for a distribution on `n` outcomes,
with equality only for the uniform one, using a Lagrange multiplier for
`Σpᵢ = 1`.

<details><summary>Answer</summary>

Stationarity of `−Σpᵢ ln pᵢ − μ(Σpᵢ − 1)` gives `−ln pᵢ − 1 − μ = 0`, the same
`pᵢ` for all `i`, so `pᵢ = 1/n` and `H = log n`. The Hessian is diagonal with
entries `−1/pᵢ < 0`, so `H` is strictly concave and this is the unique
maximum. Section 9.2.1 gives a one-line proof:
`log n − H(p) = D(p ‖ uniform) ≥ 0`.

</details>

**Exercise 9.2.** Compute the entropy of a fair die and of the sum of two
fair dice. Why is the second smaller than `2 log₂ 6`?

<details><summary>Answer</summary>

`H(die) = log₂ 6 = 2.585` bits. The sum takes values 2…12 with probabilities
`1/36, 2/36, …, 6/36, …, 1/36`, so `H = 3.2744` bits, well below the 5.17 bits
of the ordered pair. A function of a variable cannot have more entropy than
the variable, `H(f(X)) ≤ H(X)`; here 36 pairs collapse onto 11 sums.

</details>

**Exercise 9.3.** Why does continuity force `0 log 0 = 0`, and what would
`entropy_bits` return if it did not skip `p[i] = 0`?

<details><summary>Answer</summary>

`x log x → 0` as `x → 0⁺` (l'Hôpital on `log x/(1/x)`). In floating point
`log2(0.0) = −inf` and `0·(−inf)` is `NaN`, which poisons the sum. Skipping
zero entries is the numerical form of the convention.

</details>

### 9.1.2 Joint Entropy, Conditional Entropy and Mutual Information

Two variables can share uncertainty. The shared part, the mutual
information, limits how fast a noisy channel can transmit data.

A figure helps, here drawn in words: two overlapping discs. The area of the
left disc is `H(X)`, that of the right disc `H(Y)`, and that of their union
`H(X, Y)`. The overlap is the mutual information `I(X; Y)`. The part of the
left disc outside the overlap is `H(X | Y)`, what is still unknown about `X`
after `Y` is seen, and likewise on the right. Every identity of this
section can be read off the figure (for three variables the picture breaks
down, since the central region can be negative).

#### Chain Rule and Conditional Entropy

For a pair `(X, Y)` with joint distribution `p(x, y)`, the **joint entropy**
`H(X, Y)` is the entropy of `p(x, y)`. The **conditional entropy** is the
uncertainty in `Y` that remains, on average, once `X` is known:

    H(Y | X) = Σₓ p(x) H(Y | X = x) = −Σₓ,ᵧ p(x, y) log p(y | x).

Writing `p(x, y) = p(x) p(y | x)` inside the logarithm of `H(X, Y)` gives the
**chain rule**

    H(X, Y) = H(X) + H(Y | X),

which is grouping again: reveal `X`, then `Y` given `X`. Repeated, it gives
`H(X₁, …, X_k) = Σⱼ H(Xⱼ | X₁, …, Xⱼ₋₁)`, the identity behind Section 9.4.

The conditional entropy is an *average* over `x`, and the averaging
matters. For one particular `x` the remaining uncertainty `H(Y | X = x)` can
exceed `H(Y)`, as when a forecast of "unsettled weather" makes tomorrow
harder to guess than the long-run climate did. On average, though,
knowledge never hurts: `H(Y | X) ≤ H(Y)`, with equality only for independent
variables. The difference is the mutual information below, and Exercise 9.5
shows that it is a relative entropy and therefore never negative.

**Example 9.3** (Entropies of a noisy channel). The **binary symmetric
channel** (BSC) transmits a bit `X` and outputs `Y = X` with probability 0.9,
the flipped bit with probability `f = 0.1`. With a uniform input the joint
probabilities are `0.45` on the diagonal and `0.05` off it:

```text
--- Example 9.3: Entropies of a noisy channel
p(x,y) = 0.45 0.05 0.05 0.45
H(X) = 1.0000  H(Y) = 1.0000  H(X,Y) = 1.4690 bits
H(Y|X) = H(X,Y) - H(X) = 0.4690 bits = H2(0.1)
```

Given the input, the only uncertainty left is whether the channel flipped
it, a 90/10 coin, so `H(Y | X) = H₂(0.1)`. By symmetry `H(X | Y)` is the same.

#### Mutual Information and the Binary Symmetric Channel

The **mutual information** is the reduction in uncertainty about `X` from
observing `Y`:

    I(X; Y) = H(X) − H(X | Y) = H(Y) − H(Y | X) = H(X) + H(Y) − H(X, Y).

It is symmetric, vanishes for independent variables, and equals `H(X)` when
`Y` determines `X`. The **capacity** of a channel is the largest `I` over
input distributions; Shannon's channel coding theorem says that rates below
capacity can be transmitted with vanishing error and rates above cannot.

For the BSC, `H(Y | X) = H₂(f)` whatever the input, so `I = H(Y) − H₂(f)`.
If `P(X = 1) = q`, then `P(Y = 1) = q(1 − f) + (1 − q)f`, and `H(Y) ≤ 1`
with equality exactly when `q = ½`. Hence

    C = 1 − H₂(f),    C(0.1) = 0.5310 bits per use.

It is tempting to say that a channel which delivers 90% of the bits
correctly carries 0.9 bits per use. But the receiver does not know *which*
bits were flipped, and locating the errors costs `H₂(0.1)` bits per use out
of the one bit sent. A channel that marked its lost bits as unreadable, an
erasure channel, would indeed carry 0.9 bits per use.

The coding theorem is also stronger than it first looks. The obvious
defence against noise is to send each bit three times and take a majority
vote. That lowers the error rate from 0.1 to `3f²(1 − f) + f³ = 0.028`, but
cuts the rate to a third of a bit per use, and more repetition drives the
rate to zero along with the error. Shannon showed that long block codes can
push the error to zero at any fixed rate below 0.531.

**Example 9.4** (Capacity of the binary symmetric channel). The course's
`demo_information` computes `I = H(X) + H(Y) − H(X, Y)` for the uniform
input. The book program does the same through `mutual_info_bits(joint, nx,
ny)` and scans the input bias:

```text
--- Example 9.4: Capacity of the binary symmetric channel
uniform input: I(X;Y) = 0.5310 bits (analytic 1 - H2(0.1) = 0.5310)
  P(X=1)    I(X;Y)
  0.1       0.2111
  0.2       0.3578
  0.3       0.4558
  0.5       0.5310
```

A 10% error rate costs almost half the channel. Each row is checked against
`H₂(P(Y=1)) − H₂(0.1)`, and `I` rises monotonically to its maximum at the
uniform input.

#### Exercises

**Exercise 9.4.** Derive `C = 1 − H₂(f)` for the BSC, show the uniform input
achieves it, and evaluate it for `f = 0.1`.

<details><summary>Answer</summary>

`I = H(Y) − H(Y|X) = H(Y) − H₂(f) ≤ 1 − H₂(f)`, since a binary variable has
at most one bit. Equality needs uniform `Y`, i.e.
`q(1 − f) + (1 − q)f = ½`, which for `f ≠ ½` means `q = ½`. For `f = 0.1`,
`C = 0.531` bits, the course's value.

</details>

**Exercise 9.5.** Show that `I(X; Y) = Σ p(x,y) log[p(x,y)/(p(x)p(y))]`, the
relative entropy (Section 9.2) between the joint distribution and the product
of its marginals, and check it for Example 9.3.

<details><summary>Answer</summary>

Write `H(X) = −Σₓ,ᵧ p(x,y) log p(x)`, similarly for `Y`, and combine the
three sums. For the BSC the product distribution is `¼` per cell and the
divergence is 0.5310 bits. Since relative entropy is non-negative, `I ≥ 0`.

</details>

**Exercise 9.6.** For the BSC with `f = 0.1` and `P(X=1) = 0.2`, compute
`P(Y=1)`, `H(Y)` and `I(X;Y)`.

<details><summary>Answer</summary>

`P(Y=1) = 0.2·0.9 + 0.8·0.1 = 0.26`, `H(Y) = H₂(0.26) = 0.8267` bits, and
`I = 0.8267 − 0.4690 = 0.3578` bits, as in the table of Example 9.4.

</details>

## 9.2 Relative Entropy

The second central quantity compares two distributions. It appears in
coding, statistics, large deviations and, as Section 9.3 shows,
thermodynamics.

Entropy answered "how uncertain is `p`?". Relative entropy answers "how
wrong is `q` as a description of `p`?": a mismatch between two
distributions, which vanishes when they agree. Exercise 9.5 met one
instance, the mutual information, which measures how far a joint
distribution is from the product of its marginals.

### 9.2.1 Definition and Gibbs' Inequality

The relative entropy measures how surprised, on average, we are by data from
`p` if we believe `q`.

Picture a weather forecaster whose model gives probabilities `q`, in a
climate whose true frequencies are `p`. Each day she is charged her
surprisal `−log qᵢ` for the weather that occurs; a forecaster with the true
model would be charged `−log pᵢ`. The relative entropy is her average excess
charge per day, and Gibbs' inequality below says it cannot be negative: on
average no model beats the truth.

#### Jensen's Inequality and Gibbs' Inequality

The **relative entropy** or **Kullback–Leibler (KL) divergence** is

    D(p ‖ q) = Σᵢ pᵢ log(pᵢ/qᵢ),

with `0 log 0 = 0`; if `qᵢ = 0` while `pᵢ > 0`, then `D = +∞`. Each term is
a difference of surprisals, `(−log qᵢ) − (−log pᵢ)`, averaged over the true
distribution `p`.

**Gibbs' inequality** states `D(p ‖ q) ≥ 0`, with equality if and only if
`p = q`. The proof uses **Jensen's inequality**: for concave `φ` and weights
`pᵢ`, `Σpᵢ φ(xᵢ) ≤ φ(Σpᵢ xᵢ)`, with equality only when the `xᵢ` are equal.
With `φ = log` and `xᵢ = qᵢ/pᵢ`,

    −D(p ‖ q) = Σ pᵢ log(qᵢ/pᵢ) ≤ log Σ_{pᵢ>0} qᵢ ≤ log 1 = 0.

Equality forces `qᵢ/pᵢ` to be constant, and normalisation then forces
`p = q`. In code:

```c
static double kl_nats(const double *p, const double *q, int n)
{
    double d = 0.0;
    for (int i = 0; i < n; i++)
        if (p[i] > 0) d += p[i] * log(p[i] / q[i]);
    return d;
}
```

Jensen's inequality has a simple picture: the chord joining two points of a
concave curve such as `log` lies below the curve, so the average of the
logarithms is at most the logarithm of the average.

The infinite value when `qᵢ = 0 < pᵢ` is not a technicality. A model that
declares an outcome impossible is refuted by a single occurrence of it, and
the infinite surprisal says exactly that.

**Example 9.5** (Gibbs' inequality for two coins). Let `p` be the fair coin
and `q` the 90/10 coin. Then `D(p ‖ q) = ½ ln(25/9)` and
`D(q ‖ p) = 0.9 ln 1.8 + 0.1 ln 0.2`. The program also draws 100,000 random
pairs on five outcomes and records the smallest `D` and the smallest ratio of
`D` to `½‖p − q‖₁²`:

```text
--- Example 9.5: Gibbs' inequality for two coins
D(fair || 90/10) = 0.5108 nats
D(90/10 || fair) = 0.3681 nats
100000 random pairs on 5 outcomes: min D = 7.40e-04, min D/(||p-q||^2/2) = 1.013
```

No pair gives a negative divergence, and the ratio never drops below 1. That
is **Pinsker's inequality** `D(p ‖ q) ≥ ½‖p − q‖₁²` (nats), a quantitative
Gibbs inequality: a small divergence forces closeness in total variation.

The two measures complement each other. The total variation distance
`½‖p − q‖₁` is a true distance, bounded by 1: the largest difference between
the probabilities that `p` and `q` give to any single event. Relative entropy
is not a distance, but it has the operational meanings of Sections 9.2.2
and 9.3, and Pinsker's inequality converts a bound on it into a bound on the
other.

#### Asymmetry, Not a Metric

Example 9.5 shows `D(p ‖ q) ≠ D(q ‖ p)`, so KL is not a distance. It also
fails the triangle inequality, for a reason visible in a Taylor expansion:
for `q = p + δ` with small `δ` (`Σδᵢ = 0`),

    D(p ‖ p + δ) ≈ ½ Σ δᵢ²/pᵢ = ½ χ²,

so KL behaves like a *squared* distance, and squared distances violate the
triangle inequality just as `(a + b)² > a² + b²`. The quadratic form
`Σδᵢ²/pᵢ` is the Fisher information metric: KL is locally the square of a
genuine Riemannian distance between distributions.

The weights `1/pᵢ` measure each change `δᵢ` relative to `pᵢ`: the same
absolute change matters more for a rare outcome. The vibrating chain of
[Chapter 4](04-normal-modes.md#the-mass-weighted-matrix-d) used the same
device, rescaling each displacement by `√mᵢ` so that the kinetic energy
became a plain sum of squares; here each change is rescaled by `1/√pᵢ`.

**Example 9.6** (The triangle inequality fails). Take Bernoulli
distributions with success probabilities `a = 0.1`, `b = 0.5`, `c = 0.9`.
The second line checks the quadratic form for a coin perturbed by
`ε = 10⁻³`, where `½χ² = 2ε²`:

```text
--- Example 9.6: The triangle inequality fails
D(a||c) = 1.7578   D(a||b) + D(b||c) = 0.3681 + 0.5108 = 0.8789 nats
small perturbation: D(0.5+1e-3 || 0.5) = 2.0000e-06, chi^2/2 = 2.0000e-06
```

The direct route, `0.8 ln 9`, costs exactly twice the route via the midpoint,
as for a squared distance. A spring behaves the same way: the energy stored
grows as the square of the stretch, so two half-stretches together store
half the energy of one full stretch.

The asymmetry matters when fitting. Minimising
`D(p ‖ q)` over a model `q`, as maximum likelihood does, punishes `q` for
being small where `p` has mass, so the fit spreads to cover all of `p`.
Minimising `D(q ‖ p)`, as mean-field theory does (Section 9.3.1), punishes
mass where `p` is small, so the fit locks onto one mode. Fitting a single
Gaussian to a distribution with two well-separated humps shows the
difference plainly. The first choice gives a broad Gaussian straddling both
humps, with much of its mass in the empty valley between them. The second
gives a narrow Gaussian sitting on one hump and ignoring the other.

#### Exercises

**Exercise 9.7.** Prove Gibbs' inequality using `ln x ≤ x − 1`.

<details><summary>Answer</summary>

`−D = Σpᵢ ln(qᵢ/pᵢ) ≤ Σpᵢ(qᵢ/pᵢ − 1) = Σ_{pᵢ>0} qᵢ − 1 ≤ 0`. Equality needs
`qᵢ = pᵢ` wherever `pᵢ > 0`, and then normalisation forces `p = q`.

</details>

**Exercise 9.8.** A histogram `p` has an empty bin where a model `q` has
probability `10⁻⁶`, and a bin where `p > 0` but `q = 0`. What are `D(p ‖ q)`
and `D(q ‖ p)`?

<details><summary>Answer</summary>

Both are infinite: `D(p ‖ q)` because of the bin with `qᵢ = 0 < pᵢ`, and
`D(q ‖ p)` because of the empty bin of `p`. With a model positive
everywhere, `D(p̂ ‖ q)` is always finite, which is why Section 9.4.3
compares histograms in that direction.

</details>

**Exercise 9.9.** Verify Pinsker's inequality for the coins of Example 9.5.

<details><summary>Answer</summary>

`‖p − q‖₁ = 0.4 + 0.4 = 0.8`, so `½‖p − q‖₁² = 0.32`, below both
divergences, 0.5108 and 0.3681 nats.

</details>

### 9.2.2 Coding and Large Deviations

Two operational meanings make KL more than a formula: it is the cost of the
wrong code, and the rate at which misleading samples become improbable.

#### Excess Code Length

A **prefix code** assigns binary codewords so that none begins another,
making concatenated messages decodable. Its lengths obey the **Kraft
inequality** `Σ2^{−ℓᵢ} ≤ 1`, and the expected length `Σpᵢℓᵢ` is minimised,
ignoring integrality, by `ℓᵢ = −log₂ pᵢ`, giving `H(p)`. A code built for a
wrong `q` has `ℓᵢ = −log₂ qᵢ` and expected length, the **cross-entropy**,

    Σ pᵢ(−log₂ qᵢ) = H(p) + D(p ‖ q)/ln 2   bits,

since `−log qᵢ = −log pᵢ + log(pᵢ/qᵢ)`. The divergence is the average number
of extra bits per symbol paid for believing `q` when the truth is `p`.

A picture makes this concrete. Draw all binary strings as a tree: the root
branches into `0` and `1`, each of those into two more, and so on. A prefix
code picks codewords of which none lies below another, and a codeword of
length `ℓ` claims the subtree beneath it, a fraction `2^{−ℓ}` of the tree.
The Kraft inequality says the claims cannot exceed the whole tree. Short
codewords are expensive, so they should go to the commonest symbols; Morse
code follows the same principle, giving the commonest English letter, E, a
single dot.

A code built for the wrong distribution misspends this budget, and the
excess `D(p ‖ q)` is charged on every symbol sent, like a currency-exchange
fee. A compressor tuned to English text and applied to French loses in just
this way.

**Example 9.7** (The price of the wrong code). For `p = (½, ¼, ⅛, ⅛)` the
code `0, 10, 110, 111` achieves `H(p) = 1.75` bits. A code designed for the
uniform `q` uses two bits per symbol:

```text
--- Example 9.7: The price of the wrong code
H(p) = 1.7500 bits (code 0, 10, 110, 111)
expected length with the uniform 2-bit code = 2.0000 bits
excess = 0.2500 bits = D(p||q)/ln 2 = 0.2500 bits
```

With dyadic probabilities the ideal lengths are integers and the identity is
exact. In general, coding long blocks removes the integer overhead, and
`D(p ‖ q)` survives as the irreducible price of the wrong model.

#### Sanov's Theorem

Flip a fair coin `n` times. How unlikely is a fraction of heads of 0.6 or
more? Sanov (1957) answered in general: the probability that the empirical
distribution of `n` independent samples from `q` lands in a set `A` decays as

    P ≈ exp(−n · min_{p∈A} D(p ‖ q)).

Relative entropy is the **large-deviation rate**. For the coin the minimiser
is the boundary point and the rate is `D(a ‖ ½)`.

The minimisation picks the *least unlikely* way for the rare event to
happen. Many empirical distributions lie in `A`, but their probabilities
differ exponentially, so the total is dominated by the one closest to `q` in
relative entropy, as a sum of exponentials is dominated by its largest
term. For the coin, "60% heads or more" almost always happens with very
nearly 60% heads: overshooting costs more exponent.

For the coin the rate can also be seen directly. Stirling's formula gives
`C(n, an) ≈ e^{n S(a)}` up to a prefactor, with `S(a)` the entropy of an
`a`-coin in nats, and multiplying by `2^{−n} = e^{−n ln 2}` leaves the
exponent `S(a) − ln 2 = −D(a ‖ ½)`. The large-deviation rate is the entropy
lost by fixing the fraction of heads, the same counting as the typical
sequences of Example 9.1.

Sanov's formula extends the central limit theorem, which describes
deviations of order `1/√n` with probabilities of order one, to deviations of
fixed size. Near the mean the two agree: by the χ² form of Section 9.2.1,
`D(a ‖ ½) ≈ 2(a − ½)²`, so `e^{−nD} ≈ e^{−2n(a − ½)²}`, the Gaussian tail
with the variance `1/(4n)` of the sample fraction. At `a = 0.6` the
quadratic gives 0.02 against the exact 0.020136; the gap widens with the
deviation, which is where the Gaussian approximation to a tail fails.

The prefactor can be found by hand here. Stirling's formula applied to the
largest term `C(n, an) 2^{−n}` gives `e^{−nD}/√(2πn a(1 − a))`. Successive
terms shrink by `(n − k)/(k + 1) ≈ (1 − a)/a = ρ`, so the tail is a geometric
series:

    P(K ≥ an) ≈ e^{−nD} / [(1 − ρ) √(2πn a(1 − a))],

a case of the refinement by Bahadur and Rao (1960).

**Example 9.8** (Sanov's theorem for coin flips). The program evaluates the
exact binomial tail for `a = 0.6` in logarithms, with `lgamma` and a
log-sum-exp because the terms underflow, and compares:

```text
--- Example 9.8: Sanov's theorem for coin flips
P(at least 60% heads in n fair flips); D(0.6||0.5) = 0.020136 nats
      n    -ln(P)/n    exact/refined
    100    0.035598    0.8720
   1000    0.022715    0.9811
  10000    0.020507    0.9980
```

The rate `−ln P/n` approaches `D` from above, but slowly: the prefactor
shifts it by roughly `ln n/(2n)`, and at `n = 10⁴` the excess over `D` is
still almost 2%. The refined formula is accurate to 0.2% there, with an error
falling like `1/n`. Working in logarithms is the lesson of
[§1.1.2](01-floating-point.md#112-the-rounding-model), where a probability
built as a product of many small factors drifts out of the normal range of
doubles. Here the factors
`C(n, k)` and `2^{−n}` leave the range of doubles separately long before
their product would, and far in the tail the product itself underflows.

#### Exercises

**Exercise 9.10.** Prove `−Σpᵢ log qᵢ = H(p) + D(p ‖ q)` and conclude that
the code built for the true distribution is optimal.

<details><summary>Answer</summary>

Write `log qᵢ = log pᵢ − log(pᵢ/qᵢ)` and average over `p`. Since `D ≥ 0`, the
expected length is at least `H(p)`, with equality only for `q = p`.

</details>

**Exercise 9.11.** Use the code for `q = (⅛, ⅛, ¼, ½)` (lengths 3, 3, 2, 1)
on data from `p = (½, ¼, ⅛, ⅛)`. Find the expected length and the
divergence in bits.

<details><summary>Answer</summary>

`L = ½·3 + ¼·3 + ⅛·2 + ⅛·1 = 2.625` bits and `D = L − H = 0.875` bits:
reversing the probabilities is worse than ignoring them (Example 9.7).

</details>

**Exercise 9.12.** Estimate the probability of at least 700 heads in 1000
fair flips, from the exponent alone and with the prefactor.

<details><summary>Answer</summary>

`D(0.7 ‖ 0.5) = 0.7 ln 1.4 + 0.3 ln 0.6 = 0.082283` nats, so
`e^{−1000D} = 1.84 × 10⁻³⁶`. The prefactor
`1/[(1 − 3/7)√(2π·1000·0.21)] ≈ 0.048` gives `8.8 × 10⁻³⁸`, the exact tail to
within a percent. The bare exponent is off by a factor of 20.

</details>

### 9.2.3 Relative Entropy Between Gaussians

For densities, `D(p ‖ q) = ∫ p ln(p/q) dx`. Unlike the differential entropy
`−∫ p ln p dx`, which depends on the units of `x` and can be negative, the
relative entropy is invariant under smooth changes of variable and stays
non-negative.

The reason fits in one line. Under a change of variable `x = g(u)` both
densities pick up the same Jacobian factor `|g′(u)|`, which cancels in the
ratio `p/q`, like a ratio of two prices quoted in the same currency. The
differential entropy has no second density to cancel against: measuring `x`
in millimetres instead of metres adds `ln 1000` to it. A density cut into
cells of width `h` has a discrete entropy close to `−∫ p ln p dx − ln h`,
which grows without bound as `h → 0`: a real number drawn from a density
carries infinitely many bits. Section 9.4 shows a chaotic map reading them
out one at a time.

#### Deriving the Closed Form

Let `p = N(μ₁, σ₁²)` and `q = N(μ₂, σ₂²)`. Then

    ln(p/q) = ln(σ₂/σ₁) − (x − μ₁)²/(2σ₁²) + (x − μ₂)²/(2σ₂²).

Average over `p`. The second term gives `−½`. For the third, write
`x − μ₂ = (x − μ₁) + (μ₁ − μ₂)`; the cross term averages to zero, so
`⟨(x − μ₂)²⟩_p = σ₁² + (μ₁ − μ₂)²`. Hence

    D(N(μ₁,σ₁²) ‖ N(μ₂,σ₂²)) = ln(σ₂/σ₁) + (σ₁² + (μ₁ − μ₂)²)/(2σ₂²) − ½.

For equal widths this is `(Δμ)²/(2σ²)`, the χ² form of Section 9.2.1.

The closed form splits into two penalties that can be read separately. With
`x = σ₁²/σ₂²`, the width terms combine to `½(x − 1 − ln x)`, which is
non-negative by the inequality `ln x ≤ x − 1` of Exercise 9.7 and vanishes
only for equal widths. The mean term `(μ₁ − μ₂)²/(2σ₂²)` measures the shift
in units of the *model's* width `σ₂`: a shift that is large compared with
the model's spread is a large surprise to the model. That denominator is
what makes the two directions of Example 9.9 so different.

**Example 9.9** (KL between two Gaussians). The program discretises both
densities on `[−20, 20]` with cells of width `h = 10⁻³`, applies `kl_nats` to
the cell probabilities `p(xᵢ)h` and `q(xᵢ)h`, and also computes the reverse
divergence:

```text
--- Example 9.9: KL between two Gaussians
KL(N(0.3,1) || N(-0.5,1.7)) = 0.3143652753 nats (closed form 0.3143652753); reverse = 0.734372
```

Ten digits agree. The reverse divergence is more than twice as large: data
from the broad `N(−0.5, 1.7²)` often fall where the narrow `N(0.3, 1)` is
exponentially small, which badly surprises the narrow model.

#### Discretisation and Spectral Accuracy

Because `h` cancels inside the logarithm, `Σ p(xᵢ)h ln(p(xᵢ)/q(xᵢ))` is
exactly the **midpoint rule** for `∫ p ln(p/q) dx`. For smooth, rapidly
decaying integrands the midpoint and trapezoidal rules converge faster than
any power of `h`. By the Poisson summation formula, the error is a sum of the
integrand's Fourier transform at the grid frequencies `k = 2πm/h`, `m ≠ 0`;
for a Gaussian of width `σ` this behaves like `e^{−2π²σ²/h²}`. It is the
aliasing argument of [Chapter 4](04-normal-modes.md) applied to quadrature,
surveyed by Trefethen and Weideman (2014).

The pendulum chapter met the same phenomenon for a periodic integrand
([§5.3.2](05-pendulum.md#532-spectral-accuracy-of-the-rectangle-rule)).
A Gaussian on the whole line behaves like a periodic function here: it has
no endpoints, so the Euler–Maclaurin endpoint corrections that produce the
`h²` error of the trapezoid rule are absent.

| Integrand | Equal-spaced rule | Error |
|---|---|---|
| smooth, on an interval with endpoints | trapezoid or midpoint | `O(h²)` |
| smooth and periodic, over one period | rectangle (Chapter 5) | geometric in `1/h` |
| smooth, decaying fast on the whole line | midpoint (this section) | like `e^{−2π²σ²/h²}` for a Gaussian |
| with a kink or integrable singularity | any | algebraic in `h` |

**Example 9.10** (Spectral accuracy of the midpoint sum). The same divergence
with coarse cells:

```text
--- Example 9.10: Spectral accuracy of the midpoint sum
  cell width h    |D_h - D|
  2.0             1.98e-02
  1.6             9.37e-04
  1.0             3.07e-08
  0.8             1.29e-12
  0.5             0.00e+00
```

Halving `h` from 1.0 to 0.5 takes the error from `3 × 10⁻⁸` to below
rounding, where the `h²` law of the centred differences of
[§1.3.1](01-floating-point.md#131-truncation-error-and-order) would gain a
factor of 4. The real dangers are a
truncated domain and integrands with kinks or singularities, such as the
arcsine density of Section 9.4, for which convergence is only algebraic.

#### Exercises

**Exercise 9.13.** Derive `D = (μ₁ − μ₂)²/(2σ²)` for equal variances and
evaluate it for `μ₁ − μ₂ = 1`, `σ = 2`.

<details><summary>Answer</summary>

With `σ₁ = σ₂` the logarithm vanishes and `σ²/(2σ²) − ½ = 0`, leaving
`(Δμ)²/(2σ²) = 1/8` nats.

</details>

**Exercise 9.14.** Evaluate the closed form for
`D(N(−0.5, 1.7²) ‖ N(0.3, 1))`.

<details><summary>Answer</summary>

`ln(1/1.7) + (2.89 + 0.64)/2 − ½ = −0.530628 + 1.765 − 0.5 = 0.734372` nats,
matching Example 9.9.

</details>

**Exercise 9.15.** Use `e^{−2π²σ²/h²}` to predict the error ratio between
`h = 1.0` and `h = 2.0` in Example 9.10, and compare.

<details><summary>Answer</summary>

Predicted `e^{−2π²}/e^{−π²/2} = e^{−1.5π²} ≈ 3.7 × 10⁻⁷`; observed
`3.07 × 10⁻⁸/1.98 × 10⁻² ≈ 1.6 × 10⁻⁶`. The order of magnitude agrees. The
integrand is a Gaussian times a quadratic, whose transform carries extra
powers of `k`; that changes the prefactor, not the exponent.

</details>

## 9.3 Relative Entropy Is Free Energy

In a system at temperature `T`, relative entropy is, up to the factor `T`,
the free energy above equilibrium. We use `k_B = 1`, so temperature is in
energy units and entropy `S` in nats, as in [Chapter 10](10-ising.md).

Until now the distributions have described messages and samples; from here
they describe a physical system. Temperature acts as an exchange rate:
multiplying nats by `T` converts them into energy, as a currency rate
converts foreign money into local money.

### 9.3.1 The Variational Principle

In contact with a heat bath, a system occupies microstate `i` of energy `Eᵢ`
with the Boltzmann probability `p_eq,i = e^{−Eᵢ/T}/Z`, where
`Z = Σᵢ e^{−Eᵢ/T}` is the partition function. Jaynes (1957) argued that this
is the maximum-entropy distribution for a given mean energy. The identity
below makes that statement exact.

Jaynes's argument reads statistical mechanics as inference: knowing only
the mean energy, choose the distribution of largest entropy with that mean.
Lagrange multipliers for normalisation and mean energy, as in Exercise 9.1
with one more constraint, give `ln pᵢ = −α − βEᵢ`, the Boltzmann form, with
`β = 1/T` the multiplier of the energy constraint.

#### Nonequilibrium Free Energy

Define the free energy of *any* distribution `p` as

    F[p] = ⟨E⟩_p − T·S[p],    ⟨E⟩_p = Σpᵢ Eᵢ,    S[p] = −Σpᵢ ln pᵢ.

From `ln p_eq,i = −Eᵢ/T − ln Z` we get `Eᵢ = −T ln p_eq,i − T ln Z`, so
`⟨E⟩_p = −T Σpᵢ ln p_eq,i − T ln Z`. Therefore

    F[p] = −T ln Z + T Σ pᵢ ln pᵢ − T Σ pᵢ ln p_eq,i,

that is,

    F[p] = F_eq + T·D(p ‖ p_eq),     F_eq = −T ln Z.

The identity is exact for every `p` and needs nothing but the definitions.

In words: the free energy of any distribution exceeds the equilibrium value
by `T` times its relative entropy from the Boltzmann distribution. The
energy term favours the ground state, the entropy term favours spreading
over all states, and the Boltzmann distribution is the exact compromise.

**Example 9.11** (Free energy of a two-level system). Two states with
energies `0` and `1` at `T = 1`; compare `p = (½, ½)` with equilibrium. By
hand, `F[p] = ½ − ln 2` and `F_eq = −ln(1 + e^{−1})`:

```text
--- Example 9.11: Free energy of a two-level system
p_eq = (0.731059, 0.268941)
F[uniform] = -0.193147   F_eq = -0.313262   T*D(p||p_eq) = 0.120115
```

The difference `0.120115` is the divergence. The uniform distribution has
more entropy than equilibrium but pays more in energy than it gains in `TS`.
The bookkeeping can be checked by hand. The uniform distribution's mean
energy, `½`, exceeds the equilibrium value `0.268941` by `0.231059`. Its
entropy, `ln 2`, exceeds the equilibrium entropy by `0.110944` nats, worth
`0.110944` in energy at `T = 1`. The net cost is the difference, `0.120115`.

#### Boltzmann Minimises F

Since `D ≥ 0` with equality only at `p = p_eq`, `F[p] ≥ F_eq`: the Boltzmann
distribution minimises the free energy. This **variational principle** of
statistical mechanics is not a separate postulate; it *is* Gibbs'
inequality. Physically, `T·D(p ‖ p_eq)` is the maximum work extractable as a
system prepared in `p` relaxes in contact with the bath; KL prices the
nonequilibrium resource. Mean-field theory restricts `p` to a tractable
family, such as independent spins, and minimises `F[p]` within it, which
selects the member closest to `p_eq` in `D(p ‖ p_eq)`. That is the
mode-seeking direction of Section 9.2.1, and it shows: below the transition
of the Ising model of [Chapter 10](10-ising.md) the best product
distribution describes one of the two magnetised states, not their
symmetric mixture.

The work interpretation also runs backwards: preparing `p` from
equilibrium costs at least `T·D(p ‖ p_eq)`. Erasing one bit of memory, a
two-state memory with equal energies taken from the uniform distribution to
a definite state, raises `D` from 0 to `ln 2` and so costs at least `T ln 2`
of work. This is **Landauer's principle** (Landauer, 1961), the
thermodynamic price of forgetting.

**Example 9.12** (The variational principle, tested). Draw 16 energies in
`[0, 3]`, set `T = 1.3`, and test the identity on 1000 random distributions
(normalised cubes of uniform numbers, so some are sharply peaked), computing
`⟨E⟩`, `S` and `D` independently. The generator is seeded as in
`theory_examples.c`:

```text
--- Example 9.12: The variational principle, tested
1000 random p: max |F[p] - F_eq - T KL(p||p_eq)| = 2.0e-15, min KL = 2.931e-01
```

The identity holds to rounding error, and no random distribution comes
closer to equilibrium than `D = 0.29` nats; every one has a higher free
energy.

#### Exercises

**Exercise 9.16.** Show directly that `⟨E⟩_eq − T·S[p_eq] = −T ln Z`.

<details><summary>Answer</summary>

`S[p_eq] = −Σp_eq,i(−Eᵢ/T − ln Z) = ⟨E⟩_eq/T + ln Z`; multiply by `T` and
subtract from `⟨E⟩_eq`. The program confirms it for Example 9.11.

</details>

**Exercise 9.17.** For the two-level system, find the limit of
`T·D(uniform ‖ p_eq)` as `T → 0`, and evaluate it at `T = 0.01`.

<details><summary>Answer</summary>

`T·D = (½ − T ln 2) + T ln(1 + e^{−1/T}) → ½`; at `T = 0.01` it is 0.493069.
At low temperature the excess free energy is just the excess energy, `½`
above the ground state. The divergence itself grows like `1/(2T)`.

</details>

### 9.3.2 The H-Theorem for Markov Chains

A Monte Carlo simulation, such as the Metropolis algorithm of
[Chapter 10](10-ising.md), produces a sequence of distributions
`p₀, p₁, p₂, …` approaching `p_eq`. Relative entropy measures the progress.
Section 9.3.1 showed where the system ends up; this section shows how it
gets there, and why it cannot turn back. Both tools are already familiar:
eigenvalues give the rate, and Gibbs' inequality gives the direction.

#### Stochastic Matrices and Stationary Distributions

A **Markov chain** on `n` states is defined by a **stochastic matrix** `P`:
`Pᵢⱼ ≥ 0` is the probability of moving from `i` to `j`, and rows sum to 1.
A distribution, as a row vector, evolves as `p_{t+1} = pₜP`; a **stationary
distribution** satisfies `πP = π`. The Metropolis rule proposes `i → j`
symmetrically and accepts with probability `min(1, e^{−(Eⱼ−Eᵢ)/T})`, which
gives **detailed balance** `πᵢPᵢⱼ = πⱼPⱼᵢ` for the Boltzmann `π`; summing
over `i` shows `π` is stationary.

Detailed balance has a spectral consequence. With `Π = diag(π)`, the matrix
`S = Π^{1/2} P Π^{−1/2}`, `Sᵢⱼ = √(πᵢ/πⱼ) Pᵢⱼ`, is symmetric and similar to
`P`, so `P` has real eigenvalues, which the Jacobi method of
[Chapter 2](02-linear-algebra.md) computes reliably. One eigenvalue is 1;
the others satisfy `|λ| ≤ 1`, and the second-largest modulus `|λ₂|` sets the
speed of convergence.

The symmetrisation is the trick that produced the mass-weighted matrix
`D = M^{−1/2} K M^{−1/2}` of
[Chapter 4](04-normal-modes.md#the-mass-weighted-matrix-d), with `√πᵢ` in
place of the masses. There too the eigenvectors of the original matrix are
orthogonal in a weighted inner product, with weights `mᵢ` there and `1/πᵢ`
here (Exercise 9.19).

Iterating `p_{t+1} = pₜP` is the power iteration of
[§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration) applied to
`Pᵀ`. The dominant eigenvalue is 1, with eigenvector `π`, and the other
components of `p₀` decay like `λₖᵗ`, the slowest with ratio `|λ₂|`. In
Chapter 2 we wanted the eigenvector and the convergence was the cost; here
the eigenvector is known, and the convergence *is* the physics: the
thermalisation of the simulation.

**Example 9.13** (A Metropolis chain on an energy ladder). Six levels
`Eᵢ = i`, `i = 0, …, 5`, at `T = 1.5`. From level `i`, propose `i ± 1` with
probability ½ each; a proposal off the ladder is rejected. The program checks
stochasticity, stationarity and detailed balance, then symmetrises and calls
`jacobi_eigenvalues`:

```text
--- Example 9.13: A Metropolis chain on an energy ladder
T = 1.5, levels E = 0..5, pi = Boltzmann:
  pi = 0.4957 0.2545 0.1307 0.0671 0.0344 0.0177
  max |row sum - 1| = 0.0e+00   max |pi P - pi| = 5.6e-17   max detailed-balance defect = 2.8e-17
  eigenvalues of P: 1.0000 0.8638 0.6016 0.2433 -0.1150 -0.3772
  second-largest modulus |lambda_2| = 0.8638
```

All defects are at rounding level and the eigenvalues other than 1 lie
strictly inside `(−1, 1)`. The **spectral gap** `1 − |λ₂| = 0.136` means a
perturbation of equilibrium shrinks by about 14% per step.

#### Monotone Decay of D(pₜ ‖ π)

The **data-processing inequality** states that for any stochastic `P` with
`πP = π`,

    D(pP ‖ πP) ≤ D(p ‖ π),   so   D(p_{t+1} ‖ π) ≤ D(pₜ ‖ π):

a stochastic map cannot make two distributions more distinguishable
(Exercise 9.18). Through the free-energy identity, `F[pₜ]` never rises. This
is the **H-theorem** for Monte Carlo dynamics and the second law stated as an
information inequality. It is `F`, not `S`, that is monotone; at fixed
temperature `S` can fall (Exercise 9.20).

The data-processing inequality has an everyday form: a photocopy of a
photocopy never sharpens the image. A stochastic step blurs the difference
between the current distribution and equilibrium, and since equilibrium is
unchanged by the blur, the distribution must drift towards it.

Compare Boltzmann's H-theorem for a dilute gas, which needed the assumption
of molecular chaos and drew the reversibility objection: Hamiltonian
dynamics preserves phase-space volume
([§6.1.2](06-coupled-systems.md#612-conserved-quantities-and-phase-space-volume)),
so the fine-grained entropy of an isolated system cannot change. The same
holds for a deterministic, invertible step: a permutation matrix that
preserves `π` only relabels states of equal probability and leaves
`D(pₜ ‖ π)` constant. The Markov chain decreases `D` because its transitions
are genuinely random. In a simulation the arrow of time is put in by hand,
through the random-number generator.

Near equilibrium, `pₜ − π ≈ cλ₂ᵗv₂` for the slowest mode, and the χ² form
`D ≈ ½Σ(pₜ − π)ᵢ²/πᵢ` gives `D ∝ λ₂^{2t}`: successive divergences have ratio
`λ₂²`. The squaring has the same origin as the quadratic accuracy of the
Rayleigh quotient in
[§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration). `D` is a
quadratic function of the deviation near its minimum, so it converges with
the square of the deviation's rate, as the eigenvalue estimate of
Example 2.14 converged with the square of the vector's rate.

**Example 9.14** (The H-theorem on the ladder). Start at the top level,
`p₀ = (0, 0, 0, 0, 0, 1)`, and iterate with `markov_step`:

```text
--- Example 9.14: The H-theorem on the ladder
    t    D(p_t || pi) [nats]
    0    4.035196e+00
    1    3.008715e+00
    2    2.371933e+00
    5    1.165220e+00
   10    3.182321e-01
   20    2.152938e-02
   40    7.032177e-05
   60    2.032547e-07
D(61)/D(60) at t = 60: 0.746256   |lambda_2|^2 = 0.746195
```

The initial value is the surprisal of the top level, `−ln π₅ = 4.035`. The
program checks that `D` falls at each of the 60 steps, and the late-time
ratio matches `λ₂²` to four digits; the residual is the next mode, not yet
extinct. The thermalisation period of a Monte Carlo run, of order
`1/(1 − |λ₂|)` steps, is exactly the wait for this divergence to become
negligible. The same spectral gap returns in Chapter 10 from the other
side, as the autocorrelation time of samples taken after equilibrium has
been reached
([§10.4.1](10-ising.md#1041-autocorrelation-and-error-bars)).

#### Exercises

**Exercise 9.18.** Prove `D(pP ‖ πP) ≤ D(p ‖ π)` using the **log-sum
inequality** `Σaᵢ log(aᵢ/bᵢ) ≥ (Σaᵢ) log(Σaᵢ/Σbᵢ)` for `aᵢ, bᵢ ≥ 0`.

<details><summary>Answer</summary>

For each column `j`, take `aᵢ = pᵢPᵢⱼ`, `bᵢ = πᵢPᵢⱼ`:
`(pP)ⱼ log[(pP)ⱼ/(πP)ⱼ] ≤ Σᵢ pᵢPᵢⱼ log(pᵢ/πᵢ)`. Sum over `j` and use
`ΣⱼPᵢⱼ = 1`. The log-sum inequality is Jensen for the convex function
`(a, b) ↦ a log(a/b)`.

</details>

**Exercise 9.19.** Show that the late-time ratio `D(p_{t+1} ‖ π)/D(pₜ ‖ π)`
tends to `λ₂²`. What changes if the slowest eigenvalue is negative?

<details><summary>Answer</summary>

Expand `pₜ − π = Σₖ cₖλₖᵗuₖ` in left eigenvectors, orthogonal in the `1/π`
inner product because `S` is symmetric. Then `D ≈ ½Σₖ cₖ²λₖ^{2t}` with no
cross terms, dominated by the largest `|λₖ| < 1`. A negative eigenvalue
makes the deviation flip sign each step, but `D` depends on `λ²` and still
decays monotonically.

</details>

**Exercise 9.20.** Start the ladder chain from the uniform distribution and
show that `S[pₜ]` and `F[pₜ]` both decrease. Does this contradict the second
law?

<details><summary>Answer</summary>

`S` falls monotonically from `ln 6 = 1.7918` to the equilibrium 1.3307 nats,
while `F` also falls. The system exchanges heat with a bath, so its own
entropy need not grow; the free energy, equivalently the total entropy of
system plus bath, is what cannot move the wrong way.

</details>

## 9.4 Entropy Rates and Chaos

A deterministic map produces a definite orbit, so where could information
come from? From the initial condition: chaos amplifies its unresolved digits
until they become visible. This sub chapter measures that production for the
logistic map `x ↦ r x(1 − x)` of [Chapter 7](07-logistic-map.md), and asks
how much of a measured entropy is sampling noise.

A physical picture helps. A baker kneading dough stretches it to twice its
length and folds it back, over and over; two raisins that start close
together soon sit on opposite sides of the loaf. The logistic map at
`r = 4` is this baker in one dimension: by the tent-map conjugacy of
[§7.4.2](07-logistic-map.md#742-the-map-at-r--4) each step stretches by two
and folds at `x = ½`, reading off the next binary digit of the initial
condition. An observer who sees only which half the point is in receives a
fresh bit at each step, buried in the initial condition below any precision
the observer could have specified. Chapter 7 measured this as the Lyapunov exponent of
[§7.4.1](07-logistic-map.md#741-definition-and-periodic-orbits); here it is
measured as information.

### 9.4.1 Block Entropies and the Entropy Rate

To apply Shannon's theory to an orbit, we turn the real numbers `xₜ` into
symbols.

#### Symbol Sequences and Block Entropy

The course's **symbolic dynamics** emits `sₜ = 0` if `xₜ < ½` and `sₜ = 1`
otherwise; the cut is at the critical point, where the map folds
(Section 9.4.2 explains why that matters). The **block entropy** `H_k` is the
entropy of the `k`-symbol words, counted by sliding a window along the
string, and the **entropy rate**

    h = lim_{k→∞} H_k / k   (bits per step)

is the information per symbol that cannot be predicted from the past. The
course's `logistic_entropy_rate(r, k)` returns `H_k/k` from 200,001 words
after a 1000-step transient; the book's `block_entropy` shifts each new
symbol into a `k`-bit integer:

```c
for (long i = 0; i < n + k - 1; i++) {
    x = r * x * (1 - x);
    blk = ((blk << 1) | (x >= cut ? 1u : 0u)) & mask;
    if (i >= k - 1) cnt[blk]++;
}
```

Symbolisation keeps one bit of `xₜ` per step, like a lamp that shows only
whether the point is left or right of centre. Section 9.4.2 shows that, for
the right cut, this crude device loses nothing in the long run.

**Example 9.15** (The course's entropy rate). `H_8/8` at a chaotic and a
periodic parameter, with the Lyapunov exponent of Chapter 7 from
`lyapunov_logistic`:

```text
--- Example 9.15: The course's entropy rate
H_8/8 at r = 4.0: 1.000 bits/step;  at r = 3.2: 0.000 bits/step
Lyapunov exponent at r = 4: 0.693146, lambda/ln 2 = 1.000 bits/step
r = 3.2 two-cycle: 0.5130 and 0.7995, both >= 1/2, so every symbol is 1
```

At `r = 4` the map produces one bit per step, and so does `λ/ln 2`: a
separation that doubles every step reveals one new binary digit of the
initial condition per step. At `r = 3.2` the orbit settles on the 2-cycle
`x± = (r + 1 ± √((r − 3)(r + 1)))/(2r)`, and the fine print matters: *both*
points lie above ½, so the stream is all ones and `H_k = 0` even before
dividing by `k`. That is a coincidence of this parameter, not a property of
periodic orbits.

The three parameters used in this sub chapter sample the regimes of the
bifurcation diagram of
[§7.1.2](07-logistic-map.md#712-period-doubling-and-the-bifurcation-diagram).
The next two examples fill in the middle row:

| `r` | attractor | Lyapunov exponent | entropy rate `h` | excess entropy `C` |
|---|---|---|---|---|
| 3.2 | 2-cycle | negative | 0 | 0 (both points give symbol 1) |
| 3.5 | 4-cycle | negative | 0 | 2 bits |
| 4.0 | chaotic, arcsine density | `ln 2` | 1 bit per step | 0 |

A negative exponent means no information is produced, whatever the symbols
look like; the excess entropy records only how much must be learned to find
the phase of the cycle. The table anticipates Pesin's identity of
Section 9.4.2: the entropy rate follows the positive part of the exponent.

#### Two Estimators and the Excess Entropy

The chain rule gives a second estimator, the **conditional entropy**

    h_k = H_{k+1} − H_k = H(s_{k+1} | s₁, …, s_k),

the uncertainty of the next symbol given the previous `k`. It is
non-increasing in `k` and also converges to `h`. Write
`H_k = kh + C + (terms vanishing as k → ∞)`, where

    C = lim_{k→∞} (H_k − k h)

is the **excess entropy**: the information the past shares with the future,
or the information needed to synchronise with the process (Crutchfield and
Feldman, 2003). Then

    H_k/k = h + C/k + …,     h_k = h + (only the vanishing terms),

so the block average converges like `1/k`, polluted by `C`, while the
conditional estimator converges much faster.

A taxi meter is a good model. A ride costs a fixed flag-drop fee `C` plus
`h` per kilometre, so a ride of `k` kilometres costs `H_k = C + hk`. The
total divided by the distance, `H_k/k`, overstates the rate on a short ride
and approaches `h` only like `1/k`. The price of one more kilometre,
`H_{k+1} − H_k`, is `h` exactly once the meter is running. The excess
entropy is the flag-drop fee: a one-time charge for learning where in its
pattern the process is.

**Example 9.16** (Two estimators of the entropy rate). Both estimators at
`k = 8` with `n = 2 × 10⁵` words:

```text
--- Example 9.16: Two estimators of the entropy rate
symbolic dynamics, partition at x = 1/2, n = 2e5:
   r     H_8/8    h_8 = H_9 - H_8
  4.0   0.9999   0.9991
  3.5   0.2500   0.0000
  3.2   0.0000   0.0000
```

At `r = 3.5` the orbit is a 4-cycle visiting both halves. The block
estimator reports exactly `2/8` bit per step, although a periodic orbit
produces no information; the conditional estimator reports zero. At `r = 4`
the deficit `h_8 = 0.9991` is the finite-sample bias of Section 9.4.3:
512 word types counted from `2 × 10⁵` samples.

#### Excess Entropy of a Periodic Orbit

For a period-`q` orbit whose phases produce distinct words, once every
`k`-word identifies the phase, `H_k = log₂ q`, `h = 0` and `C = log₂ q`. The
block estimator then decays only as `log₂ q / k`.

**Example 9.17** (Excess entropy of the 4-cycle). The program finds the
attracting cycle at `r = 3.5` and tabulates `H_k`:

```text
--- Example 9.17: Excess entropy of the 4-cycle
r = 3.5 attracting 4-cycle: 0.5009 0.8750 0.3828 0.8269
   k   H_k     H_k/k   h_k = H_{k+1} - H_k
   1   0.8113  0.8113  0.6887
   2   1.5000  0.7500  0.5000
   3   2.0000  0.6667  0.0000
   4   2.0000  0.5000  0.0000
   5   2.0000  0.4000  0.0000
   6   2.0000  0.3333  0.0000
   7   2.0000  0.2857  0.0000
   8   2.0000  0.2500  0.0000
   9   2.0000  0.2222  0.0000
excess entropy C = lim (H_k - k h) = 2.0000 bits
```

Three of the four points exceed ½, so the symbol cycle is `0111`. One-symbol
words give `H₁ = H₂(¼) = 0.811`; two-symbol words `01, 11, 11, 10` give
`H₂ = 1.5`; from `k = 3` the four words `011, 111, 110, 101` are distinct,
so `H_k = 2` and `C = 2` bits. The conditional estimator is zero only from
`k = 3`, the synchronisation length. The point `0.5009` lies within `10⁻³` of
the cut: a slightly smaller `r` would change the symbols without changing the
dynamics.

#### Exercises

**Exercise 9.21.** Show `H_k/k − h ≈ C/k` and estimate `C` for `r = 3.5`
from the `k = 8` row of Example 9.16.

<details><summary>Answer</summary>

Divide `H_k = kh + C + o(1)` by `k`. At `r = 3.5`,
`C ≈ H_8 − 8h_8 = 8 × 0.25 − 0 = 2` bits, the information needed to locate
the phase of a 4-cycle.

</details>

**Exercise 9.22.** For independent 90/10 coin tosses, find `H_k`, `h_k` and
`C`.

<details><summary>Answer</summary>

`H_k = k H₂(0.1) = k × 0.4690` bits, so `H_k/k = h_k = 0.4690` for all `k`
and `C = 0`: with no memory to synchronise to, both estimators are exact at
`k = 1`.

</details>

**Exercise 9.23.** Explain why the 2-cycle at `r = 3.2` gives `H_k = 0`
while the 4-cycle at `r = 3.5` gives `H_k = 2`, and construct a partition for
which the 2-cycle gives `H_k/k = 1/k`.

<details><summary>Answer</summary>

Both points of the 2-cycle (0.5130 and 0.7995) lie in the same cell, so the
stream carries no phase information. A cut between them, e.g. at `0.65`,
gives `0101…`, so `H_k = 1` bit for all `k`, `H_k/k = 1/k`, and `C = 1` bit.

</details>

### 9.4.2 Kolmogorov–Sinai Entropy and Pesin's Identity

The entropy rate depends on the partition used to make symbols. Which
partition reveals the map's true information production?

#### Generating Partitions

The **Kolmogorov–Sinai (KS) entropy** `h_KS` of a map with invariant measure
`μ` is the supremum of the entropy rate over finite partitions. A partition
is **generating** if a point's infinite symbol sequence determines the point
(almost surely); such a partition attains the supremum. For the logistic map
the cut at the critical point is generating: each half maps monotonically
onto its image, so the symbols record which branch was taken and the orbit
can be traced uniquely. A cut at, say, `x = 0.3` leaves the critical point
inside a cell, where the points `½ ± δ` share symbol and image and cannot be
told apart.

In the language of the twenty questions of Section 9.1, the cut is the
question asked at every step, and a generating partition is one whose
answers eventually pin the point down. The cut at the critical point says
which monotone branch the orbit used, and a branch can be followed
backwards uniquely. A cut at `0.3` asks a question whose answer is partly
predictable from earlier answers; part of each question is wasted, and the
measured entropy rate falls short.

At `r = 4` the conjugacy `x = sin²(πy/2)` turns the map into the **tent map**
`y ↦ 1 − |1 − 2y|`, because `4 sin²(πy/2) cos²(πy/2) = sin²(πy)`. The tent
map stretches each half of `[0, 1]` uniformly over the whole interval, so it
preserves the uniform measure, and the cut `x = ½` becomes `y = ½`. Each
`k`-word is an interval of `y` of length exactly `2^{−k}`, so the symbols are
independent fair bits, a **Bernoulli shift**, with `H_k = k`. Transforming
the uniform density of `y` back to `x` gives the arcsine density
`ρ(x) = 1/(π√(x(1 − x)))`, the invariant density measured in
[§7.4.2](07-logistic-map.md#the-invariant-density).

A deterministic map that emits independent fair bits may sound
paradoxical, but the book's xorshift* generator
([Introduction](00-introduction.md#notation-and-conventions)) does the same
on purpose. The difference lies in the supply of bits: the tent map draws on
an initial condition of unlimited precision, a generator recycles a finite
state, and a floating-point tent map dies once the binary digits of its
starting value are used up
([§7.4.3](07-logistic-map.md#743-floating-point-and-shadowing)).

**Example 9.18** (The bit shift at r = 4). The program counts the 256
eight-symbol words over `2²²` steps, compares each frequency with `1/256`
(relative standard deviation `√(256/n)` per count), and measures the
conditional entropy for the cut at `x = 0.3`:

```text
--- Example 9.18: The bit shift at r = 4
8-blocks seen: 256 of 256; max relative deviation from 1/256 = 0.0189 (one-sigma noise 0.0078)
cut at x = 0.3 (not generating): h_10 = 0.7737 bits/step < 1
```

Every word appears, and the largest deviation, 2.4 standard deviations, is
typical for the maximum of 256 fluctuations. The non-generating cut misses
almost a quarter of the information: the dynamics is unchanged, but the
measuring device is blind to part of it.

#### Pesin's Identity

Nearby orbits separate by `e^λ` per step, so after `t` steps an uncertainty
`ε` grows to `εe^{λt}`; to keep predicting we need `λt/ln 2` more bits of the
initial condition. **Pesin's identity** (Pesin, 1977) makes this exact:

    h_KS = Σᵢ λᵢ⁺,

the sum of the positive Lyapunov exponents, for smooth systems with an
absolutely continuous invariant measure, as the logistic map has for a
positive-measure set of parameters including `r = 4`. In general only
Ruelle's inequality `h_KS ≤ Σλᵢ⁺` holds. In bits per step, `h = λ/ln 2`; for
the Lorenz system of [Chapter 8](08-lorenz.md) it predicts about 1.3 bits per
unit time.

Pesin's identity can be read as a budget. An initial condition known to
`b` bits supports prediction for about `b/h` steps, after which every known
bit has been used; the prediction horizon `ln(Δ/δ₀)/λ₁` of
[§8.2.3](08-lorenz.md#823-predictability-and-finite-time-exponents) is the
same statement in other units. Each extra decimal digit of accuracy is
`log₂ 10 ≈ 3.32` bits, and at `h = λ/ln 2` bits per unit time it buys
`ln 10/λ` more time, the fixed return on better data of Chapter 8. For the
logistic map at `r = 4`, the 53 bits of a double last about 53 steps, as
Exercise 7.19 found.

Why only the positive exponents? A contracting direction makes
distinguishable states indistinguishable: it destroys information about the
past but creates no uncertainty about the future. The Lorenz spectrum of
[§8.3](08-lorenz.md#83-the-lyapunov-spectrum) shows the split: `λ₁ > 0`
produces the 1.3 bits per unit time, the zero exponent along the flow
nothing, and the negative `λ₃` makes the sum negative, the volume
contraction behind the fractal dimension of
[§8.3.3](08-lorenz.md#833-exact-constraints). Ruelle's inequality is strict
when the invariant measure is not smooth along the unstable directions, for
instance on the chaotic set of the transient chaos of
[§8.4.1](08-lorenz.md#841-below-the-hopf-point-ρ--20), which orbits leave:
part of the stretching then goes into escape rather than into information.

**Example 9.19** (Pesin's identity across the chaotic band). The program
compares `λ/ln 2` from `lyapunov_logistic` with `h_12` from `2²²` words:

```text
--- Example 9.19: Pesin's identity across the chaotic band
   r     lambda/ln2   h_12 (n = 2^22)   difference
  3.7    0.5123       0.5257            +0.0133
  3.8    0.6236       0.6321            +0.0085
  3.9    0.7152       0.7205            +0.0053
  4.0    1.0000       0.9993            -0.0007
```

Agreement is within 3%. For `r < 4` the estimate lies above `λ/ln 2`, as it
must since `h_k` decreases toward `h`: the symbol process has long memory,
and words of length 12 do not yet capture it. At `r = 4` it lies slightly
*below*, because `2¹³` word types counted from `2²²` samples bias the
plug-in estimate low. Choosing `k` balances these opposite errors. The
comparison tests two independent computations against each other: `λ` comes
from derivatives along one orbit, `h_12` from symbol statistics that never
look at a derivative.

#### Exercises

**Exercise 9.24.** Compute `λ = ∫ ln|4(1 − 2x)| ρ(x) dx` at `r = 4`.

<details><summary>Answer</summary>

Substitute `x = sin²(πy/2)`, so `ρ dx = dy` and `1 − 2x = cos(πy)`:
`λ = ln 4 + ∫₀¹ ln|cos πy| dy = ln 4 − ln 2 = ln 2`.

</details>

**Exercise 9.25.** Derive the arcsine density from the tent-map conjugacy
and show `P(x < ½) = ½` at `r = 4`.

<details><summary>Answer</summary>

With `y` uniform, `dx/dy = π sin(πy/2) cos(πy/2) = π√(x(1 − x))`, so
`ρ = 1/(π√(x(1 − x)))`. The cumulative distribution `(2/π) arcsin √x`
equals `½` at `x = ½`. Example 9.21 uses it for exact bin masses.

</details>

### 9.4.3 Sampling Noise and Estimation Bias

Every entropy in this sub chapter was estimated from a finite sample. The
resulting bias also gives a criterion for comparing histograms with theory.
Every experimentalist knows that a finite sample brings random error; the
twist here is that the error of an entropy estimate is also systematic,
always in the same direction.

#### The Plug-in Estimator Is Biased Low

The **plug-in estimator** uses observed frequencies `p̂ᵢ = nᵢ/n` and
computes `Ĥ = H(p̂)`. Since `H` is concave, Jensen gives
`E[H(p̂)] ≤ H(E[p̂]) = H(p)`: fluctuations make a sample look more ordered
than its source. A small opinion poll shows the effect. Ask ten people a
question with eight possible answers and some answers will receive no votes
at all, so opinion looks more concentrated than it is; a large poll fills
in the missing answers and the apparent order fades.

Writing `p̂ᵢ = pᵢ + δᵢ`, with multinomial moments
`E[δᵢ] = 0` and `E[δᵢ²] = pᵢ(1 − pᵢ)/n`, and expanding to second order,

    E[Ĥ] ≈ H − Σᵢ E[δᵢ²]/(2pᵢ) = H − (B − 1)/(2n)   nats,

with `B` the number of bins of positive probability. In bits the bias is
`(B − 1)/(2n ln 2)`; adding it back is the **Miller–Madow correction**.
Paninski (2003) analyses better estimators.

The bias has a familiar cousin. The sample variance `(1/n)Σ(xᵢ − x̄)²` of
[§1.5.2](01-floating-point.md#152-mean-and-variance) underestimates the true
variance by the factor `(n − 1)/n`, because the sample mean is fitted to the
same data and sits closer to them than the true mean does. The plug-in
entropy errs for the same reason: the sample is less surprising under its
own frequencies than under the true ones. Both corrections count fitted
parameters: one mean, or `B − 1` independent frequencies.

**Example 9.20** (The plug-in entropy estimator is biased low). `n = 100`
samples from the uniform distribution on 8 bins (3 bits), averaged over
20,000 trials:

```text
--- Example 9.20: The plug-in entropy estimator is biased low
uniform on 8 bins, n = 100, 20000 trials: mean plug-in H = 2.9487 bits
true H = 3 bits; bias = 0.0513; Miller-Madow (B-1)/(2n ln2) = 0.0505
```

The bias matches the formula up to the next order, `O(1/n²)`. The same
effect explains the deficits at `r = 4` in Examples 9.16 and 9.19.

#### The KL Noise Floor

The same expansion for `D(p̂ ‖ q)`, with `p̂` sampled from `q`, gives
`D ≈ ½Σδᵢ²/qᵢ` and

    E[D(p̂ ‖ q)] ≈ (B − 1)/(2n)   nats.

This is the Wilks limit: `2nD(p̂ ‖ q)` is the likelihood-ratio statistic,
distributed as χ² with `B − 1` degrees of freedom (Wilks, 1938). A histogram
of `n` samples from the *correct* density never gives `D = 0`, so a
comparison of empirical and theoretical densities is meaningful only
relative to this floor.

Every measuring instrument has such a floor: a radio receiver hisses with
its antenna disconnected. `(B − 1)/(2n)` is the hiss of a histogram, and
more bins make it louder.

**Example 9.21** (The noise floor of a density comparison). The program
histograms `2²⁰` iterates at `r = 4` in 64 bins and compares with the exact
arcsine masses `(2/π)[arcsin √((b+1)/64) − arcsin √(b/64)]`. It then
calibrates the floor with independent samples `x = sin²(πU/2)` from the
same density, 400 trials of `2¹⁴` samples:

```text
--- Example 9.21: The noise floor of a density comparison
KL(empirical || invariant density), 64 bins, 2^20 samples = 4.04e-05 nats (pure sampling noise predicts (B-1)/2n = 3.00e-05)
i.i.d. arcsine samples, n = 2^14, 400 trials: mean KL = 1.907e-03 (floor 1.923e-03, ratio 0.992)
```

The independent samples confirm the formula to 1%. The orbit's divergence is
1.34 times the floor; with `2nD = 84.7` against a χ² mean of 63 and standard
deviation `√126 ≈ 11`, it lies about two standard deviations high, so the
orbit's histogram is indistinguishable from the arcsine density at this
sample size. Two caveats keep this honest: consecutive iterates are
correlated, so the multinomial model is only approximate; and a
floating-point orbit is not a true orbit, though it stays statistically
faithful by the shadowing property of
[§7.4.3](07-logistic-map.md#743-floating-point-and-shadowing). The first
caveat is the one Example 8.12 met for finite-time Lyapunov exponents in
[§8.2.3](08-lorenz.md#823-predictability-and-finite-time-exponents):
correlated samples do not carry the information of the same number of
independent ones. There anticorrelation made the block means *less* noisy
than `σ/√n`; positive correlation makes them noisier
([§10.4.1](10-ising.md#1041-autocorrelation-and-error-bars)).

#### Exercises

**Exercise 9.26.** A model differs from the truth by `D = 10⁻⁴` nats in 64
bins. Roughly how many samples are needed to see it above the noise floor?

<details><summary>Answer</summary>

The floor `(B − 1)/(2n)` equals `10⁻⁴` at `n = 63/(2 × 10⁻⁴) = 315,000`; a
clear detection needs several times that, around `10⁶` samples.

</details>

**Exercise 9.27.** Derive the Miller–Madow correction and explain why the
bias grows with the number of bins.

<details><summary>Answer</summary>

Expand `f(p̂) = −p̂ ln p̂` as `f(p) + f′(p)δ − δ²/(2p)`, average with
`E[δ] = 0`, `E[δ²] = p(1 − p)/n`, and sum:
`E[Ĥ] ≈ H − Σ(1 − pᵢ)/(2n) = H − (B − 1)/(2n)` nats. The sign comes from
concavity; each occupied bin adds about `1/(2n)` of spurious order.

</details>

**Exercise 9.28.** Why does Example 9.21 compute `D(empirical ‖ theory)`
rather than the reverse? What happens with 4096 bins and `2¹⁰` samples?

<details><summary>Answer</summary>

`D(theory ‖ empirical)` is infinite whenever a bin is empty (Exercise 9.8).
With 4096 bins and 1024 samples most bins are empty, so the reverse is
infinite, and the forward divergence is dominated by a nominal floor of
`4095/2048 ≈ 2` nats: too few samples per bin for any comparison.

</details>

## Further reading

- C. E. Shannon, *A Mathematical Theory of Communication*, Bell System
  Technical Journal, 1948.
- A. I. Khinchin, *Mathematical Foundations of Information Theory*, Dover,
  1957.
- S. Kullback and R. A. Leibler, *On Information and Sufficiency*, Annals of
  Mathematical Statistics, 1951.
- T. M. Cover and J. A. Thomas, *Elements of Information Theory*, 2nd ed.,
  Wiley, 2006.
- E. T. Jaynes, *Information Theory and Statistical Mechanics*, Physical
  Review, 1957.
- R. Landauer, *Irreversibility and Heat Generation in the Computing
  Process*, IBM Journal of Research and Development, 1961.
- I. N. Sanov, *On the Probability of Large Deviations of Random Variables*,
  Matematicheskii Sbornik, 1957.
- R. R. Bahadur and R. Ranga Rao, *On Deviations of the Sample Mean*, Annals
  of Mathematical Statistics, 1960.
- S. S. Wilks, *The Large-Sample Distribution of the Likelihood Ratio for
  Testing Composite Hypotheses*, Annals of Mathematical Statistics, 1938.
- Ya. B. Pesin, *Characteristic Lyapunov Exponents and Smooth Ergodic
  Theory*, Russian Mathematical Surveys, 1977.
- J. P. Crutchfield and D. P. Feldman, *Regularities Unseen, Randomness
  Observed: Levels of Entropy Convergence*, Chaos, 2003.
- L. Paninski, *Estimation of Entropy and Mutual Information*, Neural
  Computation, 2003.
- L. N. Trefethen and J. A. C. Weideman, *The Exponentially Convergent
  Trapezoidal Rule*, SIAM Review, 2014.
