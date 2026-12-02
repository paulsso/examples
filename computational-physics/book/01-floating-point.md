# Chapter 1 — Floating Point and Finite Differences

Every number a simulation produces is a floating-point number, and every derivative it approximates is a difference quotient. Before we integrate orbits or diagonalize Hamiltonians, we need to know what a `double` can represent, how much error each operation commits, and how those errors interact with replacing a limit by a finite step. As everywhere in this book, every claim is a number, measured by a program and checked against an independent value.

The first half is about *rounding*: the IEEE-754 double format, the unit roundoff `u = 2⁻⁵³`, the model `fl(a ∘ b) = (a ∘ b)(1 + δ)`, and the difference between an ill-conditioned *problem* and an unstable *algorithm*. The second half is about *truncation*: Taylor analysis of finite differences, measuring the order of a method, Richardson extrapolation, and the spectral picture of a difference operator as a filter. The two meet in the optimal step, where truncation error falling as `hᵖ` crosses rounding error growing as `u/h`. Summation and variance close the chapter.

Afterwards you will be able to predict the best accuracy of a finite-difference rule, choose its step, measure the convergence order of a scheme, avoid cancellation, and sum long series accurately. The course implements these ideas in `machine_epsilon()` and `demo_floating_point()` of `main.c`. Later chapters lean on them: pivoting in [Chapter 2](02-linear-algebra.md) is a cancellation fix, integrator orders in [Chapter 3](03-ode-integrators.md) are measured as here, and the modified wavenumber becomes the lattice dispersion relation of [Chapter 4](04-normal-modes.md) and [Chapter 11](11-quantum-stationary.md).

Two pictures help to keep the halves apart. Rounding is the finite resolution of an instrument: a ruler with fixed tick marks, on which every length is read to the nearest tick however carefully we look. Truncation is a simplification of the thing measured, like approximating a curved road by straight segments: the error lies in the recipe, it would be there with a perfect ruler, and it shrinks as the segments get shorter. Shrinking the step improves one and worsens the other, and much of the chapter is about where they meet. The [Introduction](00-introduction.md#what-computational-physics-is) named rounding and truncation first among the errors that never announce themselves. This chapter makes both measurable, and it is where the habit of [checking the scaling, not only the value](00-introduction.md#why-this-discipline-matters) is first put to work.

## 1.1 The Double-Precision Number System

A computer stores a finite set of real numbers. This sub chapter describes that set, the IEEE-754 binary64 format, and how every arithmetic result is mapped back into it (Goldberg, 1991).

The set is not a uniform grid. A better picture is the scale of a slide rule, or the logarithmic axis of a plot: within each factor of two the marks are evenly spaced, and every factor of two looks like every other, only stretched. That one design decision, constant *relative* spacing rather than constant absolute spacing, explains most of what follows: why `0.1` is not stored exactly, why `10¹⁶ + 1` equals `10¹⁶`, and why the error of every operation is best stated as a fraction of its result.

### 1.1.1 Representing Real Numbers

A floating-point number is scientific notation in base 2 with a fixed number of digits. The fixed digit count sets the *relative* precision, and the exponent range sets the scale.

#### Sign, Exponent and Significand

A normalized binary64 number has the form

    x = (−1)ˢ · (1.b₁b₂…b₅₂)₂ · 2ᵉ,     −1022 ≤ e ≤ 1023,

with a sign bit `s`, an 11-bit exponent, and 52 stored fraction bits; the leading 1 is implicit, so the *significand* carries 53 bits. Equivalently, `x = M · 2^{e−52}` with an integer `2⁵² ≤ M < 2⁵³`. Most decimal fractions are not of this form: 0.1 is `0.000110011…₂`, repeating forever, so the computer stores the nearest double.

The format is decimal scientific notation moved to base 2. A calculator that keeps four significant digits writes every number as `d.ddd × 10ⁿ`: the digits fix how finely a number is resolved relative to its size, and the exponent `n` only slides the point. A double does the same with 53 binary digits and a power of 2. Two details are particular to binary. First, the leading digit of a normalized binary number is always 1, the only nonzero binary digit, so storing it would waste a bit; leaving it implicit gains the 53rd bit for free. Second, which fractions terminate depends on the base. In decimal `1/3 = 0.333…` never ends, because 3 divides no power of 10; in binary a fraction terminates only if its denominator is a power of 2. One tenth has a factor 5 in its denominator, so in binary it repeats forever, as one third does in decimal. A decimal literal in a program is therefore a request for "the double nearest to this", not a promise of the value itself.

**Example 1.1** (Anatomy of a double). We take 0.1 apart with the C library. `frexp` returns a mantissa in `[1/2, 1)` and a binary exponent; multiplying by `2⁵⁶` exposes the 53-bit integer significand:

```text
--- Example 1.1: anatomy of a double
0.1 is stored as 0.1000000000000000055511151
frexp: 0.1 = 0.80000000000000004 x 2^-3
integer significand: 0.1 = 7205759403792794 x 2^-56
stored - 1/10 = 5.5511e-18, relative 5.5511e-17 = 0.5000 u
```

The stored value is `M/2⁵⁶` with `M = 7205759403792794`. Integer arithmetic gives `10M − 2⁵⁶ = 4`, so `fl(0.1) − 1/10 = 4/(10 · 2⁵⁶)`, slightly above one tenth. The relative representation error is exactly `2⁻⁵⁴`, half of the unit roundoff `u` defined below. Every time a program reads the literal `0.1`, it starts with this error.

#### Spacing of Doubles and the Ulp

Between `2ᵉ` and `2^{e+1}` the doubles are evenly spaced, `M` running over consecutive integers. The gap between neighbours is the *unit in the last place*,

    ulp(x) = 2^{e−52}   for 2ᵉ ≤ |x| < 2^{e+1}.

The absolute spacing doubles at every power of two, while the *relative* spacing `ulp(x)/|x|` stays between `2⁻⁵³` and `2⁻⁵²`. This is the essential property of floating point: uniform relative precision across a range of more than 600 decades.

The contrast with integers, or with any *fixed-point* format, shows why this is the right choice for physics:

| | fixed point (e.g. integers) | floating point |
|---|---|---|
| spacing of representable numbers | constant in absolute terms | constant in relative terms |
| error in storing a value | at most a fixed amount | at most a fixed fraction of its magnitude |
| for very small values | the relative error grows without bound | unchanged, down to `DBL_MIN` |
| for very large values | overflow | overflow, but far beyond any physical scale |

A ruler with millimetre ticks is useless both for a bacterium and for a coastline. Floating point is a ruler that rescales its ticks to the length being measured, so that an electron mass and a galactic mass, meeting in one formula, get the same relative care. The price is that the absolute spacing depends on the magnitude, as the next example shows.

**Example 1.2** (Ulps across the scales). We compute `ulp(x)` as `nextafter(x, ∞) − x` and check it against `2^{e−52}`:

```text
--- Example 1.2: ulps across the scales
     x        ulp(x)       ulp(x)/x
    1e+00   2.2204e-16   2.2204e-16
    1e+06   1.1642e-10   1.1642e-16
    1e+09   1.1921e-07   1.1921e-16
    1e+16   2.0000e+00   2.0000e-16
    1e+18   1.2800e+02   1.2800e-16
```

The ulp grows from `2.2×10⁻¹⁶` at 1 to 128 at `10¹⁸`, but the last column barely moves. At `10¹⁶` the spacing is 2, so `10¹⁶ + 1` rounds back to `10¹⁶`. The 128 at `10¹⁸` returns in Section 1.5.2 as a negative variance.

#### Machine Epsilon

*Machine epsilon* `ε = ulp(1) = 2⁻⁵² ≈ 2.22×10⁻¹⁶` is the distance from 1 to the next double. The *unit roundoff* `u = ε/2 = 2⁻⁵³ ≈ 1.11×10⁻¹⁶` is the largest relative error of rounding to nearest. The course's text uses `ε`; the error bounds below use `u`. The course computes `ε` by halving:

```c
static double machine_epsilon(void)
{
    double eps = 1.0;
    while (1.0 + eps / 2.0 > 1.0) eps /= 2.0;
    return eps;
}
```

**Example 1.3** (Machine epsilon by halving). Running `machine_epsilon()` from `main.c` and counting the halvings:

```text
--- Example 1.3: machine epsilon by halving
machine_epsilon() = 2.220446e-16 = 2^-52
1 + eps   > 1: yes
1 + eps/2 > 1: no (a tie, rounded to the even neighbour 1)
decimal digits: 53 log10(2) = 15.95
```

The loop stops after 52 halvings. `1 + ε/2` is exactly halfway between 1 and `1 + ε`, and the tie-breaking rule *round half to even* picks the neighbour whose last bit is 0, namely 1. Fifty-three bits are `53 log₁₀ 2 = 15.95` decimal digits.

The loop is a small experiment on the machine. Each halving moves the single 1 bit of `eps` one place to the right, and the loop stops when that bit, added to 1, would land just past the last stored bit and be rounded away. It measures the significand the way ever-smaller weights measure the resolution of a balance: the smallest weight that still tips the pan is `ε`. Keep the two constants apart. `ε` is the *gap* between neighbouring ticks at 1; `u` is the worst *distance to the nearest* tick, half a gap, because rounding to nearest never moves a value by more than half the spacing. The [notation section of the Introduction](00-introduction.md#notation-and-conventions) uses the same definitions, and every later chapter quotes its errors in these units.

#### Exercises

**Exercise 1.1.** Show that every integer `|n| ≤ 2⁵³` is exactly representable and that `2⁵³ + 1` is not. What does `2⁵³ + 1.0` evaluate to?

<details><summary>Answer</summary>

An integer below `2⁵³` needs at most 53 bits. Above `2⁵³` the spacing is `2^{53−52} = 2`, so odd integers fall between neighbours. `2⁵³ + 1` is a tie between `2⁵³` and `2⁵³ + 2`, and round-half-to-even gives `2⁵³ = 9007199254740992`.

</details>

**Exercise 1.2.** Adapt `machine_epsilon()` to `float` (24-bit significand). What value and how many decimal digits do you expect? Why might the naive loop give a smaller answer on old x87 hardware?

<details><summary>Answer</summary>

`ε_float = 2⁻²³ ≈ 1.19×10⁻⁷`, or `24 log₁₀ 2 ≈ 7.22` digits. On x87 the comparison `1.0f + e/2 > 1.0f` may be evaluated in 80-bit extended registers, so the loop runs past `2⁻²³`; storing the sum in a `volatile float` forces rounding to single precision.

</details>

### 1.1.2 The Rounding Model

Representation is half the story; the other half is what happens when an exact result is not a double.

#### Correct Rounding and the Unit Roundoff

IEEE-754 requires `+`, `−`, `×`, `/` and `√` to be *correctly rounded*: the result is the exact result rounded to the nearest double. Since the nearest double is within a relative distance `u`, this gives the *standard model of floating-point arithmetic*,

    fl(a ∘ b) = (a ∘ b)(1 + δ),    |δ| ≤ u = 2⁻⁵³,

valid whenever the result lies in the normal range (above `DBL_MIN = 2⁻¹⁰²²`; below it lie the *subnormals*, with reduced precision). All error analysis in this book is bookkeeping of these `δ`'s (Higham, 2002).

In words: every operation behaves as if it were carried out exactly and the result then nudged by a relative amount no larger than `u`. The nudges are not random in any strict sense, since the operands determine them, but their *size* is guaranteed, and that is all an error bound needs. Engineers will recognize the logic of tolerance stacking: each machined part is guaranteed to lie within its tolerance, and the question is how the tolerances combine in the assembled machine. Here the parts are the operations, the tolerance is `u`, and the machine is the algorithm. Sometimes the tolerances simply add (Section 1.5.1), sometimes one bad joint magnifies them (Section 1.2), and sometimes a clever design cancels them (Kahan's summation).

The restriction to the normal range is not a technicality. Below `DBL_MIN` the subnormals are spaced uniformly, like fixed point, so their relative spacing grows as the value shrinks and the bound `|δ| ≤ u` fails. A quantity that drifts into that range, such as a probability built as a product of many small factors, loses relative precision gradually and then all at once at zero. Working with its logarithm keeps it in the normal range.

To *measure* `δ` we need the exact result, which is not a double. An *error-free transformation* returns it as the sum of two doubles. For addition it is Knuth's TwoSum (Knuth, 1997):

```c
static double two_sum(double a, double b, double *e)
{
    double s = a + b;
    double bb = s - a;
    *e = (a - (s - bb)) + (b - bb);
    return s;
}
```

Here `a + b = s + e` exactly, so the relative error of `s` is `e/(s + e)`. For products, `e = fma(a, b, −p)` is exact because the fused multiply–add rounds only once.

The three lines of TwoSum reward a slow reading. `s` is the rounded sum. `bb = s − a` is the part of `b` that actually made it into `s`, and `s − bb` is the part of `a` that made it in. Subtracting each from the original operand gives what that operand lost, and the two losses together are `e`. Under round-to-nearest every one of these intermediate operations is itself exact, so nothing new is lost while the loss is being measured. It is the bookkeeping of a careful cashier who rounds every payment to whole cents but writes the dropped fractions in a separate column, so that the books still balance.

**Example 1.4** (Measuring the rounding error δ). We draw a million random pairs with exponents between −20 and 20 and random signs, and record the largest `|δ|/u` for addition and multiplication:

```text
--- Example 1.4: measuring the rounding error delta
random pairs: 1000000, exact sums: 89184
max |delta|/u: addition 0.999987, multiplication 0.999137
```

Both maxima sit just below 1: the bound `|δ| ≤ u` holds and is essentially sharp. About 9% of the sums happen to be exact; a second test, `s − a == b`, agrees with TwoSum on every pair.

#### Why 0.1 + 0.2 Is Not 0.3

Each operation is accurate, but algebraic identities need not survive: comparing `0.1 + 0.2` with `0.3` involves four roundings, which need not cancel.

The same happens in decimal with a fixed number of digits. With four significant digits, `1/3` is stored as `0.3333` and `2/3` as `0.6667`. The sum `0.3333 + 0.3333 = 0.6666` is computed exactly, yet it differs from the stored `2/3` in the last digit. Nothing went wrong in the addition: the two sides of `1/3 + 1/3 = 2/3` were rounded at different places, and rounding does not commute with addition. Binary arithmetic does the same to `0.1 + 0.2 = 0.3`.

**Example 1.5** (0.1 + 0.2 versus 0.3). Printing 20 digits:

```text
--- Example 1.5: 0.1 + 0.2 versus 0.3
0.1 + 0.2       = 0.30000000000000004441
0.3             = 0.29999999999999998890
difference      = 5.5511e-17 = 2^-54 = ulp(0.3)
```

The two are adjacent doubles, one ulp apart. Never compare floating-point results with `==` unless exactness is guaranteed; use a tolerance scaled to the magnitudes, as `CHECK_CLOSE` does in this book's programs.

The lesson reaches beyond equality tests. Every algebraic identity used to *derive* an algorithm, such as associativity, `(a + b) − a = b` or `x² − y² = (x − y)(x + y)`, holds only approximately in floating point, so formulas that are equal on paper can differ greatly in accuracy. Much of the rest of the chapter is a catalogue of which formula to choose, and the standard model is the tool for telling them apart.

#### Exercises

**Exercise 1.3.** Use the standard model to show that the computed product of `n` positive doubles satisfies `fl(x₁⋯xₙ) = x₁⋯xₙ (1 + θ)` with `|θ| ≤ (n − 1)u + O(u²)`.

<details><summary>Answer</summary>

Each of the `n − 1` multiplications contributes a factor `(1 + δᵢ)`. The product `∏(1 + δᵢ)` lies between `(1 − u)^{n−1}` and `(1 + u)^{n−1}`, and `(1 ± u)^{n−1} = 1 ± (n − 1)u + O(u²)`.

</details>

**Exercise 1.4.** What does `1 + 0.75ε` evaluate to, and why does `1 + ε/2` give 1 while `1 + ε/2 + ε/2` (evaluated left to right) also gives 1?

<details><summary>Answer</summary>

`1 + 0.75ε` rounds to the nearer `1 + ε`. `1 + ε/2` is a tie and rounds to the even neighbour 1, and adding `ε/2` again repeats the tie. But `1 + (ε/2 + ε/2) = 1 + ε`: floating-point addition is not associative.

</details>

## 1.2 Cancellation and Conditioning

Rounding errors of size `u` are harmless until a later step magnifies them. The condition number makes this precise and separates errors inherent in a problem from errors made by a poor algorithm.

A lever is a good picture. A small push at one end of a long lever moves the other end a long way, and the ratio of the arms is the amplification. A condition number is the arm ratio of a calculation: how far the output moves, relatively, per unit of relative motion of the input. A rounding error of size `u` in the input is a push of fixed size; whether it moves the answer by `u` or by many orders of magnitude more depends only on the lever. The lever belongs to the problem, and how hard the algorithm pushes belongs to the algorithm. [Chapter 2](02-linear-algebra.md#221-norms-and-the-condition-number) carries the idea to linear systems, where `κ(A)` is the arm ratio.

### 1.2.1 Catastrophic Cancellation

Subtracting nearly equal numbers is the commonest way to lose precision. The subtraction itself is innocent; it reveals errors already there.

#### The (1 + 10⁻¹⁵) − 1 Experiment

**Example 1.6** ((1 + 1e-15) − 1). The course's `demo_floating_point()` computes `(1 + 10⁻¹⁵) − 1` and reports an 11% error; here is where it comes from:

```text
--- Example 1.6: (1 + 1e-15) - 1
fl(1 + 1e-15) - 1 = 1.110223e-15 = 5 eps
1e-15 / eps        = 4.5036  (rounds to the nearest integer)
relative error     = 11.02%
```

In units of `ε`, `10⁻¹⁵` is 4.5036. Near 1 the doubles are `1 + kε` for integer `k`, so `1 + 10⁻¹⁵` rounds to `1 + 5ε`. The subtraction then returns `5ε = 1.110×10⁻¹⁵` exactly. The absolute error committed at the rounding step is only `0.4964 ε ≈ 1.10×10⁻¹⁶`, below `u`; relative to the tiny difference, it is 11%. The leading digits cancelled, leaving the input's rounding noise as the leading part of the answer.

A surveying analogy makes the mechanism plain. Measure the heights of two neighbouring hilltops above sea level, each to the nearest centimetre, and subtract. If the summits differ by many metres, the centimetre errors are a negligible fraction of the answer. If they differ by only a few centimetres, the answer can be wrong by a large fraction of itself, although neither measurement was careless and the subtraction was exact. The large common part, the height above sea level, cancels; the measurement errors do not. In Example 1.6 the sea level is the 1, the rounding of `1 + 10⁻¹⁵` is the centimetre, and the subtraction strips away the common part to leave the error in plain view.

#### Exact Subtraction: the Sterbenz Lemma

The *Sterbenz lemma* (Sterbenz, 1974): if `x` and `y` are doubles with `y/2 ≤ x ≤ 2y`, then `x − y` is a double, so its computation is exact. Proof for `y ≤ x ≤ 2y`: then `0 ≤ x − y ≤ y`, and since `x` and `y` are integer multiples of `ulp(y)`, so is `x − y`, with a multiplier at most `2⁵³`. Cancellation never *adds* error. In Example 1.6 the subtraction was exact; the damage was done when `1 + 10⁻¹⁵` was rounded.

**Example 1.7** (The Sterbenz lemma). We use TwoSum to test the exactness of `x − y` for a million random pairs inside the Sterbenz range, and a million with `x` between `4y` and `8y`:

```text
--- Example 1.7: the Sterbenz lemma
x - y exact for y/2 <= x <= 2y: 1000000 of 1000000
x - y exact for 4y  <= x <  8y: 317340 of 1000000
```

Every subtraction inside the range is exact; outside it, about two thirds are rounded. There the difference is larger than `y` and has a coarser ulp, so the last bits of `y` must be dropped unless they happen to be zero. The lemma is the formal version of the hilltop picture: subtracting two nearby numbers that are already known exactly is exact, and the trouble lies only in how they came to be known. The 11% error is therefore a *conditioning* effect, which we now quantify.

#### Exercises

**Exercise 1.5.** Repeat Example 1.6 with `10⁻¹⁶`. Predict the result and the relative error before running it.

<details><summary>Answer</summary>

`10⁻¹⁶ = 0.450ε` is less than half an ulp of 1, so `1 + 10⁻¹⁶` rounds to 1 and the difference is exactly 0: a 100% error.

</details>

**Exercise 1.6.** Complete the proof of the Sterbenz lemma for the case `y/2 ≤ x < y`, and explain why it fails when gradual underflow is disabled ("flush to zero").

<details><summary>Answer</summary>

Swap roles: `0 < y − x ≤ x`, and both operands are multiples of `ulp(x)`. With flush-to-zero, a difference below `DBL_MIN` becomes 0, so `x − y = 0` with `x ≠ y` is possible; subnormals exist to keep `x − y = 0 ⇔ x = y`.

</details>

### 1.2.2 Condition Numbers and Stable Rewriting

Predicting how much an input error is amplified needs a number attached to the problem, not to an algorithm.

#### The Condition Number of a Problem

The *relative condition number* of a function `f` at `x` measures the relative change in output per relative change in input:

    κ_f(x) = lim_{Δx→0} |Δf/f| / |Δx/x| = |x f′(x) / f(x)|.

Read the formula as an elasticity, in the economist's sense: the percentage change of the output per percentage change of the input. Relative changes are the natural currency because the rounding model is stated in relative terms, and `κ_f` converts a relative input error such as `u` into a relative output error. A few cases build intuition. For `f(x) = xⁿ`, `κ = |n|`: squaring doubles a relative error and a square root halves it. For `f(x) = eˣ`, `κ = |x|`, so the exponential of a large argument is sensitive to small relative errors in that argument. For a subtraction, below, `κ` has no bound at all.

For a function of two variables, perturb each input by a relative amount at most `η`. For `f(a, b) = a − b`,

    |Δ(a − b)| ≤ |a|η + |b|η   ⇒   |Δ(a − b)|/|a − b| ≤ κ η,   κ = (|a| + |b|)/|a − b|.

When `a ≈ b`, `κ` is huge: the problem itself is ill-conditioned, whatever algorithm is used. The bound assumes what rounding delivers, relative errors acting on `a` and `b` separately. Its numerator `|a| + |b|` is the size of the numbers handled and its denominator `|a − b|` the size of the answer; their ratio is the lever.

**Example 1.8** (The condition number of a subtraction). For `a = 1 + 10⁻¹⁵`, `b = 1`:

```text
--- Example 1.8: the condition number of a subtraction
kappa = (|a| + |b|)/|a - b| = 2.0000e+15
bound kappa u               = 0.2220
bound with b exact          = 0.1110
observed relative error     = 0.1102
```

Input errors of size `u` can be amplified to `κu = 0.22`. Only `a` was rounded (`b = 1` is exact), which halves the bound to `|a|u/|a − b| = 0.111`; the observed 0.1102 sits at 99% of it, because the rounding of `1 + 10⁻¹⁵` was nearly half an ulp. Rule of thumb: the relative error is about `κu`, so `log₁₀ κ` digits are lost.

Every later chapter uses this rule. With about sixteen digits available, a problem with `κ ≈ 10ᵏ` leaves about `16 − k` trustworthy digits *whatever the algorithm*; no cleverness in the code recovers digits the problem itself amplifies away.

#### Ill-Conditioned Problems versus Unstable Algorithms

Cancellation can also be an artefact of the formula. Consider `f(x) = 1 − cos x` for small `x`. Its condition number is

    κ = |x f′/f| = x sin x/(1 − cos x) ≈ x · x/(x²/2) = 2,

so the *problem* is perfectly conditioned. Yet the formula first computes `cos x ≈ 1 − x²/2`, rounding away everything below `u`, and then subtracts: it creates a cancellation the problem never required. Such an algorithm is *unstable*. The fix is algebra: `1 − cos x = 2 sin²(x/2)` has no subtraction.

The distinction is the most important one in numerical analysis, so it is worth setting the two side by side:

| | ill-conditioned problem | unstable algorithm |
|---|---|---|
| a property of | the mathematical question | the sequence of operations |
| measured by | `κ_f` | how much worse than `κu` the result is |
| example | `a − b` with `a ≈ b` | `1 − cos x` for small `x` |
| cure | ask a different question, or carry more digits | rewrite the formula |

A useful test: would a perfect computer that rounds only the *inputs* get the answer right? If not, the problem is ill-conditioned. If it would, but your program does not, the algorithm is unstable. [Chapter 2](02-linear-algebra.md#212-growth-factor-and-backward-stability) turns this into a definition: a *backward stable* algorithm returns the exact answer to a slightly perturbed problem, so its error is never much worse than `κu`.

**Example 1.9** (1 − cos x for small x). At `x = 10⁻⁸`:

```text
--- Example 1.9: 1 - cos x for small x
x = 1e-8: naive 1 - cos x = 0.000000e+00, 2 sin^2(x/2) = 5.000000e-17
series x^2/2 - x^4/24     = 5.000000e-17
problem condition number x sin x / (1 - cos x) = 2.000000
```

The naive formula returns exactly zero, because `cos(10⁻⁸) = 1 − 5×10⁻¹⁷` rounds to 1; the rewritten one matches the Taylor series. The Ising variance in [Chapter 10](10-ising.md#1012-exact-enumeration-of-small-lattices) is a well-conditioned problem that a bad formula ruins; the separation of nearby trajectories in [Chapter 8](08-lorenz.md#821-the-butterfly-effect) is an ill-conditioned problem that no algorithm can cure.

#### Exercises

**Exercise 1.7.** The roots of `x² − 10⁸x + 1 = 0` are `x₁ ≈ 10⁸` and `x₂ ≈ 10⁻⁸`. Compute `x₂` with the textbook formula `(−b − √(b² − 4c))/2` and with `x₂ = c/x₁`. Explain the difference.

<details><summary>Answer</summary>

The textbook formula gives `7.4505805969×10⁻⁹`, 25% wrong, because `√(b² − 4c)` agrees with `|b|` in all but its last bits. `x₁ = (−b + √(b² − 4c))/2` has no cancellation, and Vieta's `x₁x₂ = c` gives `x₂ = 1.0000000000×10⁻⁸`.

</details>

**Exercise 1.8.** Compute the condition number of `f(x) = log x`. Use it to explain why `log(1 + x)` evaluated naively at `x = 10⁻¹⁰` loses about nine digits, while the C library's `log1p(x)` does not.

<details><summary>Answer</summary>

`κ = 1/|log x|`, which diverges at `x = 1`; at `1 + 10⁻¹⁰` it is about `10¹⁰`. Rounding `1 + x` perturbs the argument by up to `u`, magnified by `κ`: the program measures `8.27×10⁻⁸`, about `10⁹u`, so nine of the sixteen digits are lost (slightly fewer than `log₁₀ κ = 10`, because `1 + 10⁻¹⁰` happened to round by less than half an ulp). `log1p` takes `x` itself, and as a function of `x` the problem has `κ ≈ 1`. `expm1` does the same for `eˣ − 1`.

</details>

## 1.3 Finite-Difference Derivatives

The second source of error is replacing the limit in `f′(x) = lim_{h→0} (f(x + h) − f(x))/h` by a finite `h`. Taylor's theorem gives its cost.

So far the errors came from the machine. This one would be there on a perfect computer: a derivative is a limit, and a program can take only finitely many steps toward it. The derivative as the slope between two nearby points is where every calculus course begins. The numerical questions are how wrong that slope is when the points are not infinitely close, and how fast it improves as they approach.

### 1.3.1 Truncation Error and Order

The *truncation error* of a difference formula is its error in exact arithmetic. Its leading power of `h` is the formula's *order*.

#### The Forward Difference

Expand `f(x + h)` in a Taylor series about `x`:

    f(x + h) = f(x) + h f′(x) + (h²/2) f″(x) + (h³/6) f‴(x) + O(h⁴).

Subtract `f(x)` and divide by `h`:

    D₊(h) = (f(x + h) − f(x))/h = f′(x) + (h/2) f″(x) + (h²/6) f‴(x) + O(h³).

The truncation error `D₊ − f′ ≈ (h/2) f″` is proportional to `h`: the forward difference is *first order*. Halving `h` halves the error.

Geometrically, `D₊` is the slope of the chord from `(x, f(x))` to `(x + h, f(x + h))`, and the chord differs from the tangent because the curve bends. Over a run `h` the curve rises above its tangent line by about `(h²/2) f″`; spread over the run, that excess becomes the slope error `(h/2) f″`. A straight line, with `f″ = 0`, is differentiated exactly by every chord. This is why the curvature `f″`, and not the size of `f`, sets the error, and why the error has a sign: for a function curving upward the forward chord is too steep.

**Example 1.10** (Forward difference, first order). The course's test: `f = sin` at `x = 1`, so `f′ = cos 1` and `f″ = −sin 1`, with `h = 10⁻³` and `5×10⁻⁴`:

```text
--- Example 1.10: forward difference, first order
h = 1e-03: error 4.2083e-04   (h/2) sin 1 = 4.2074e-04
h = 5e-04: error 2.1039e-04   (h/2) sin 1 = 2.1037e-04
ratio 2.00 (theory 2)
```

The errors agree with `(h/2)|f″|` to four digits, and their ratio is 2.00, as `demo_floating_point()` asserts. The small excess (4.2083 versus 4.2074) is the next term, `(h²/6)|f‴| ≈ 9×10⁻⁸`.

#### The Central Difference

Expanding `f(x − h)` as well and subtracting, the even powers of `h` cancel:

    f(x + h) − f(x − h) = 2h f′(x) + (h³/3) f‴(x) + (h⁵/60) f⁽⁵⁾(x) + O(h⁷),

so

    D₀(h) = (f(x + h) − f(x − h))/(2h) = f′(x) + (h²/6) f‴(x) + (h⁴/120) f⁽⁵⁾(x) + O(h⁶).

The central difference is *second order*, its error expansion has only even powers of `h` (which Richardson extrapolation will exploit), and it costs the same two evaluations as `D₊`.

The geometry explains the gain. The central chord joins two points placed symmetrically about `x`. Curvature lifts both ends by the same amount, about `(h²/2) f″`, so it raises the chord without tilting it, and `f″` drops out of the slope altogether. Only the antisymmetric part of the curve, governed by `f‴`, tilts the chord. Symmetry is the mechanism, and it recurs: a *symmetric* integrator such as Verlet has an error expansion in even powers of `h` for the same reason ([§3.3.2](03-ode-integrators.md#332-building-higher-order-by-composition)).

**Example 1.11** (Central difference, second order). Same function, point and steps, with `f‴ = −cos`:

```text
--- Example 1.11: central difference, second order
h = 1e-03: error 9.0050e-08   (h^2/6) cos 1 = 9.0050e-08
h = 5e-04: error 2.2513e-08   (h^2/6) cos 1 = 2.2513e-08
ratio 4.00 (theory 4)
```

The agreement with `(h²/6)|f‴|` is now five digits, since the next correction is relatively `O(h²)`. Halving `h` divides the error by 4.00.

#### Measuring the Order

If the error behaves as `E(h) ≈ C hᵖ`, then

    E(h)/E(h/2) ≈ 2ᵖ    ⇒    p ≈ log₂(E(h)/E(h/2)).

This *observed order* needs no knowledge of `C`, which makes it the standard test of any numerical scheme: a method that should be second order but converges at first order has a bug. Without an exact answer, use successive differences: `(A(h) − A(h/2))/(A(h/2) − A(h/4)) ≈ 2ᵖ`. [Chapter 3](03-ode-integrators.md#312-from-local-to-global-error) tests ODE integrators this way.

The observed order is to a numerical method what a dimensional check is to a formula. A single error value can agree with theory by accident, as the [Introduction](00-introduction.md#why-this-discipline-matters) warns; a ratio of `2ᵖ` under halving tests the whole structure of the error and is much harder to fake.

**Example 1.12** (Measuring the order). Observed orders of the forward, central and Richardson rules (the last is derived in the next section) for a sequence of halved steps:

```text
--- Example 1.12: measuring the order
    h       p(forward)  p(central)  p(Richardson)
  0.2000      1.0264      1.9978      3.9987
  0.1000      1.0143      1.9995      3.9997
  0.0500      1.0074      1.9999      3.9999
  0.0250      1.0038      2.0000      4.0004
  0.0125      1.0019      2.0000      4.0073
```

Each column converges to its order, 1, 2 and 4. The Richardson entry 4.0073 is already drifting: its error there is about `10⁻¹²`, and rounding starts to show. The order is *asymptotic*, visible only where `h` is small enough for the leading term to dominate and large enough for rounding not to.

That window is a practical constraint that will recur in every convergence study of the book. With too large a step the higher Taylor terms contaminate the ratio, as at the top of the forward column; with too small a step rounding does, as at the bottom of the Richardson column. The higher the order, the narrower the window, because the truncation error reaches the rounding floor sooner. Section 1.4 makes this quantitative.

#### Exercises

**Exercise 1.9.** Why is the observed order of the forward difference slightly *above* 1 at `h = 0.2` in Example 1.12?

<details><summary>Answer</summary>

At `x = 1`, `f″ = −sin 1` and `f‴ = −cos 1` have the same sign, so the error is `−[(h/2) sin 1 + (h²/6) cos 1]`. The second term makes `E(h)/E(h/2)` exceed 2, hence `p > 1`; it vanishes as `h → 0`.

</details>

**Exercise 1.10.** Show that `2D₊(h/2) − D₊(h)` is a second-order approximation to `f′`, and verify numerically that its error falls by about 4 when `h` halves.

<details><summary>Answer</summary>

`D₊(h) = f′ + (h/2)f″ + O(h²)` and `D₊(h/2) = f′ + (h/4)f″ + O(h²)`, so `2D₊(h/2) − D₊(h) = f′ + O(h²)`. For sin at `x = 1` with `h = 0.02` and `0.01` the program measures a ratio of 3.98.

</details>

### 1.3.2 Richardson Extrapolation and the Spectral View

Knowing the *form* of the error lets us remove it; Fourier space shows what it does physically.

#### Cancelling the Leading Error Term

Richardson (1927) observed that an error expansion in known powers of `h` lets two step sizes be combined to eliminate the leading term. For the central difference,

    D₀(h)   = f′ + (h²/6) f‴ + (h⁴/120) f⁽⁵⁾ + …
    D₀(h/2) = f′ + (h²/24) f‴ + (h⁴/1920) f⁽⁵⁾ + …

Multiply the second line by 4 and subtract the first: the `h²` terms cancel, and

    R(h) = (4D₀(h/2) − D₀(h))/3 = f′ − (h⁴/480) f⁽⁵⁾ + O(h⁶),

with `(4/1920 − 1/120)/3 = −1/480`. Because `D₀` has only even powers, one extrapolation gains two orders:

```c
static double d_richardson(real_fn f, double x, double h)
{
    return (4.0 * d_central(f, x, h / 2) - d_central(f, x, h)) / 3.0;
}
```

The logic is that of an experimentalist who measures a property at several finite concentrations and extrapolates to infinite dilution: the unwanted effect is not removed physically but modelled and subtracted. Richardson's two step sizes are the two measurements, and the known power `h²` is the model of the unwanted effect. Two conditions are essential. The error must really have the assumed form, which needs `f` smooth enough for the Taylor series to hold; and the leading term must dominate, so `h` must already lie in the asymptotic window of Example 1.12. If the expansion contained every power of `h`, as the forward difference's does, one extrapolation would gain only one order (Exercise 1.10).

**Example 1.13** (Richardson extrapolation). At `h = 0.1`, where the central difference is only good to three digits:

```text
--- Example 1.13: Richardson extrapolation
h = 0.1: central error 9.0005e-04, Richardson error -1.1253e-07
predicted -h^4 f^(5)/480 = -1.1256e-07
```

The error matches the predicted `−h⁴ cos(1)/480` in sign and three digits, 8000 times below the central error, for two extra function evaluations. Repeating the step on `R(h)` cancels the `h⁴` term: the idea behind Romberg integration and Bulirsch–Stoer ODE solvers. [Chapter 3](03-ode-integrators.md#331-hamiltonian-flows-preserve-area) uses the same combination, with offsets `10⁻³` and `5×10⁻⁴`, to measure the Jacobian of an integrator's one-step map.

#### The Modified Wavenumber

A difference formula can also be read by what it does to a Fourier mode `e^{ikx}`. The exact derivative multiplies it by `ik`; the central difference gives

    D₀ e^{ikx} = (e^{ik(x+h)} − e^{ik(x−h)})/(2h) = e^{ikx} · (e^{ikh} − e^{−ikh})/(2h) = i (sin kh/h) e^{ikx}.

So `D₀` replaces the wavenumber `k` by the *modified wavenumber* `k̃ = sin(kh)/h`. Every difference operator is a filter whose transfer function agrees with the exact one only for `kh ≪ 1` (Trefethen, 2000). Expanding, `k̃/k = sin(kh)/(kh) = 1 − (kh)²/6 + …`, the same `h²/6` as the Taylor analysis, now read as an error per mode.

The filter is meant literally, in the sense of an audio equalizer. A sound is a sum of pure tones, and an equalizer multiplies each tone by a gain that depends on its frequency; it is described completely by its gain curve. A difference operator acts on a function sampled on a grid in the same way: decompose the function into Fourier modes, and each mode is multiplied by a factor that depends only on its wavenumber. The exact derivative is an ideal equalizer whose gain `ik` rises linearly with `k`. `D₀` follows that line for long waves, many grid points per wavelength, and falls away from it for short ones. Taylor analysis and Fourier analysis are thus two views of one error: the first expands in powers of `h` for a fixed function, the second in powers of `kh` one mode at a time.

**Example 1.14** (The modified wavenumber). We apply `D₀` to `e^{ikx}` with complex arithmetic and divide by the exact derivative:

```text
--- Example 1.14: the modified wavenumber
   kh      D0 e^ikx / (ik e^ikx)   sin(kh)/kh
  0.1000   +0.998334 +0.0e+00i       0.998334
  0.5000   +0.958851 -2.2e-17i       0.958851
  1.0000   +0.841471 -4.3e-17i       0.841471
  1.5708   +0.636620 -0.0e+00i       0.636620
  2.5000   +0.239389 -2.7e-17i       0.239389
  3.1416   +0.000000 +2.9e-32i       0.000000
1% error at kh = 0.2453: 25.6 points per wavelength
```

The ratio is real (the antisymmetric operator neither damps nor amplifies) and equals `sin(kh)/kh`. At two points per wavelength (`kh = π`) the derivative is zero: `D₀` cannot see the shortest wave on the grid. A 1% error in `k̃` needs `kh ≈ 0.245`, about 26 points per wavelength. In a wave simulation `k̃` sets the phase speed, so short waves lag: *numerical dispersion*. That a grid cannot carry a wave shorter than two spacings is the sampling theorem in disguise; [Chapter 4](04-normal-modes.md#432-reading-the-dispersion-curve) meets it again as the Brillouin zone of a lattice.

#### The Second Difference and the Lattice

The same calculation for `D₂` gives a real symbol:

    D₂ e^{ikx} = (e^{ikh} − 2 + e^{−ikh})/h² · e^{ikx} = −(4/h²) sin²(kh/2) e^{ikx}.

The exact `−k²` becomes `−(4/h²) sin²(kh/2)`, saturating at `−4/h²` for the sawtooth `(−1)ʲ` at `kh = π`. A chain of masses `m` and springs `K` with spacing `a` obeys `m üⱼ = K(u_{j+1} − 2uⱼ + u_{j−1})`; inserting `e^{i(kja − ωt)}` gives `ω² = (4K/m) sin²(ka/2)`, the phonon dispersion of [Chapter 4](04-normal-modes.md). On a grid the kinetic energy `−½ d²/dx²` has eigenvalues `(2/h²) sin²(kh/2)` instead of `k²/2`, the lattice dispersion of [Chapter 11](11-quantum-stationary.md#1121-the-lattice-spectrum-in-closed-form) and [Chapter 12](12-quantum-dynamics.md).

Compare the two operators. `D₀` is antisymmetric, and its symbol is imaginary, like the exact `ik`: it shifts phases and measures slope. `D₂` is symmetric, and its symbol is real and negative, like the exact `−k²`: it measures curvature. A symmetric operator is what a stiffness matrix or a kinetic energy must be, which is why `D₂` and not `D₀` turns up in Chapters 4 and 11. Its matrix on a grid, `tridiag(1, −2, 1)/h²`, is up to sign and scale the model matrix of [Chapter 2](02-linear-algebra.md#231-the-model-problem-tridiag1-2-1), and the formula `(4/h²) sin²(kh/2)` is the same closed form that gives that matrix's eigenvalues.

**Example 1.15** (The second difference and the lattice). With `h = 0.1`, applying `D₂` to `cos(kx)`:

```text
--- Example 1.15: the second difference and the lattice
   kh     D2 cos(kx)/cos(kx)   -(4/h^2) sin^2(kh/2)   -k^2
  0.1000          -0.9992            -0.9992      -1.0000
  1.0000         -91.9395           -91.9395    -100.0000
  2.0000        -283.2294          -283.2294    -400.0000
  3.1416        -400.0000          -400.0000    -986.9604
sawtooth (-1)^j: D0 gives 0.0, D2/f gives -400.0 = -4/h^2
```

The measured ratio matches `−(4/h²) sin²(kh/2)` and departs from `−k²` once `kh` is not small: at `kh = π`, −400 against −987. On the sawtooth, `D₀` gives zero and `D₂` its extreme eigenvalue `−4/h²`, which sets the stability limit of explicit time stepping; that is why a diffusion or wave simulation's time step must shrink with `h`. [Chapter 12](12-quantum-dynamics.md#1212-why-explicit-methods-fail) shows the same top eigenvalue setting how fast explicit Euler blows up for the Schrödinger equation.

#### Exercises

**Exercise 1.11.** Show that `R(h)` is the five-point stencil `[8(f(x + h/2) − f(x − h/2)) − (f(x + h) − f(x − h))]/(6h)`, and that the fourth-order stencil with spacing `h`, `[8(f₁ − f₋₁) − (f₂ − f₋₂)]/(12h)`, has modified wavenumber `(8 sin kh − sin 2kh)/(6h)`. How many points per wavelength does it need for a 1% error?

<details><summary>Answer</summary>

Substitute `D₀` into `R`. On `e^{ikx}`, `f₁ − f₋₁ → 2i sin kh` and `f₂ − f₋₂ → 2i sin 2kh`, so `k̃ = (8 sin kh − sin 2kh)/(6h) = k[1 − (kh)⁴/30 + …]`. Solving `k̃/k = 0.99` gives `kh = 0.7527`: 8.35 points per wavelength, three times fewer than the second-order 25.6.

</details>

**Exercise 1.12.** Compute the symbol of the forward difference `D₊`. Why is it worse than `D₀` for wave problems even at equal accuracy in `|k̃|`?

<details><summary>Answer</summary>

`(e^{ikh} − 1)/h = ik − k²h/2 + …` has a real part, so modes grow or decay artificially: one-sided differences add numerical diffusion or anti-diffusion, which can decide between stability and blow-up.

</details>

## 1.4 Roundoff Meets Truncation: the Optimal Step

Truncation error says "make `h` small"; rounding error says the opposite. Balancing them predicts the best attainable accuracy of a difference formula.

Picture estimating the slope of a curve drawn on a screen. From far away, two chosen points lie on visibly different parts of the curve, and the chord misrepresents the tangent: that is truncation. Zoom in and the chord approaches the tangent, but eventually the curve dissolves into pixels, and the slope between two pixels a few apart is mostly pixel noise: that is rounding. The best view lies in between, and where it lies depends on how strongly the curve bends and how fine the pixels are. Here the pixels are the ulps of `f`, and the bending is `f″` or `f‴`.

### 1.4.1 The Error Model

We add an estimate of the rounding error to the truncation term and minimize over `h`.

#### Two Errors with Opposite Trends

Each computed `f(x ± h)` carries an absolute error up to about `u|f|`. In `D₊` the two errors can add to `2u|f|`, and division by `h` turns that into `2u|f|/h`. The total error model is

    E₊(h) ≈ (h/2)|f″| + 2u|f|/h.

Two assumptions hide in this model. The values `f(x ± h)` are taken to carry a relative error of order `u`. That is true for a library function like `sin`, but optimistic for a function that is itself the output of a long computation; then `u` must be replaced by the actual relative noise level of `f`, and everything below goes through with that larger number. And the two rounding errors are taken at their worst, adding rather than cancelling, which is why the measured optima of Section 1.4.2 beat the model.

The first term falls with `h`, the second grows, and their sum has a minimum. Setting `dE₊/dh = |f″|/2 − 2u|f|/h² = 0`,

    h₊* = 2√(u|f|/|f″|),     E₊* = 2√(u|f||f″|).

At the optimum the two terms are equal. For `O(1)` data, `h₊* ~ √u ~ 10⁻⁸` and `E₊* ~ 10⁻⁸`: a forward difference can never deliver more than about eight digits.

The result has a memorable form. At the optimum both the step and the error are about the square root of the relative noise level: a forward difference turns `u` into `√u` and keeps half the digits. They are not lost in any single operation. They are spent buying a small `h`, and the subtraction pays the bill.

**Example 1.16** (The optimal forward step). For `f = sin` at `x = 1`, `|f| = |f″| = sin 1`. We compare the closed form with a golden-section minimization of the model itself:

```text
--- Example 1.16: the optimal forward step
model E(h) = (h/2)|f''| + 2u|f|/h at x = 1
closed form: h* = 2.1073e-08, E* = 1.7733e-08
numerical minimum of the model: h = 2.1073e-08, E = 1.7733e-08
```

The two agree. With `|f| = |f″|` the optimal step is simply `2√u = 2.1×10⁻⁸`, and the best error is `2 sin(1)√u = 1.8×10⁻⁸`.

#### The Central Difference Optimum

For `D₀` the numerator error `2u|f|` is divided by `2h`, so

    E₀(h) ≈ (h²/6)|f‴| + u|f|/h.

Setting `dE₀/dh = h|f‴|/3 − u|f|/h² = 0` gives `h³ = 3u|f|/|f‴|`. At that point the rounding term is `u|f|/h* = h*²|f‴|/3`, twice the truncation term, so

    h₀* = (3u|f|/|f‴|)^{1/3},     E₀* = h₀*²|f‴|/2 = ½ (3u|f|)^{2/3} |f‴|^{1/3}.

**Example 1.17** (The optimal central step). At `x = 1`, `|f| = sin 1` and `|f‴| = cos 1`:

```text
--- Example 1.17: the optimal central step
model E(h) = (h^2/6)|f'''| + u|f|/h at x = 1
closed form: h* = 8.0349e-06, E* = h*^2 |f'''|/2 = 1.7441e-11
numerical minimum of the model: h = 8.0349e-06, E = 1.7441e-11
```

The best step, `8×10⁻⁶`, is nearly 400 times larger than for the forward difference, and the best error, `1.7×10⁻¹¹`, is a thousand times smaller. A higher-order rule wins twice: its truncation error is smaller at every `h`, and it reaches its optimum at a larger `h`, where rounding is weaker.

#### The General Law

The pattern generalizes. For a rule of order `p`, `E(h) ≈ C hᵖ + u|f|/h`. The minimum is at `pChᵖ⁻¹ = u|f|/h²`, so

    h* ~ u^{1/(p+1)},     E* ~ u^{p/(p+1)}.

With `C = |f| = 1` the exact optimum is `h* = (u/p)^{1/(p+1)}` and `E* = (p + 1) p^{−p/(p+1)} u^{p/(p+1)}`. Order 4, the Richardson rule, gives `h* ~ u^{1/5}` and a best error near `u^{4/5}`, about `3×10⁻¹³` with the constant of Example 1.18.

In words: a method of order `p` keeps a fraction `p/(p + 1)` of the available digits. The forward difference keeps half, the central difference two thirds, the Richardson rule four fifths. Raising the order is the only lever on that fraction, and it saturates: the fraction approaches 1 but cannot reach it while the formula subtracts.

**Example 1.18** (The general law h* ~ u^(1/(p+1))). For orders 1, 2, 4 and 6, with the numerical minimum of the model checked against the closed form:

```text
--- Example 1.18: the general law h* ~ u^(1/(p+1))
  p   h* = (u/p)^(1/(p+1))   E*          u^(p/(p+1))
  1   1.054e-08              2.107e-08   1.054e-08
  2   3.815e-06              4.366e-11   2.310e-11
  4   4.883e-04              2.842e-13   1.723e-13
  6   4.070e-03              3.182e-14   2.112e-14
```

The best error approaches `u` as `p` grows but never reaches it, and in practice the higher derivatives in `C` grow, so very high orders rarely pay. The real way past the `u/h` wall is to remove the subtraction (Section 1.4.3). The same balance, with `p = 2`, chooses the finite-difference offset that checks the tangent dynamics of the Lorenz flow in [Chapter 8](08-lorenz.md#831-tangent-dynamics).

#### Exercises

**Exercise 1.13.** Show that the forward difference cannot beat about `10⁻⁸` relative error in double precision for any `h`, and explain why finite-difference Jacobians in Newton solvers use `h ≈ √ε · max(|x|, 1)`.

<details><summary>Answer</summary>

`E₊* = 2√(u|f||f″|)`; for `|f| ≈ |f″|` the relative error is `2√u ≈ 2.1×10⁻⁸`. Scaling the step with `|x|` keeps the *relative* perturbation of `x` constant, so the balance between truncation and rounding holds for any scale of `x`; the `max(…, 1)` guards against `x = 0`.

</details>

**Exercise 1.14.** Production code writes `volatile double t = x0 + h; h = t - x0;` before forming a difference quotient. Why? Estimate the effect for `x0 = 1`, `h = 10⁻³`.

<details><summary>Answer</summary>

`x0 + h` is rounded, so the step taken differs from `h` by up to `u|x0|`; recomputing `h` makes the denominator match the numerator. For `x0 = 1`, `h = 10⁻³`, the true step is `9.99999999999889866×10⁻⁴`, off by `1.10×10⁻¹³` relative, and the discrepancy grows as `u/h`. The `volatile` stops the compiler simplifying `(x0 + h) − x0` to `h`.

</details>

### 1.4.2 The Experiment

The model is a worst-case bound. To see real errors, we scan `h` over twelve decades.

#### The V-Shaped Error Curve

At a single point each rule's error falls along its truncation line, reaches a minimum, and rises with slope −1 on a log–log plot as rounding takes over.

**Example 1.19** (The V-shaped error curve at x = 1). Errors of the three rules for `d/dx sin` at `x = 1`, every two decades:

```text
--- Example 1.19: the V-shaped error curve at x = 1
     h        forward     central     Richardson
  1e-01   4.294e-02   9.001e-04   1.125e-07
  1e-03   4.208e-04   9.005e-08   3.542e-14
  1e-05   4.207e-06   1.114e-11   1.106e-11
  1e-07   4.183e-08   1.943e-10   9.345e-10
  1e-09   5.254e-08   2.970e-09   7.698e-08
  1e-11   1.169e-06   1.169e-06   1.169e-06
  1e-13   7.339e-04   1.788e-04   9.190e-04
```

The forward error falls by 100 per row until `h = 10⁻⁷`; the central by `10⁴` per row until `10⁻⁵`; Richardson reaches `3.5×10⁻¹⁴` at `10⁻³`. Below `h ≈ 10⁻⁹` all three errors have the same size, because all measure the same rounding noise divided by `h`; at `10⁻¹¹` they even coincide. At `10⁻¹³` the relative errors are `3×10⁻⁴` to `2×10⁻³`. The course's checks used `h = 10⁻³` and `5×10⁻⁴`, safely on the truncation side, which is why its ratios came out 2.00 and 4.00.

Plotted on log–log axes with `h` increasing to the right, each column is a V. The right arm is the truncation line, with slope `p`; the left arm is the rounding line, with slope −1; the vertex moves to larger `h` as `p` grows. The right arm is smooth, because truncation is a smooth function of `h`; the left is ragged, because rounding depends erratically on the bits of `x ± h`. An error that does not fall with slope `p` on the right signals a bug; one that rises with slope −1 on the left is rounding, and refining `h` only makes it worse.

#### Comparing with the Model

A single-point scan is noisy, because rounding errors may cancel by luck. The course's `scan_h()` therefore scans `h = 10^{−j/8}` and records the mean absolute error over 64 points `x ∈ [0.5, 1.5)`, which turns the rounding noise into a smooth curve. The model uses the matching averages `⟨|f|⟩ = ⟨|f″|⟩ = cos 0.5 − cos 1.5 = 0.8068` and `⟨|f‴|⟩ = sin 1.5 − sin 0.5 = 0.5181`.

**Example 1.20** (Error averaged over x: measured optimum versus model). The output of `scan_h()` for the three rules:

```text
--- Example 1.20: error averaged over x: measured optimum versus model
mean |error| over x in [0.5, 1.5):
forward : best h = 1.00e-08 (model 2.98e-08), best error = 4.45e-09 (model 2.40e-08)
central : best h = 5.62e-06 (model 1.01e-05), best error = 3.19e-12 (model 2.65e-11)
Richardson: best h = 1.78e-03 (~eps^(1/5) = 7.40e-04), best error = 2.95e-14
```

The measured optimal steps land within a factor of 3 of the model, and the minimum errors lie *below* it, by factors of 5 and 8, because the model assumes the rounding errors always add while on average they partly cancel. Richardson's best error, `3×10⁻¹⁴`, is a hundred times better than the central one, near `h ~ 10⁻³` as `ε^{1/5}` predicts. The program's model uses the conservative `ε` in place of `u`, which shifts the predicted `h*` by `√2` (forward) and `2^{1/3}` (central), invisible on a log plot.

The gap between model and measurement is the gap between a worst case and a typical case: a bound lets every rounding error take its most damaging sign, while an average over many `x` lets the signs vary. Section 1.5.1 meets the same gap in summation. The model still earns its keep, placing the optimum within a small factor and giving each arm the right slope, which is all that choosing a step requires.

#### Exercises

**Exercise 1.15.** Explain why, at `h = 10⁻¹¹` in Example 1.19, all three rules give the identical error `1.169×10⁻⁶`.

<details><summary>Answer</summary>

Truncation is negligible there, and sin is linear to far better than an ulp. The computed half-differences `sin(1 + h) − sin 1` and `sin 1 − sin(1 − h)` both come out as exactly 48666 ulps of `sin 1`, so `D₀ = D₊` exactly, and the same happens for the half step inside Richardson's rule. This is a coincidence of the ulp grid, not a law: at `h = 7×10⁻¹²` the forward and Richardson errors are `4.3×10⁻⁶` and `1.7×10⁻⁵`. What is general is that all three have the same size, set by rounding.

</details>

**Exercise 1.16.** By what factor does replacing `ε` with `u` in the model change the predicted `h*` for the forward and central differences?

<details><summary>Answer</summary>

`h₊* ∝ √u` changes by `√2 = 1.4142`, and `h₀* ∝ u^{1/3}` by `2^{1/3} = 1.2599`. The forward model value `2√ε = 2.98×10⁻⁸` becomes `2√u = 2.11×10⁻⁸`, as in Example 1.16.

</details>

### 1.4.3 Derivatives Without Subtraction

The `u/h` term comes from subtracting nearly equal numbers. Two techniques avoid that subtraction and remove the rounding wall.

#### The Complex-Step Derivative

If `f` is real-analytic, it extends to complex arguments, and its Taylor series in an imaginary step `ih` reads

    f(x + ih) = f(x) + ih f′(x) − (h²/2) f″(x) − i(h³/6) f‴(x) + O(h⁴).

Taking the imaginary part and dividing by `h`,

    Im f(x + ih)/h = f′(x) − (h²/6) f‴(x) + O(h⁴).

This second-order formula has *no subtraction*, so its rounding error is `O(u|f′|)` for any `h`, and `h` can be made absurdly small (`10⁻²⁰⁰`) so that truncation vanishes. The method is due to Lyness and Moler (1967) and was popularized by Squire and Trapp (1998).

The trick looks like magic and has a sober explanation. A finite difference extracts `f′` from the *change* in `f`, which is small, and so must subtract two large, nearly equal values: the hilltops of Section 1.2.1 again. The complex step perturbs `x` in a direction perpendicular to the real line. The real part of `f(x + ih)` carries `f(x)`, and the imaginary part carries `h f′(x)`, so the derivative arrives in its own channel and is never mixed with the large value `f(x)`. It is the difference between weighing a feather on a scale of its own and weighing a lorry twice, with and without the feather on board. The price is that `f` must be evaluated in complex arithmetic and must be analytic: built from operations with complex extensions, and free of `fabs`, `fmax` or branches on the value of `x`.

**Example 1.21** (The complex-step derivative). Squire and Trapp's test function `f(x) = eˣ/√(sin³x + cos³x)` at `x = 1.5`, with the exact derivative from the quotient rule:

```text
--- Example 1.21: the complex-step derivative
f(x) = e^x / sqrt(sin^3 x + cos^3 x),  f'(1.5) = 4.053427893898620
    h        central rel. error   complex-step rel. error
  1e-04    1.323e-08            1.323e-08
  1e-08    8.356e-09            0.000e+00
  1e-30    1.000e+00            0.000e+00
  1e-200    1.000e+00            2.191e-16
sin at x = 1, h = 1e-30: complex step - cos 1 = -1.1e-16 = -1 ulp(cos 1)
```

At `h = 10⁻⁴` both methods have the same truncation error, of opposite sign, as the expansions predict. At `10⁻⁸` the central difference is limited by rounding, while the complex step is exact. At `10⁻³⁰` the central difference returns 0 (`x ± h` round to `x`); the complex step is still perfect, and at `10⁻²⁰⁰` within one ulp. For sin, `Im sin(1 + ih)/h = cos 1 · sinh(h)/h` with `sinh(10⁻³⁰)/10⁻³⁰` rounding to 1, leaving one ulp from the product inside `csin`.

#### Forward-Mode Automatic Differentiation

*Automatic differentiation* (AD) applies the chain rule exactly, operation by operation (Griewank and Walther, 2008). In forward mode each quantity becomes a pair `(v, v′)`, a *dual number* `v + v′e` with the formal rule `e² = 0`, so that

    (a, a′) · (b, b′) = (ab, a′b + ab′),    sin(a, a′) = (sin a, a′ cos a),

and so on. Seeding the input as `(x, 1)` makes the output's second component `f′(x)`, with only rounding error. [Chapter 7](07-logistic-map.md#721-root-finding-on-gₙr) uses this: Newton's method for the superstable parameters of the logistic map needs `dg/dr` for `g(r) = f_r^{m}(½) − ½`, carried along the iteration as `x′ ← x(1 − x) + r(1 − 2x)x′`.

The rule `e² = 0` is the algebra of dropping second-order terms. Think of `e` as an infinitesimal so small that its square is exactly zero, which is precisely the level at which a derivative lives. Substituting `x + e` into a polynomial and expanding gives `f(x) + f′(x)e`: Taylor's series stopped after the linear term, with no truncation error, because the dropped terms are zero rather than merely small. Compare the complex step: there `(ih)³` is not zero, and its share of the imaginary part leaves the `O(h²)` truncation error; with `e² = 0` every higher power vanishes.

The four ways of computing a derivative in this chapter line up as follows:

| method | error | needs | cost |
|---|---|---|---|
| forward difference | `O(h) + O(u/h)`, best `~√u` | `f` as a black box | one extra evaluation |
| central difference | `O(h²) + O(u/h)`, best `~u^{2/3}` | `f` as a black box | two evaluations |
| complex step | `O(h²)`, with `h` as small as we like | complex-analytic code for `f` | one complex evaluation |
| forward-mode AD | rounding only | the source code of `f` | a small constant factor |

Moving down the table trades generality for accuracy: each method needs to know more about `f`, and in exchange stops paying for the subtraction.

**Example 1.22** (Forward-mode automatic differentiation). A small `Dual` type in C with `dadd`, `dmul`, `ddiv`, `dsin`, `dcos`, `dexp` and `dsqrt`, applied to the same test function:

```text
--- Example 1.22: forward-mode automatic differentiation
dual numbers: f(1.5) = 4.497780053946162, f'(1.5) = 4.053427893898620
relative error of f' = 0.0e+00
```

The derivative agrees with the analytic value to every printed digit, and with the complex step to `10⁻¹⁴`. AD costs a small constant factor but needs the source of `f`; finite differences need only a black box.

#### Exercises

**Exercise 1.17.** Implement the complex-step derivative of sin with `h = 10⁻³⁰` and verify it to about `10⁻¹⁶`. Why does the method fail for `f(x) = |x|`?

<details><summary>Answer</summary>

`Im sin(x + ih) = cos x sinh h`, and `sinh h/h = 1` exactly in double for `h = 10⁻³⁰`; the program finds an error of one ulp of `cos 1`. The method needs an analytic extension of `f`. The obvious complex version of `|x|`, the modulus `|z|`, is real-valued and not analytic, so `Im f(x + ih)/h = 0` for every `x`. Away from 0 one can use the analytic extension `±z` (sign of `x`), which gives the correct `±1`; at `x = 0` no analytic extension exists, matching the kink.

</details>

**Exercise 1.18.** Derive the recurrence `x′ₙ₊₁ = xₙ(1 − xₙ) + r(1 − 2xₙ)x′ₙ` used in Chapter 7 by applying dual-number arithmetic to `xₙ₊₁ = r xₙ(1 − xₙ)` with `r` as the seeded variable.

<details><summary>Answer</summary>

Seed `r = (r, 1)` and `x₀ = (½, 0)`. The product rule on `r · [x(1 − x)]` gives `r′ · x(1 − x) + r · (1 − 2x)x′ = x(1 − x) + r(1 − 2x)x′`.

</details>

## 1.5 Summation and Statistics

Monte Carlo averages and partition functions are long sums. Adding `n` numbers performs `n − 1` roundings, and how their errors accumulate depends on the order of the additions.

Picture filling a bucket with a teaspoon while weighing it on a scale that reads to a fixed fraction of the load. While the bucket is light, each spoonful registers; once it is heavy, the scale cannot resolve a spoonful, and each one is rounded, often in the same direction. Summation error depends on the size of the running total relative to the terms, not on the number of terms alone.

### 1.5.1 Adding Many Numbers

We compare left-to-right, compensated and pairwise summation on the same sum.

#### Recursive Summation

The obvious loop `s += xᵢ` is *recursive summation*. The `k`-th addition commits a rounding error of at most `u|sₖ|`, and `|sₖ| ≤ Σ|xᵢ|`, so

    |ŝₙ − sₙ| ≤ (n − 1) u Σ|xᵢ| + O(u²).

The bound grows linearly in `n`. Errors of random sign partially cancel, giving typical growth closer to `√n`, but adding a small constant to a growing sum rounds in the same direction for long stretches. The two growth laws are those of a random walk and a march: errors of random sign wander and their sum grows like the square root of the number of steps, while errors of one sign accumulate linearly. Which regime a sum is in depends on the data, not the code, so a bound must quote the march.

**Example 1.23** (Recursive summation of 1e7 copies of 0.1). The exact sum of ten million copies of `fl(0.1)` is `10⁶ + 5.6×10⁻¹¹`, which rounds to `10⁶`:

```text
--- Example 1.23: recursive summation of 1e7 copies of 0.1
naive sum = 999999.9998389754, error 1.61e-04
bound (n-1) u sum|x| = 1.11e-03
error in units of ulp(1e6) = 1383191
```

The error, `1.6×10⁻⁴`, is over a million ulps of the result but below the bound `1.1×10⁻³`. Within each binade the ulp of the running sum is fixed, so every added 0.1 is rounded in the same direction. [Chapter 5](05-pendulum.md#522-checking-the-elliptic-formula-by-simulation) meets this error in its simplest form: a simulation clock advanced by `t += dt` drifts, while `t = n·dt` does not.

#### Kahan's Compensated Summation

Kahan (1965) noticed that the rounding error of each addition can be recovered, as in TwoSum, and fed back into the next term:

```c
for (long i = 0; i < n; i++) {
    double y = t(i) - c;
    double s_new = s + y;
    c = (s_new - s) - y;     /* what was lost when y was added to s */
    s = s_new;
}
```

The variable `c` holds (minus) the low-order bits that `s + y` threw away, and they are subtracted from the next term: the cashier's separate column from TwoSum, settled at every transaction. The error bound becomes `2u Σ|xᵢ| + O(nu²)Σ|xᵢ|`, independent of `n` to first order. A word of warning: an optimizing compiler with `-ffast-math` may decide that `(s_new − s) − y` is algebraically zero and delete the compensation.

**Example 1.24** (Kahan compensated summation). The same ten million terms:

```text
--- Example 1.24: Kahan compensated summation
Kahan sum = 1000000.0000000000, error 0.00e+00
exact sum of the stored terms = 1e6 + 5.551e-11, which rounds to 1e6
```

Kahan's result is the correctly rounded value of the exact sum of the stored terms, at the cost of four operations per term instead of one.

#### Pairwise Summation

*Pairwise summation* splits the list in half, sums each half recursively and adds the two results. Each term passes through only about `log₂ n` additions, so the error bound is `⌈log₂ n⌉ u Σ|xᵢ|`. It is as fast as the naive loop when written with a blocked base case, and is the default in numpy. Our version recurses down to blocks of 8. The tree works like a knockout tournament: terms meet partners of similar size in the early rounds, and large partial sums meet only in the last few, so each addition combines numbers of comparable magnitude, the condition under which addition is accurate.

**Example 1.25** (Pairwise summation). Again ten million copies of 0.1:

```text
--- Example 1.25: pairwise summation
pairwise sum = 1000000.0000000000, error 0.00e+00
bound ceil(log2 n) u sum|x| = 2.66e-09
```

Here the result happens to be exact. In general it is not, but `log n` growth is far gentler than recursive summation's `n`.

#### Exercises

**Exercise 1.19.** Sum `Σ_{k=1}^{10⁶} 1/k²` forward (largest terms first) and backward, and compare with `π²/6 − (1/n − 1/(2n²) + 1/(6n³))`. Which order is better and why?

<details><summary>Answer</summary>

Backward is better: the program measures `4.4×10⁻¹⁴` forward and `0` backward. Summing small terms first lets them accumulate before they meet the large partial sum; summed forward, each tiny `1/k²` is added to a sum near 1.64 and loses most of its digits.

</details>

**Exercise 1.20.** Derive the recursive-summation bound `(n − 1)u Σ|xᵢ|` from the standard model.

<details><summary>Answer</summary>

`ŝₖ = (ŝₖ₋₁ + xₖ)(1 + δₖ)`. Unrolling, `ŝₙ = Σᵢ xᵢ ∏_{k=max(i,2)}^{n}(1 + δₖ)`, and each product differs from 1 by at most `(n − 1)u + O(u²)`. Hence `|ŝₙ − sₙ| ≤ (n − 1)u Σ|xᵢ| + O(u²)`.

</details>

### 1.5.2 Mean and Variance

Estimators combine sums, and the formula that combines them decides their accuracy.

#### The One-Pass Formula

The variance can be written as `Var x = ⟨x²⟩ − ⟨x⟩²`, which needs a single pass over the data accumulating `Σx` and `Σx²`. This is how the course's Ising code computes the specific heat, `C = (⟨E²⟩ − ⟨E⟩²)/(NT²)` in [Chapter 10](10-ising.md). When the mean is large compared with the spread, the two terms are nearly equal and their difference cancels catastrophically. The condition number of that final subtraction is

    κ = (⟨x²⟩ + ⟨x⟩²)/Var ≈ 2⟨x⟩²/Var,

which is roughly the square of mean/std. The variance as a function of the data is much better conditioned, with `κ = √(1 + ⟨x⟩²/Var)`; the one-pass formula squares that number (Chan, Golub and LeVeque, 1983).

This is the hilltop picture of Section 1.2.1 once more: `⟨x²⟩` and `⟨x⟩²` are two tall hills, and the variance is the small difference in their heights. Shifting the data by a constant raises both hills without changing the difference, so a large mean adds to what must be cancelled without adding information. Stable formulas work with deviations from the mean, which is measuring the height difference directly from one summit to the other.

**Example 1.26** (The one-pass variance goes negative). The data `{4, 7, 13, 16}` have variance 22.5. Shift them by `10⁹`, which leaves the variance unchanged:

```text
--- Example 1.26: the one-pass variance goes negative
variance of 1e9 + {4,7,13,16} (exact 22.5): naive -128.000
<x^2> ~ 1.000e+18, ulp(<x^2>) = 128
condition of the final subtraction 2<x>^2/var = 8.89e+16, 1/u = 9.01e+15
```

The textbook formula returns `−128`. Both terms are near `10¹⁸`, whose ulp is 128, so their difference is a multiple of 128 and 22.5 is invisible. With `κu ≈ 10` not one digit is correct. In the Ising model energies are `O(N)` and fluctuations `O(√N)`, so `κ` grows like `N`; with the course's `16×16` lattice and integer energies it is harmless, but it is a trap for larger runs.

#### Welford's Update

Welford (1962) updates the mean and the sum of squared deviations `M₂` one point at a time:

    mₖ = mₖ₋₁ + (xₖ − mₖ₋₁)/k,     M₂,ₖ = M₂,ₖ₋₁ + (xₖ − mₖ₋₁)(xₖ − mₖ),

and `Var = M₂/n`. Only deviations from the current mean are ever squared, so no large numbers cancel. Its error grows like `κ` rather than `κ²`. The two-pass algorithm, which computes the mean first and then `Σ(xᵢ − x̄)²`, is equally accurate but needs the data twice.

**Example 1.27** (Welford's update). The shifted data again, with the running state:

```text
--- Example 1.27: Welford's update
Welford 22.500000, two-pass 22.500000
  k   x_k - 1e9   mean - 1e9   M2
  1           4       4.0000    0.000
  2           7       5.5000    4.500
  3          13       8.0000   42.000
  4          16      10.0000   90.000
```

Both stable algorithms return 22.5; the running `M₂` accumulates 4.5, 42 and 90 `= Σ(xᵢ − 10)²`. [Chapter 10](10-ising.md#1012-exact-enumeration-of-small-lattices) measures the same contrast on the energy of the Ising model.

This completes the chapter's toolkit: the rounding model, the condition number, the order of a method, and the balance between truncation and rounding. [Chapter 2](02-linear-algebra.md) asks the same questions of a whole linear solve, where `κ(A)` takes the place of the lever of Section 1.2 and backward stability the place of a well-chosen formula.

#### Exercises

**Exercise 1.21.** Estimate the number of correct digits left in the one-pass variance of the shifted data.

<details><summary>Answer</summary>

`κ ≈ 2(10⁹ + 10)²/22.5 ≈ 8.9×10¹⁶`, and `κu ≈ 9.9 > 1`: no correct digits, as the `−128` shows. The variance problem itself has `κ ≈ 2.11×10⁸`, so a stable algorithm can still deliver about eight digits even for perturbed data.

</details>

**Exercise 1.22.** Derive Welford's `M₂` update from the definition `M₂,ₖ = Σ_{i≤k}(xᵢ − mₖ)²`.

<details><summary>Answer</summary>

Write `M₂,ₖ = Σ_{i≤k} xᵢ² − k mₖ²`. Then `M₂,ₖ − M₂,ₖ₋₁ = xₖ² − k mₖ² + (k − 1)mₖ₋₁²`. Using `k mₖ = (k − 1)mₖ₋₁ + xₖ`, this simplifies to `(xₖ − mₖ₋₁)(xₖ − mₖ)`.

</details>

## Further reading

- D. Goldberg, *What Every Computer Scientist Should Know About Floating-Point Arithmetic*, ACM Computing Surveys, 1991.
- N. J. Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM, 2002.
- P. H. Sterbenz, *Floating-Point Computation*, Prentice-Hall, 1974.
- D. E. Knuth, *The Art of Computer Programming, Vol. 2: Seminumerical Algorithms*, 3rd ed., Addison-Wesley, 1997.
- W. Kahan, *Further Remarks on Reducing Truncation Errors*, Communications of the ACM, 1965.
- B. P. Welford, *Note on a Method for Calculating Corrected Sums of Squares and Products*, Technometrics, 1962.
- T. F. Chan, G. H. Golub and R. J. LeVeque, *Algorithms for Computing the Sample Variance: Analysis and Recommendations*, The American Statistician, 1983.
- L. F. Richardson and J. A. Gaunt, *The Deferred Approach to the Limit*, Philosophical Transactions of the Royal Society A, 1927.
- J. N. Lyness and C. B. Moler, *Numerical Differentiation of Analytic Functions*, SIAM Journal on Numerical Analysis, 1967.
- W. Squire and G. Trapp, *Using Complex Variables to Estimate Derivatives of Real Functions*, SIAM Review, 1998.
- A. Griewank and A. Walther, *Evaluating Derivatives*, 2nd ed., SIAM, 2008.
- L. N. Trefethen, *Spectral Methods in MATLAB*, SIAM, 2000.
