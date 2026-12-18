# Introduction

A search radar tests a million range cells on every scan, and one of them
lights up. Across the laboratory, a qubit prepared a thousand times and
measured along `z` comes out "up" 756 times. The two events look nothing
alike, one a voltage crossing a threshold, the other a count of clicks,
but the questions they raise are the same. Is something really there, or
is this the noise doing what noise does? If something is there, what is
it, and how well do the data pin it down? How sure can anyone be, and what
would it take to be surer? Those are the questions of statistical
inference, and this book answers them for the two kinds of measurement a
physicist or an electrical engineer meets most: the clicks of a quantum
experiment and the echoes of a radar.

This book teaches probability and statistical inference from the axioms to
the Kalman filter, in twelve chapters, with every number checked by a
program. It is written for a third-year undergraduate in physics or
electrical engineering who knows calculus, linear algebra, complex
numbers, Fourier transforms and Python with NumPy, and who has met, or is
meeting, quantum mechanics and radar. No statistics is assumed:
probability starts from its axioms in [Chapter
1](01-probability-born-rule.md). By the end you will be able to derive the
distribution of a measured quantity from the physics that produces it; to
say how far an average, a simulation or a normal approximation can be
trusted, out to a false-alarm probability of `10⁻⁶`; to build estimators
and know how close they come to the best possible; to design a detector
and quote an honest significance; to attach an interval or a posterior to
every estimate and know what it promises; to fit models and spectra; and
to do all of it online, one measurement at a time.

This Introduction says what statistical inference is and why it matters,
how the book is built and in what orders it can be read, what it assumes,
how its code is used, where intuition fails, and the conventions it
follows. The conventions matter: a variance quoted per quadrature where
the total was meant, a gamma law given its rate where its scale was
expected, or a one-sided level read as a two-sided one each give an answer
that looks reasonable and is wrong.

## What statistical inference is

Probability and statistics run in opposite directions. *Probability*
starts from a model and predicts data: if receiver noise is circular
complex Gaussian with unit power, how often does its power exceed 13.8?
*Statistics* starts from data and reasons back to the model: given these
thousand noise samples, what is the noise power, and is it really
Gaussian? Probability is deduction, and its answers are exact. Statistics
is induction, and its answers come with an error, which the subject's
whole art is to state correctly. The book needs both, in that order.

Inference has three classical tasks, and a fourth that combines them.

- **Estimation** turns data into a number: a qubit's Bloch vector, the
  noise power, an echo's delay, a Rabi frequency.
- **Testing**, which radar engineers call **detection**, turns data into a
  decision: target or noise, entangled or local, model right or wrong.
- **Uncertainty quantification** says how wrong an estimate might be: a
  standard error, a confidence interval or a Bayesian posterior.
- **Sequential inference** does all three while the data are still
  arriving, and decides when it has seen enough.

Each task has a quantum face and a radar face, and the book shows both.

| Task | A quantum question | A radar question | Chapters |
|---|---|---|---|
| Model the data | How are shots and photons distributed? | How are noise and clutter distributed? | 1, 2 |
| Trust averages | How many shots pin down a probability? | How is `P_fa = 10⁻⁶` verified? | 3, 4, 5 |
| Estimate | What is the qubit's Bloch vector? | What is the echo's delay? | 6, 7 |
| Decide | Is local realism ruled out? | Is there a target in this cell? | 8 |
| Quantify | How sure is a spin-up fraction? | How well is the noise level known? | 9, 10 |
| Fit and track | What is the Rabi frequency? | Where is the aircraft? | 11, 12 |

### The two running data sets

Two data sets run through all twelve chapters, regenerated from the same
fixed seeds every time, and each chapter asks them a new question.

**The spin-½ experiment.** The running qubit has its Bloch vector at polar
angle `θ = π/3` and azimuth `φ = 0`, so `r = (0.8660254, 0, 0.5)`. Born's
rule gives "up" along `z` with probability `p_z = 0.75`, along `x` with
`p_x = 0.9330127` and along `y` with `p_y = 0.5`. The qubit is usually
measured 1000 times per axis. Around it sit the book's other quantum
measurements: photon counts in a window of mean 4, from coherent light,
from thermal light and from the number state `|8⟩` detected with
efficiency ½; signal photons counted over a dark background; a Rabi scan
of 41 drive times `t = 0.1k μs`, 200 shots each, of an oscillation at 0.5
MHz with contrast 0.95 and offset 0.02; phase estimation with ten qubits,
in a product state and in an entangled GHZ state; and a Bell test on a
singlet of visibility 0.9.

**The pulse-Doppler radar.** Its receiver noise is circular complex
Gaussian with unit power, so the power of each sample is exponential with
unit mean. A square-law detector with a false-alarm probability of `10⁻⁶`
thresholds the power at `T = ln 10⁶ = 13.8155`, and a steady target needs
an SNR of 13.18 dB to be detected with probability 0.9. Around it sit
fluctuating Swerling targets; spiky Weibull clutter of shape 1.5 and
K-distributed clutter of shape 1; a constant-false-alarm-rate (CFAR)
detector with 16 reference cells; a 10 μs rectangular pulse and a 1 MHz
chirp sampled at 4 MHz; a dwell of 32 pulses at a pulse repetition
frequency (PRF) of 1 kHz, with ground clutter whose Doppler spectrum is 10
Hz wide; and an aircraft at 50 km closing at 150 m/s, tracked for 100
scans with 50 m range measurements.

Returning to the same data is a teaching device. The exponential noise
power of [Chapter 1](01-probability-born-rule.md) is the false-alarm law
of [Chapter 2](02-counting-noise.md), the sum whose tail defeats the
central limit theorem in [Chapter 3](03-limit-theorems.md), the rare event
that [Chapter 4](04-monte-carlo.md) learns to simulate, the sample behind
OS-CFAR in [Chapter 5](05-order-statistics.md), and the pivot of an exact
interval in [Chapter 9](09-confidence-intervals.md). Each time the same
numbers answer a new question, and the reader sees what the new tool adds.

## Why it matters

Every measurement in physics ends as a statistical statement. A particle's
mass is quoted with an error bar, a discovery is announced at five
standard deviations, and a quantum gate's fidelity is estimated from a
finite number of shots; each number is only as good as the reasoning that
attaches the error to it. Engineering is no different. A radar is
specified by a detection probability at a false-alarm probability, and a
tracker's error ellipse is a covariance matrix whose honesty is a
statistical question. The quantum and radar data are where the physics
itself forces statistics on the experimenter. Born's rule makes every
quantum measurement a random draw, a loaded coin whose bias is set by
geometry, and no better apparatus removes it; thermal noise makes every
radar sample a random draw, set by Boltzmann's constant and the
temperature. The question is never whether there is noise, but how to
reason through it.

The ideas also travel. The likelihood ratio that [Chapter
1](01-probability-born-rule.md) meets in Bayes' theorem becomes the
optimal detector of [Chapter 8](08-detection.md) (Neyman and Pearson
1933), the principle behind digital receivers and screening tests. The
bootstrap of [Chapter 9](09-confidence-intervals.md) is the working tool
of experimental science wherever no formula for an error bar exists, and
the Kalman filter of [Chapter 12](12-kalman-sequential.md) guides
spacecraft and phones. The warnings travel too: the peeking of [Chapter
12](12-kalman-sequential.md), which inflates a false-alarm rate, and the
look-elsewhere effect of [Chapter 8](08-detection.md), which deflates a
significance, are well-known ways for a published result to fail to
replicate. Learning these ideas on data whose physics you understand is a
good way to learn them for every field that uses them.

## How this book teaches inference

The book grows out of a course, *Statistical Inference for Physics and
Signals*, built around one Python module, `statkit.py`, and twelve
notebooks. The course's theory companion states each chapter's results
tersely, for a reader who already knows the subject. This book keeps every
result, derivation and number, and teaches them at the pace of a student
meeting them for the first time. Three choices shape it.

**Every idea is asked one quantum question and one radar question.** The
binomial law counts spin-up shots and false alarms; the Fisher information
bounds a qubit's polar angle and an echo's delay; the Neyman–Pearson lemma
builds a radar detector and judges a Bell test. A method seen working, and
failing, on both is understood.

**Every numerical answer is checked against an independent one**, by a
program that comes with each chapter (see "How to use the code"). Because
many of the numbers come from simulations, and a simulated number is
itself random, each is checked against a closed form, a second method or
an exact sum, within a stated number of standard errors.

**Every chapter has a place where the naive method fails.** Each names a
natural expectation, shows that it is wrong, and shows why: an unbiased
estimator that returns impossible states, a nominal 95 % interval that
covers under 5 % of the time, a convergence diagnostic that reports
convergence to the wrong answer. A section below collects them.

### Analogies, comparisons and callbacks

Much of inference is a few lines of algebra; what takes time is seeing
what the algebra means. The book explains each idea more than one way, and
it draws on pictures such as these:

- probability as bookkeeping of a measure, a unit of mass spread over the
  sample space;
- Born's rule as a loaded coin whose bias is set by geometry, the angle
  between the Bloch vector and the measurement axis;
- the Rayleigh envelope as the length of a random walk of two steps, the
  in-phase and quadrature components;
- the law of large numbers as an opinion poll; the central limit theorem
  as a sum that forgets the shape of its parts; and the tail as the place
  where it remembers;
- importance sampling as fishing where the fish are and correcting for the
  bait;
- autocorrelation as a pundit repeating yesterday's opinion: many quotes,
  few independent views;
- order statistics as the finishing order of a race, and OS-CFAR as
  judging a voice against the `k`-th loudest person in the room;
- the likelihood as a landscape and the maximum-likelihood estimate as its
  summit, with the Fisher information as the sharpness of the peak;
- the Cramér–Rao bound as a speed limit set by the data, and the threshold
  effect as a road that collapses below a certain SNR;
- the Neyman–Pearson test as a budget for false alarms, spent where it
  buys the most detections;
- the look-elsewhere effect as the Texas sharpshooter, who paints the
  target around the tightest cluster of holes;
- coverage as a net thrown many times, not one throw;
- the bootstrap as pulling yourself up by resampling the data you have;
- the prior as a starting bet updated by evidence, and conjugacy as a
  family closed under updating;
- least squares as springs pulling a line toward the points, and leakage
  as light spilling from a bright neighbour;
- the Kalman filter as blending a forecast with a noisy observation,
  weighted by trust, and the sequential probability ratio test as a jury
  that may stop deliberating as soon as the case is clear.

It also compares, because a method is best understood next to its rival:
Chebyshev against Hoeffding against the exact tail; the mean against the
median; moments against maximum likelihood; Wald's interval against
Wilson's; confidence against credibility; a fixed-sample test against a
sequential one. And it calls back, because statistics reuses its few ideas
relentlessly. The Fisher information that sets the Cramér–Rao bound in
[Chapter 7](07-cramer-rao.md) returns as the Jeffreys prior in [Chapter
10](10-bayesian-inference.md), as the curvature matrix of a nonlinear fit
in [Chapter 11](11-least-squares-spectra.md), and as the width of a
qubit's posterior in [Chapter 12](12-kalman-sequential.md).

## The thread through the twelve chapters

Read in order, the chapters fall into four parts: **foundations**
([Chapter 1](01-probability-born-rule.md), [Chapter
2](02-counting-noise.md)), the distributions of counting and noise; **how
far to trust an average** ([Chapter 3](03-limit-theorems.md) to [Chapter
5](05-order-statistics.md)), on limit theorems, simulation and descriptive
statistics; **inference proper** ([Chapter 6](06-maximum-likelihood.md) to
[Chapter 10](10-bayesian-inference.md)), which estimates, bounds, decides
and quantifies uncertainty, first in the frequentist way and then in the
Bayesian; and **models and time** ([Chapter
11](11-least-squares-spectra.md), [Chapter 12](12-kalman-sequential.md)).
Five ideas run under all four.

- **The likelihood.** The probability of the observed data, read as a
  function of the unknown, carries everything the data say. Its ratio is
  the evidence in Bayes' theorem ([Chapter
  1](01-probability-born-rule.md)) and the optimal detector ([Chapter
  8](08-detection.md)); its maximum is the estimator of [Chapter
  6](06-maximum-likelihood.md); its curvature is the Fisher information of
  [Chapter 7](07-cramer-rao.md); its drop from the maximum gives the
  profile interval of [Chapter 9](09-confidence-intervals.md); times a
  prior it is the posterior of [Chapter 10](10-bayesian-inference.md);
  accumulated shot by shot it is the sequential test of [Chapter
  12](12-kalman-sequential.md).
- **The exponential law of noise and its relatives.** Unit exponential
  power, χ² sums, gamma laws and their order statistics carry the radar
  half of the book, from the threshold `ln 10⁶` in [Chapter
  1](01-probability-born-rule.md) to the noncoherent integration of
  [Chapter 3](03-limit-theorems.md), the CFAR tests of [Chapter
  5](05-order-statistics.md) and [Chapter 8](08-detection.md), and the
  pivot of [Chapter 9](09-confidence-intervals.md), and their closed forms
  let every simulation be checked.
- **The `1/√N` law, and its three failures.** The error of an average
  falls as one over the square root of the sample size ([Chapter
  3](03-limit-theorems.md), [Chapter 4](04-monte-carlo.md)), but not in
  the tail, where a probability of `10⁻⁶` needs a relative accuracy the
  central limit theorem never promised; not for correlated samples, where
  `N` draws are worth `N/(2τ_int)` ([Chapter 4](04-monte-carlo.md),
  [Chapter 10](10-bayesian-inference.md)); and not at all when the mean
  does not exist, as for the ratio `Q/I` of receiver noise ([Chapter
  3](03-limit-theorems.md)).
- **Information as currency.** One `z` shot of the running qubit carries
  exactly one unit of Fisher information about its polar angle ([Chapter
  7](07-cramer-rao.md)). Information adds over independent data, is lost
  to nuisance parameters, sets the best accuracy any estimator can reach,
  and can be bought faster with an entangled probe.
- **Local against global.** Many of the book's failures share one shape: a
  method that looks near an answer misses what happens far away. The
  central limit theorem describes the bulk, not the tail ([Chapter
  3](03-limit-theorems.md)); a goodness-of-fit test checks the bulk, not
  the threshold ([Chapter 5](05-order-statistics.md)); the Cramér–Rao
  bound is a local curvature and the threshold effect a global outlier
  ([Chapter 7](07-cramer-rao.md)); a Markov chain's diagnostics see only
  the mode it visits ([Chapter 10](10-bayesian-inference.md)).

## A roadmap

One paragraph per chapter follows, with the result each builds to; the
chapter named derives and checks each number.

**[Chapter 1](01-probability-born-rule.md), Probability, Random Variables
and Born's Rule.** Kolmogorov's (1933) axioms define probability as a
measure, and Bayes' theorem follows in a few lines. A change of variables
with its Jacobian turns the two Gaussian quadratures of receiver noise
into a uniform phase, a Rayleigh envelope of mean 0.886227 and an
exponential power, so a square-law threshold of `ln 10⁶ = 13.8155` gives a
false-alarm probability of `10⁻⁶`; dropping the Jacobian gives a "density"
of total mass `√π`. Born's rule `P(±1) = (1 ± r·n)/2` is an ordinary
two-point law, and 1000 shots per axis of the running qubit invert to a
Bloch vector of length 1.022, outside the ball of physical states. And
when one target hides among `10⁶` cells, an alarm from a detector with
`P_d = 0.9` and `P_fa = 10⁻⁶` means a target with probability only 0.47.

**[Chapter 2](02-counting-noise.md), The Distributions of Counting and
Noise.** The binomial law counts spin-up shots, 750 ± 13.69 in 1000 `z`
shots, half the spread a Poisson model of the same mean would claim; the
Poisson law counts the false alarms of `10⁶` cells to within `10⁻⁶`, by Le
Cam's bound. Photon counts separate light by its Fano factor: at a mean of
4 photons, coherent light has variance 4, thermal light 20, and the number
state `|8⟩` seen with efficiency ½ only 2. The Rice envelope and the
Marcum `Q` function give the 13.18 dB a steady target needs for
`P_d = 0.9` at `P_fa = 10⁻⁶`, against 21.14 dB for a Swerling 1 target and
17.30 dB for Swerling 3. M-of-N confirmation is a binomial tail: 2-of-3
lifts 0.9 to 0.972 and crushes `10⁻³` to `3 × 10⁻⁶`.

**[Chapter 3](03-limit-theorems.md), Limit Theorems.** For the chance that
1000 shots miss `p_z` by 0.05, Chebyshev's bound overstates the exact
binomial tail 248-fold, Hoeffding's 44.5-fold, and the
continuity-corrected normal approximation is within 1 %. The Berry–Esseen
bound measures how fast a sum of `N` exponential powers becomes Gaussian.
But a threshold at `10⁻⁶` sits in the tail, where the Gaussian threshold
lets through 217 times the designed false alarms at `N = 10`. Chernoff's
bound works on the right scale, exponential in `N`; its threshold is never
too low and costs only 0.52 dB at `N = 10`. And the average of a thousand
values of `Q/I` from receiver noise is as uncertain as a single one, while
their median has a standard error of 0.04967.

**[Chapter 4](04-monte-carlo.md), Monte Carlo and Sampling.** A Monte
Carlo error falls as `N^{−1/2}` in any dimension, so measuring a
probability of `10⁻⁶` to 10 % takes `10⁸` trials. Samplers by inverse
transform, rejection and Box–Muller come first. A run of `10⁶` noise
samples sees no false alarm at all in 36.79 % of runs and reports
`P̂_fa = 0` with a zero error bar. Importance sampling reaches 4.3 %
precision from `10⁴` samples, where plain sampling would need `5.4 × 10⁴`
times as many, and the best proposal is almost exactly the Chernoff tilt
of [Chapter 3](03-limit-theorems.md). The integrated autocorrelation time
`τ_int` turns `10⁵` draws of a correlated chain into about 5000
independent ones, and a 32-pulse clutter dwell into fewer than two.

**[Chapter 5](05-order-statistics.md), Descriptive Statistics, Order
Statistics and the Empirical Distribution.** The thermal-light Fano factor
is `√60 = 7.746` times noisier to measure than a laser's. One 25 dB
interferer in a 16-cell CFAR window multiplies the mean by 20.8, raising a
cell-averaging threshold by 13.17 dB, but moves the median by only 10 %.
Rényi's representation of exponential order statistics gives the OS-CFAR
multiplier `α = 20.9542` for the 12th of 16 cells in one product formula.
The empirical distribution function and kernel density estimates follow,
and a background with 1 % of contaminating clutter passes a
Kolmogorov–Smirnov test while multiplying the false alarms at `10⁻⁶` by
2513.

**[Chapter 6](06-maximum-likelihood.md), Point Estimation and Maximum
Likelihood.** An estimator is judged by its bias, variance and mean
squared error, and the unbiased variance estimate is not the one with the
smallest error. The method of moments loses almost nothing to maximum
likelihood for Rayleigh clutter (efficiency 0.915) and little for Weibull
(0.889), but keeps only 0.083 in K-distributed clutter. For the qubit,
linear inversion is unbiased and returns an unphysical density matrix
about half the time (0.5189 at 1000 shots per axis); the
maximum-likelihood state stays in the Bloch ball and has the smaller mean
squared error, `1.727/N` against `2/N`.

**[Chapter 7](07-cramer-rao.md), Fisher Information and the Cramér–Rao
Bound.** The Cramér–Rao bound turns the Fisher information into the
smallest variance an unbiased estimator can have. Each `z` shot carries
exactly one unit about the qubit's polar angle, so 1000 shots fix it to no
better than 0.0316 rad, and the maximum-likelihood estimate's mean squared
error is only 0.16 % above that bound. At 20 dB the chirp locates a target
to 5.13 m inside a 150 m resolution cell. Below a threshold SNR, outliers
take over: at 13.18 dB the mean squared delay error is 36 to 39 times the
bound. Ten qubits in a GHZ state estimate a phase `√10` times better than
ten independent ones, the Heisenberg limit against the standard quantum
limit, but only inside a window where the answer is already known.

**[Chapter 8](08-detection.md), Hypothesis Testing and Detection.** The
Neyman–Pearson lemma (Neyman and Pearson 1933) says the likelihood-ratio
test spends a false-alarm budget best; for a target of unknown phase it
thresholds the power at 13.8155, whatever the SNR. An ROC area of 0.956
for a Swerling 1 target sounds excellent and hides a `P_d` of 0.53 where
the radar operates. With unknown noise power the generalized likelihood
ratio test is exactly cell-averaging CFAR, whose ignorance costs 2.01 dB.
A Bell test with 1000 trials gives `Ŝ = 2.481 ± 0.099`; the naive analysis
calls this 4.86 standard deviations, while a test valid for every local
model, memory included, claims only `p ≤ 9.5 × 10⁻⁴`. Scanning a
32,000-cell range–Doppler map turns a local five-sigma excess into a
global 2.36 sigma.

**[Chapter 9](09-confidence-intervals.md), Confidence Intervals and
Resampling.** Coverage is a property of a procedure, and it can often be
computed exactly. Sixteen CFAR reference cells know the noise level only
to between −1.89 dB and +2.43 dB at 95 %, from an exact χ² pivot. The Wald
interval for a proportion covers 94.2 % with 43 shots and 79.5 % with 44,
and at 50 shots its worst case is 4.9 %; Wilson's interval is far better,
and Clopper and Pearson's never undercovers. A million alarm-free cells
bound `P_fa` only by `3.69 × 10⁻⁶`. Profile likelihood handles a signal
over dark counts without reaching below zero, and the bootstrap gives
intervals where no formula exists, except for a sample maximum, where its
coverage is exactly zero.

**[Chapter 10](10-bayesian-inference.md), Bayesian Inference.** A prior
and the likelihood give a posterior, and conjugate priors make the update
arithmetic. The Jeffreys prior is the same in every parametrization, and
for a qubit it is uniform in the Bloch angle. After 1000 shots a credible
and a confidence interval agree to `2.4 × 10⁻⁴`; after 10 "up" results in
10 shots they part, and the Jeffreys interval covers only 92.4 % of
experiments. A Rabi frequency's posterior width, 0.920 kHz, matches the
Cramér–Rao bound, and Metropolis–Hastings chains reproduce it at the
textbook acceptance rate of 0.44. But if the prior allows frequencies up
to 10 MHz, the alias at `10 MHz − f` holds exactly half the posterior
mass; a chain that never visits it reports perfect convergence, and only a
second chain started there exposes a Gelman–Rubin statistic near 7000.

**[Chapter 11](11-least-squares-spectra.md), Least Squares, Model Fitting
and Spectral Estimation.** The Gauss–Markov theorem makes least squares
the best linear unbiased estimator. A parabola fitted to an antenna
pattern passes its χ² test in most experiments while biasing the beamwidth
by 3.2 standard deviations. The binomial fit of the Rabi scan is
iteratively reweighted least squares; an unweighted fit keeps only 82 % of
the information on the frequency. The periodogram's variance does not
shrink with more data; Bartlett and Welch averaging does, and a Hann
window pulls the clutter leakage at 250 Hz from 24.4 dB above the noise to
below it.

**[Chapter 12](12-kalman-sequential.md), Sequential Inference: The Kalman
Filter and Sequential Tests.** Yesterday's posterior is today's prior, and
for a linear Gaussian model the recursion is the Kalman filter: it turns
the aircraft's 50 m range measurements into a 21.3 m track, exactly as
conditioning the whole 102-dimensional joint Gaussian would. Tuned with
process noise a hundred times too small, it claims 12.4 m and delivers
60.6 m. Wald's sequential probability ratio test decides whether the qubit
is the one prepared in 33.4 or 36.1 shots on average, under half the 80
shots of the best fixed-sample test, while a fixed test checked after
every shot rejects a true null 13.4 % of the time within 1000 shots
instead of 1 %.

## Where intuition fails

Each chapter has a result that contradicts a natural expectation, worth
knowing in advance.

- **[Chapter 1](01-probability-born-rule.md): an unmeasured outcome is not
  an event.** Summing over the unobserved `x` outcome predicts
  `P(z = +) = ½` for every state; Born's rule says 0.75 for the running
  qubit. The difference, 0.25, is interference: quantum mechanics is a
  family of probability spaces, one per measurement context. And an
  excellent detector's alarm is a coin toss when targets are as rare as
  false alarms.
- **[Chapter 2](02-counting-noise.md): the mean is not the distribution.**
  Thermal and coherent light of the same mean differ by a factor 10.9 in
  empty windows, and a Rayleigh threshold in Weibull clutter of the same
  mean power lets through 284 times the designed false alarms. The tail
  decides.
- **[Chapter 3](03-limit-theorems.md): the central limit theorem is about
  the middle.** Its error is small in absolute terms and enormous relative
  to `10⁻⁶`, for any number of pulses a radar would integrate. And a ratio
  of noisy quantities may have no mean, so averaging it gains nothing.
- **[Chapter 4](04-monte-carlo.md): a simulation can be confidently
  wrong.** Zero hits give an estimate of zero with a standard error of
  zero, and an importance-sampling proposal with too light a tail has
  infinite variance yet prints a finite error bar.
- **[Chapter 5](05-order-statistics.md): a goodness-of-fit test checks the
  bulk, not the threshold.** Contamination that moves the distribution
  function by at most 0.0070 is invisible in the bulk and decisive at
  `10⁻⁶`. A density estimate at the edge of its support is off by more than a
  factor two.
- **[Chapter 6](06-maximum-likelihood.md): unbiased is not correct.** The
  unbiased estimate of a qubit often returns a density matrix with a
  negative eigenvalue; the constrained estimate is biased toward the
  centre of the Bloch ball and has the smaller error. The variance
  estimator with the smallest error divides by `n + 1`.
- **[Chapter 7](07-cramer-rao.md): the bound is local.** The Cramér–Rao
  bound is the curvature of the likelihood at the truth, and the estimator
  searches the whole window. An ideal rectangular pulse has a zero bound,
  and a real receiver's bound depends on its sample rate. Accuracy is not
  resolution.
- **[Chapter 8](08-detection.md): a p-value is not the probability that
  the null is true.** Trusting the Gaussian tail and independent trials, a
  Bell test claims a p-value a thousand times smaller than one valid for
  every local model, and scanning many cells makes a local excess look
  rarer than it is.
- **[Chapter 9](09-confidence-intervals.md): coverage is not monotone, and
  resampling is not magic.** One more shot can cost the Wald interval
  almost fifteen points of coverage, and the bootstrap's interval for the
  end point of a uniform law never covers the truth.
- **[Chapter 10](10-bayesian-inference.md): a chain cannot see what it
  never visits.** Aliased Rabi frequencies have identical likelihoods, and
  only the prior separates them. Convergence diagnostics can prove
  non-convergence, never convergence.
- **[Chapter 11](11-least-squares-spectra.md): a passing χ² test does not
  mean a right model.** A systematic misfit can hide in the noise while it
  biases the parameters, weights taken from the data bias a fit, and more
  data do not make a periodogram less noisy.
- **[Chapter 12](12-kalman-sequential.md): a filter's covariance is not an
  error bar, and peeking is not free.** `P` is computed from the model,
  not the data, and a fixed-sample test checked after every shot loses its
  size.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend
on one another. The table lists what each chapter uses; parentheses mark a
light dependence, one section or one comparison.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Probability and Born's rule | (none) | all |
| 2 Counting and noise | 1 | 3, 4, 5, 6, 8, 9, 10, (7), (11), (12) |
| 3 Limit theorems | 1, 2 | 4, 5, 9, (6), (7), (8), (11) |
| 4 Monte Carlo | 1, 2, 3, (5) | 10, (5), (8), (9), (11) |
| 5 Order statistics and the ECDF | 1, 2, 3, (4) | 8, (4), (6), (9), (11) |
| 6 Maximum likelihood | 1, 2, (3), (5) | 7, 9, 10, 11, 12, (8) |
| 7 Fisher information | 6, (2), (3) | 10, 11, (8), (12) |
| 8 Testing and detection | 1, 2, 5, (3), (4), (6), (7) | 9, 12, (10), (11) |
| 9 Intervals and resampling | 2, 3, 6, 8, (4), (5) | 10, (11), (12) |
| 10 Bayesian inference | 1, 2, 4, 6, 7, 9, (8) | 12, (11) |
| 11 Least squares and spectra | 6, 7, (2), (3), (4), (5), (8), (9), (10) | (12) |
| 12 Sequential inference | 6, 8, 10, (2), (7), (9), (11) | (none) |

[Chapter 1](01-probability-born-rule.md) and [Chapter
2](02-counting-noise.md) are the foundation, used everywhere, and [Chapter
6](06-maximum-likelihood.md) and [Chapter 7](07-cramer-rao.md) the core of
estimation under every later chapter. A reader in a hurry to estimate and
test can read [Chapter 3](03-limit-theorems.md) to [Chapter
5](05-order-statistics.md) lightly, but the tail of [Chapter
3](03-limit-theorems.md) and the rare events of [Chapter
4](04-monte-carlo.md) are where the radar's `P_fa = 10⁻⁶` is honestly
computed. One dependence runs forward: [Chapter 4](04-monte-carlo.md)
tests its Box–Muller samples with the Kolmogorov–Smirnov distance and its
band, which [Chapter 5](05-order-statistics.md) derives; [Chapter
4](04-monte-carlo.md) uses only the result.

Some reading paths follow.

- **The core**: 1, 2, 3, 6, 7, 8, 9, the minimum every experimenter needs.
- **Radar detection**: 1, 2, 3, 4, 5, 8, then 12, from noise to a track.
- **Quantum measurement**: 1, 2, 6, 7, 8, 10, 12, from Born's rule to
  sequential tomography.
- **Estimation and signal processing**: 1, 2, 6, 7, 11, 12.
- **Computational statistics**: 3, 4, 5, 9, 10, on simulation, resampling
  and Markov-chain Monte Carlo.
- **Bayesian inference**: 1, 2, 6, 7, 10, 12.

A fourteen-week semester can take one chapter a week and leave two weeks
for a project, such as taking one of the running data sets from its
distribution to an estimate, an interval and a decision with `statkit.py`.

## What you need to know beforehand

The book assumes the first two years of a physics or electrical
engineering degree, and no statistics.

- **Calculus**, including multivariable: polar coordinates and the
  Jacobian of a change of variables, which turns I/Q noise into an
  envelope and a phase in [Chapter 1](01-probability-born-rule.md); Taylor
  expansion, for the delta method and every asymptotic argument; the gamma
  function.
- **Linear algebra**: inverses, eigenvalues, covariance matrices,
  projections and quadratic forms, for the Fisher matrices of [Chapter
  6](06-maximum-likelihood.md) and [Chapter 7](07-cramer-rao.md), the
  least squares of [Chapter 11](11-least-squares-spectra.md) and the
  Kalman filter of [Chapter 12](12-kalman-sequential.md).
- **Complex numbers**: `e^{iθ} = cos θ + i sin θ`, modulus and phase. A
  radar sample is a complex number, and a qubit's amplitudes are too.
- **Fourier transforms** at the level of a signals course: the transform
  and its inverse, Parseval's theorem, the discrete transform and the FFT.
  The delay and Doppler bounds of [Chapter 7](07-cramer-rao.md) and the
  spectra of [Chapter 11](11-least-squares-spectra.md) are built from
  them.
- **Python with NumPy**: functions, classes, arrays and vectorized
  arithmetic. SciPy is introduced where it is first used.

From physics, the book uses what its two sister books teach, and it
recalls each piece where it first needs it. From quantum mechanics: the
Bloch sphere and measurement along an arbitrary axis (the quantum
mechanics book, §8.3.2), sequential Stern–Gerlach measurements (§8.3.3),
Rabi oscillations (§7.4.1), coherent states (§5.3), photons (§1.2), the
uncertainty relation (§3.3.2), density matrices (§12.3.3) and the CHSH
inequality (§12.4.2). From radar: the Rayleigh envelope of complex noise
(the radar engineering book, §4.2.1), the Neyman–Pearson threshold and the
Marcum `Q` function (§4.3.2), noncoherent integration (§4.4.2), the
Swerling models (§3.4), the matched filter (§5.1), the Doppler filter bank
and its leakage (§8.3.1 and §8.3.2), cell-averaging and order-statistic
CFAR (§9.2.2 and §9.3.3), heavy-tailed clutter (§9.4.2), and the Kalman
filter of a tracker (§11.2). A reader who has not met these can still
follow: every formula the book borrows is stated where it is used.

The numerical methods underneath are in the computational-physics book:
floating point in §1.1 and cancellation and conditioning in §1.2 (why a
binomial mass function is computed with `log1p`, and why a survival
function is never `1 − cdf` at `10⁻⁶`), conditioning in §2.2 (why least
squares is solved by QR, not the normal equations), relative entropy and
large deviations in §9.2.2, detailed balance in §10.2.1, and the error
bars of correlated Monte Carlo data in §10.4.1. The quantum field dynamics
book treats the same autocorrelation and binning for lattice simulations
in §12.3.2, with the same convention for `τ_int`. The FFT, windows and
leakage at audio rates are in the python-audio course, Chapter 8.

The book develops the rest, from the Bessel functions of the Rice density
to the Edgeworth expansion and the Riccati equation, each where it is
first needed.

## How the book is organised

Each chapter opens with a few paragraphs on the problem and where it sits
in the book. It has three or four **sub chapters**, numbered `N.k`; each
has two or three **sections**, numbered `N.k.m`, ending with
**exercises**; and each section has a few unnumbered **topics**, every one
with at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. Each
shows the output of the chapter's program in a shaded block that starts
with a line such as `--- Example 8.3: title`, a verbatim copy of what the
program prints. Exercises, numbered **Exercise N.j.**, mix derivations,
computations with the module (how many shots measure `p_y` to ±0.01 with
95 % confidence?), predictions and conceptual questions (why can an
unbiased estimator return an impossible state?). Every exercise has an
answer or a hint, printed in full in the PDF, and numerical answers are
checked like the examples.

Each chapter ends with **Further reading**. Works are cited by author and
year, such as Neyman and Pearson (1933), and the lists are merged into one
**Bibliography** at the end of the book, after **Appendix A, Running the
course**, and **Appendix B, Code reference**, which documents every
function and class of `statkit.py`.

## How to use the code

The book teaches through the course's own code, in Python with NumPy and
SciPy. It is deterministic: every random number comes from a seeded
generator.

### The module `statkit.py`

All of the course's code is one module, `statkit.py`. It opens with four
abstract base classes that every chapter shares:

| Class | Interface | Used for |
|---|---|---|
| `Distribution` | `pdf`, `logpdf`, `cdf`, `sf`, `sample(rng, n)`, `mean`, `var` | noise and target laws, Born-rule outcomes, sampling distributions |
| `Estimator` | `fit(data)`, `fisher(theta, n)` | moments, maximum likelihood, posterior means |
| `Test` | `statistic(data)`, `threshold(p_fa)`, `decide(data, p_fa)` | Neyman–Pearson detectors, CFAR, Bell tests, sequential tests |
| `IntervalMethod` | `interval(data, level)` | Wald, Wilson, Clopper–Pearson, profile likelihood, bootstrap, credible intervals |

One block of functions and classes per chapter follows, from
`born_probability` and `Rayleigh` in [Chapter
1](01-probability-born-rule.md) to `KalmanFilter1D` and `SPRT` in [Chapter
12](12-kalman-sequential.md). Each concrete law, estimator, test and
interval is a subclass, defined once and reused by every chapter that
needs it, so a coverage calculation written for one `IntervalMethod` works
for all of them. The `Test` interface and the radar's optimal detector
show the style (docstrings omitted):

```python
class Test(ABC):
    @abstractmethod
    def statistic(self, data) -> float: ...

    @abstractmethod
    def threshold(self, p_fa: float) -> float: ...

    def decide(self, data, p_fa: float) -> bool:
        return bool(self.statistic(data) > self.threshold(p_fa))


class SquareLawDetector(Test):
    def __init__(self, noise=1.0):
        self.noise = noise

    def statistic(self, data):
        return np.abs(data) ** 2

    def threshold(self, p_fa):
        return -self.noise * math.log(p_fa)
```

A test is three things: a statistic computed from the data, a threshold
chosen for a false-alarm probability, and a decision that compares them.
The square-law detector of [Chapter 8](08-detection.md) thresholds the
power `|z|²` at `−ln P_fa` times the known noise power, 13.8155 for `10⁻⁶`
and unit noise. The cell-averaging CFAR, which does not know the noise
power, divides the cell under test by the mean of its reference cells and
thresholds the ratio at `α = N(P_fa^{−1/N} − 1)`, 21.94 for 16 cells.
`decide` takes one data set at a time, one cell or one CFAR window; the
sequential test of [Chapter 12](12-kalman-sequential.md) overrides it with
its sequential rule.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-probability-born-rule.ipynb` to `ch12-kalman-sequential.ipynb`,
which draws the figures this book can only describe in words: tails on
logarithmic axes, coverage sawtooths, likelihood landscapes, posterior
histograms, tracks. Each imports `statkit.py` from its parent directory.
From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all 12 notebooks into out/
```

or `jupyter lab notebooks/` to work interactively.

### The theory checks and the chapter programs

The course's theory companion quotes several hundred numbers, and one
program, `theory_examples.py`, computes and checks all of them through
`statkit.py` in about ten seconds (`make theory`). It ends with its
scorecard:

```text
=============================================
 theory scorecard: 575 / 575 checks passed
=============================================
```

Each chapter of this book has its own program, `book/examples/chNN.py`,
which computes every worked example of the chapter and checks every number
the chapter states, exercise answers included. The programs start the same
way:

```python
import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import statkit
```

`example("8.3", "…")` prints the example's header line; the program then
prints the numbers the example quotes and asserts each one, with
`CHECK(condition, message)` for a fact and
`CHECK_CLOSE(got, want, tol, message)` for a number (an absolute tolerance
when the expected value is at most one, a relative one above). A failure
goes to standard error, so it never disturbs the quoted output, and makes
the program exit nonzero. The value checked against is always
**independent** of the computation: a closed form derived in the text, a
second method, an exact sum or a known constant, never the same function
called twice, and a Monte Carlo estimate is accepted within a stated
number of its standard errors. To run the programs and check the book:

```bash
make book-check          # every chapter
make book-check CH=8     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure. **The
principle:** *every number in this book comes from a program that asserts
it.* If the module changes and a number moves, the build fails before the
text can go out of date. The numbers were produced on x86-64 Linux with
Python 3.13, NumPy 2 and SciPy 1.15 or later, and are printed to at most
about eight significant digits, so that they do not depend on the
linear-algebra library underneath.

## Why every number is checked

A wrong calculation rarely announces itself. A variance used where a
standard deviation was meant, a one-sided quantile used for a two-sided
interval, or a missing Jacobian still prints plausible numbers. And a
simulated number is random, so a result that disagrees with theory may be
a bug or bad luck, and one that agrees may be right or a bug that happens
to sit inside the error bar. The book practises three habits against both.

**Check against something independent.** The Marcum `Q` function is
checked against a quadrature of the Rice density; the OS-CFAR multiplier
comes from Rényi's product formula and again from integrating the
order-statistic density; the Kalman filter after 100 scans is checked
against conditioning the whole joint Gaussian at once; the coverage of an
interval method is an exact sum over the binomial law. Where a Monte Carlo
result is compared with a closed form, the tolerance is a *derived*
standard error, from the fourth moment for a sample variance, from the
delta method for a ratio, from `τ_int` for a Markov chain, so that a
simulation cannot vouch for itself.

**Expect the occasional outlier, and do not hide it.** Among hundreds of
checks a few land near the edge by chance. The course records one: a
coefficient variance in [Chapter 11](11-least-squares-spectra.md) sits 3.2
standard errors above a formula that is exact for a linear model, while
other seeds scatter around zero. The remedy is to know that the formula is
exact, to set the tolerance for the number of checks made, and never to
change the seed until the number looks better.

**Explain every discrepancy.** Albersheim's formula gives 13.115 dB where
the Marcum `Q` function gives 13.183 dB ([Chapter 8](08-detection.md)),
because it is a fit, stated to 0.2 dB. The maximum-likelihood estimate of
a Rayleigh scale has a variance just below the Cramér–Rao bound at
`n = 100` ([Chapter 6](06-maximum-likelihood.md)), which is allowed
because it is slightly biased. Each such explanation is tested by a number
rather than accepted because it sounds right.

## Notation and conventions

### Probability notation

`P(A)` is the probability of an event, `P(A | B)` a conditional
probability, and `E X` and `Var X` the expectation and variance of a
random variable `X`. Random variables are capitals and their values lower
case, and estimates wear a hat (`θ̂`, `p̂`). A density is `p(x)` or
`f(x)`, a distribution function `F(x) = P(X ≤ x)`, and the survival
function `P(X > x)` is `sf` in code, as in SciPy. `X ~ Exp(1)` reads "`X`
is distributed as a unit exponential", `x̄` is a sample mean and `s²` the
sample variance with divisor `n − 1`. Logarithms are natural (`ln`) unless
written `log₁₀`, and log-likelihoods are in nats.

| Notation | Law | Parameters |
|---|---|---|
| `N(μ, σ²)` | Gaussian | mean and **variance** |
| `Exp(1)`, `Exponential(m)` | exponential | mean `m` |
| `Bin(n, p)`, `Poisson(λ)` | binomial, Poisson | trials and probability; mean |
| `χ²_k`, `χ²(k, λ)` | chi-square | degrees of freedom; noncentrality `λ` |
| `Gamma(k, s)` | gamma | shape and **scale** in `statkit.Gamma`; shape and **rate** in a Bayesian update |
| `Beta(a, b)` | beta | two shapes |
| `Φ`, `φ` | standard normal distribution function and density | |

The gamma law needs care, because the book uses both conventions. A sum of
`N` unit exponential powers is gamma with shape `N` and scale 1, and
`statkit.Gamma` takes a scale. The conjugate prior of a Poisson mean is
`Gamma(α, β)` with shape `α` and rate `β`, mean `α/β`, and
`statkit.gamma_poisson_update` returns (shape, rate). The text says which
it means wherever a gamma law appears.

Quantiles carry the probability to their left: `z₀.₉₇₅ = 1.959964`, and
`χ²₁(0.95) = 3.841` is the 95 % point of χ² with one degree of freedom.
**Interval levels are two-sided coverages**: a 95 % interval contains the
parameter with probability 0.95 and may miss it on either side, and an
equal-tailed one leaves 2.5 % on each side. A one-sided limit is always
called one-sided, as the "rule of three" upper limit `3/n` is.

### Radar conventions

**Noise has unit total power.** Receiver noise is circular complex
Gaussian, `z = I + iQ` with independent quadratures `I, Q ~ N(0, σ²)` and
**`σ² = ½` per quadrature**, so `E|z|² = 1`, the envelope `|z|` is
Rayleigh with scale `1/√2` and the power `|z|²` is `Exponential(1)`. The
symbol `σ²` always means the variance of *one quadrature*; the module's
`complex_noise(rng, n, power)` takes the total. A threshold quoted in
units of `σ`, such as the `5.2565σ` for `10⁻⁶` of the radar engineering
book, §4.3.2, is the envelope threshold `√(ln 10⁶) = 3.716922` divided by
`σ = 1/√2`.

**SNRs are linear power ratios unless named `_db`.** With unit noise
power, a phasor of amplitude `A` has SNR `A²`. A decibel value is
`10 log₁₀` of a power ratio, so 13.18 dB is the linear SNR 20.81, and in
code every function whose name does not end in `_db` takes and returns
linear ratios. `P_fa` and `P_d` (`p_fa` and `p_d` in code) are **per
test**: per cell, per window or per dwell, as stated. A Swerling target is
specified by its **mean** SNR `S̄`, around which the per-scan SNR
fluctuates.

### Quantum conventions

A qubit is described by its **Bloch vector** `r`, a real 3-vector with
`|r| ≤ 1`; its density matrix is `ρ = (1 + r·σ)/2`, with `σ` the vector of
Pauli matrices, and a pure state has `|r| = 1` and polar angles `(θ, φ)`.
A **shot** is one preparation and one measurement along a unit vector `n`,
with outcome `+1` ("up") or `−1` ("down"), and Born's rule gives

    P(up along n) = (1 + r·n)/2.

For the running qubit a `z` shot is up with probability
`cos²(θ/2) = 0.75`. Repeated preparations give independent shots, so the
up-count of `N` shots is binomial.

### Estimation and simulation conventions

The **Fisher information** `I(θ)` is always *per observation*, and `n`
independent observations carry `I_n(θ) = n I(θ)`. The **integrated
autocorrelation time** of a correlated sequence is

    τ_int = ½ + Σ_{t≥1} ρ(t),

with `ρ(t)` the autocorrelation at lag `t`, so that independent draws have
`τ_int = ½` and the effective sample size is `ESS = N/(2τ_int)`. This is
also the convention of the quantum field dynamics book; some texts call
`1 + 2Σρ(t) = 2τ_int` the autocorrelation time, and their values are twice
the book's. A standard error (s.e.) is the standard deviation of an
estimator, and "within 3 s.e." is the usual tolerance of a Monte Carlo
check.

### Symbols with several meanings

Statistics, radar and quantum mechanics each have their traditions, and
the book follows standard usage in each, so some letters carry several
meanings, kept apart by context.

| Symbol | Meanings (chapters) |
|---|---|
| `I` | in-phase noise (1, 4); photon or clutter intensity (2, 6); Fisher information (6 on); the Chernoff rate `I(a)` (3); the periodogram `I(f)` (11) |
| `Q` | quadrature noise (1, 3, 4); the Gaussian tail `1 − Φ` (3, 5, 8); the Marcum function `Q₁` (2, 8); the regularized incomplete gamma function (2, 3); Mandel's `Q` (2); the process-noise covariance (12) |
| `ρ` | a density matrix (1, 6); an autocorrelation (4, 10, 11); the third absolute moment of Berry–Esseen (3) |
| `α`, `β` | test error rates (8, 12); the CFAR multiplier `α` (5, 8); prior shape and rate (10); tracking gains (12); the rms bandwidth `β` (7); regression coefficients `β` (11) |
| `ν` | the Rice amplitude (2); the K-clutter shape (6); repetitions (7); the Kalman innovation (12) |
| `S` | a sum `S_N` (3, 12); the CHSH combination (8); a spectrum (11); the innovation covariance (12) |

### Code conventions

The excerpts in the book are short, real extracts of `statkit.py` or of a
chapter program, never pseudocode.

- **Arguments are linear unless named `_db`**, levels are two-sided
  coverages, and angles are in radians.
- **Randomness is seeded.** Every random function takes an `rng`, a
  `np.random.Generator` from `np.random.default_rng(seed)`, and its
  docstring states the order in which it draws, so a rerun gives the same
  numbers. The course's seeds number from `100k + 1` in Chapter `k` (101
  for the first qubit shots, 1201 for the aircraft), and the book keeps
  them where it reproduces the course's data sets.
- **Survival functions keep their digits.** Every law that matters at
  `10⁻⁶` computes `sf` directly, not as `1 − cdf`, which would lose most
  of its significant digits there.

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain
text, as in Example 8.3. The literature is cited by author and year and
collected in the Bibliography. Sister books and courses are cited in plain
text: the quantum mechanics, radar engineering, computational-physics and
quantum field dynamics books by section, as in "the radar engineering
book, §9.3.3", and the python-audio course, which has no book, by chapter.

The book starts where every measurement starts: with an outcome that could
have been otherwise, and the question of how likely it was.

## Further reading

- A. N. Kolmogorov, *Grundbegriffe der Wahrscheinlichkeitsrechnung*,
  Springer, 1933. English translation: *Foundations of the Theory of
  Probability*, 2nd ed., Chelsea, 1956.
- J. Neyman and E. S. Pearson, *On the problem of the most efficient tests
  of statistical hypotheses*, Philosophical Transactions of the Royal
  Society A, 1933.
- W. Feller, *An Introduction to Probability Theory and Its Applications*,
  Vol. I, 3rd ed., Wiley, 1968.
- G. Casella and R. L. Berger, *Statistical Inference*, 2nd ed., Duxbury,
  2002.
- L. Wasserman, *All of Statistics*, Springer, 2004.
- S. M. Kay, *Fundamentals of Statistical Signal Processing, Volume I:
  Estimation Theory*, Prentice Hall, 1993.
- S. M. Kay, *Fundamentals of Statistical Signal Processing, Volume II:
  Detection Theory*, Prentice Hall, 1998.
- H. L. Van Trees, *Detection, Estimation, and Modulation Theory, Part I*,
  Wiley, 1968.
- C. W. Helstrom, *Quantum Detection and Estimation Theory*, Academic
  Press, 1976.
- A. Gelman, J. B. Carlin, H. S. Stern, D. B. Dunson, A. Vehtari and D. B.
  Rubin, *Bayesian Data Analysis*, 3rd ed., CRC Press, 2013.
