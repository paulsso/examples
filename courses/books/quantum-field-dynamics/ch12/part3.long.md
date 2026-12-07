
## 12.3 Monte Carlo and Honest Error Bars

A four-dimensional lattice of `16⁴` sites with an SU(3) matrix on each of its four links per site is an integral over more than two million real variables. No quadrature rule reaches it, and the only general method is importance sampling by a Markov chain. This sub chapter builds the chain for link variables, explains how to estimate the error of its averages, and runs it on the exactly solvable theory of Section 12.2.

### 12.3.1 Metropolis for Link Variables

The computational-physics book proved, in its §10.2.1, that a Markov chain whose transition probabilities satisfy detailed balance with respect to `π(U) = e^{−S[U]}/Z` has `π` as its stationary distribution, and that the Metropolis rule satisfies detailed balance. Here we only need to adapt the rule to angles and to make it fast.

#### Importance Sampling of Link Angles

The expectation value `⟨O⟩ = ∫DU O e^{−S}/Z` is estimated by the average of `O` over configurations `U⁽¹⁾, U⁽²⁾, …` produced by a Markov chain whose stationary distribution is `e^{−S}/Z`. For a U(1) link the **Metropolis update** proposes a new angle `θ′ = θ + d` with `d` drawn uniformly from `[−s, s]`, computes the change `ΔS` of the action, and accepts with probability `min(1, e^{−ΔS})`; on rejection the link keeps its old angle, and the old configuration is counted again. The proposal is symmetric (`d` and `−d` are equally likely) and preserves the Haar measure `dθ` of the circle, so the ratio of forward and backward transition probabilities is `e^{−ΔS}`, which is detailed balance. For SU(N) the proposal multiplies the link by a random group element near the identity, drawn with `X` and `X⁻¹` equally likely, for the same reason.

The point that makes the method efficient is locality. A link appears in only `2(d − 1)` plaquettes, two in two dimensions. The change of the action when `θ_μ(x)` moves by `d` involves only those two:

    ΔS = −β [cos(θ_p + s_μ d) − cos θ_p + cos(θ_{p′} − s_μ d) − cos θ_{p′}],

where `p` is the plaquette at `x` and `p′` the one behind it in the other direction, and `s_μ = +1` for the 1-links and `−1` for the 2-links (from the signs in the definition of `θ_p`). In the literature the product of the other three links of a plaquette is called a **staple**, after its shape, and the update of a link needs only the sum of its staples. `qfd.u1_metropolis` computes exactly this:

```python
sign, back_axis = (1.0, -1) if mu == 0 else (-1.0, -2)
for parity in (0, 1):
    sel = (rows == parity)[None, :] if mu == 0 else (rows == parity)[:, None]
    p = u1_plaquette_angles(theta)
    p_back = np.roll(p, 1, axis=back_axis)
    d = rng.uniform(-step, step, (nb, L, L))
    ds = -beta * (np.cos(p + sign * d) - np.cos(p)
                  + np.cos(p_back - sign * d) - np.cos(p_back))
    accept = sel & (rng.random((nb, L, L)) < np.exp(-np.maximum(ds, 0)))
    theta[:, mu] += np.where(accept, d, 0.0)
```

The comparison `rng.random() < exp(−max(ΔS, 0))` is the biased coin of the Metropolis rule: always accept downhill, accept uphill with probability `e^{−ΔS}`.

**Example 12.12** (the action change of one link). For a random 8×8 field at `β = 2`, three links are moved, and the two-plaquette formula is compared with the difference of the full Wilson actions before and after:

{{12.12}}

They agree to all printed digits. The local formula costs two cosines instead of 128, a saving that grows with the lattice and makes a sweep cost proportional to the number of links.

#### Updating Many Links at Once

A **sweep** gives every link one update attempt; times in a simulation are counted in sweeps. Updating the links one after another in a Python loop would be slow. But two links that share no plaquette can be updated simultaneously: the change of one does not enter the acceptance of the other, so doing them together is the same as doing them in sequence. In two dimensions the links fall into four such classes, the **sublattices**: 1-links on even rows, 1-links on odd rows, 2-links on even columns, 2-links on odd columns. The module updates one sublattice at a time with whole-array operations, which is why it runs on `numpy` at a few thousand sweeps per second, with three independent chains (one per `β`) side by side in a leading batch axis. For the Ising model the corresponding construction is the **checkerboard**: colour the sites like a chessboard, and the black sites, whose neighbours are all white, can be flipped together.

**Example 12.13** (four sublattices that share no plaquette). The program counts, for each sublattice of the 8×8 torus, how many times each plaquette is touched:

{{12.13}}

Each sublattice of 32 links touches each of the 64 plaquettes exactly once, so its updates are independent of each other. On an odd lattice the parity classes wrap around and two links of the same class meet in a plaquette: the module requires `L` even. Each sublattice update satisfies detailed balance on its own, and the sweep is their product, which keeps `e^{−S}` stationary but is not itself reversible, as for the sequential sweep of the computational-physics book's §10.2.2.

#### The Proposal Step and the Acceptance Rate

The step `s` is a free parameter. Tiny steps are almost always accepted but move the link very little; large steps move it far when accepted but are mostly rejected. The **acceptance rate** measures where a simulation sits between the two failures, and in two-dimensional U(1) it can even be predicted, because the two plaquettes of a link are (up to the exponentially small finite-volume effects of Section 12.2.2) independent, each with density `e^{β cos θ}/(2πI₀)`. The predicted acceptance is the average of `min(1, e^{−ΔS})` over the two plaquette angles and the proposal, a three-dimensional integral that the program evaluates on a grid.

**Example 12.14** (predicting the acceptance rate). Prediction against the measured acceptance of the seeded 3000-sweep run, all at the module's default step `s = 1.5`:

{{12.14}}

They agree to better than `10⁻³`. The acceptance falls with `β`, because at large `β` the plaquettes sit near the bottom of their wells and almost any move of size 1.5 climbs uphill. A common rule of thumb aims at acceptances between 0.3 and 0.7; for the long runs of a production code one tunes `s` per `β` by measuring the autocorrelation time of the next section, not the acceptance, because the autocorrelation time is what costs computer time. The exact prediction is a luxury of the solvable model, and a powerful test: a sign error in `ΔS` would change the acceptance at once.

#### Exercises

**Exercise 12.13.** Show that the Metropolis update with a uniform proposal `d ∈ [−s, s]` satisfies detailed balance with respect to `e^{−S}dθ` on the circle, even when `s > π` so that `θ + d` wraps around.

<details><summary>Answer</summary>

The proposal density from `θ` to `θ′` is `g(θ′ − θ)`, with `g` the uniform density on `[−s, s]` wrapped onto the circle: `g(x) = Σ_k u(x + 2πk)`. Since `u(x) = u(−x)`, `g(θ′ − θ) = g(θ − θ′)`: the proposal is symmetric, wrapping included. The acceptance ratio `min(1, e^{−ΔS})/min(1, e^{+ΔS}) = e^{−ΔS} = π(θ′)/π(θ)`, so `π(θ)g(θ′ − θ)a(θ → θ′) = π(θ′)g(θ − θ′)a(θ′ → θ)`.

</details>

**Exercise 12.14.** Why do the four sublattices of Example 12.13 need `L` even, and what is the smallest number of independent classes on a three-dimensional lattice?

<details><summary>Answer</summary>

A 1-link at `(x, y)` shares a plaquette with the 1-links at `(x, y ± 1)`. Colouring rows by parity separates neighbours only if the colouring is consistent around the cycle of length `L`, which needs `L` even; for `L = 7` rows 6 and 0 are both "even" and adjacent, as the program shows. In three dimensions a μ-link shares plaquettes with μ-links displaced in either of the two other directions, so colouring the transverse plane like a checkerboard works: two classes per direction, six in all.

</details>

**Exercise 12.15.** Predict the acceptance at `β = 2` for steps `s = 0.5` and `s = π`. Which would you choose?

<details><summary>Answer</summary>

The program's integral gives 0.8326 for `s = 0.5` and 0.3249 for `s = π`, and a short run at `s = 0.5` confirms the first. Neither number decides the choice: a small step is accepted often but moves little, a large step moves far but rarely. The right criterion is the autocorrelation time per unit of computer time, which is usually smallest at intermediate acceptance; the notebook's "Try this" cell lets you measure it.

</details>

### 12.3.2 Autocorrelation and Binning

A Markov chain remembers. Each configuration is made from the last, so successive measurements are correlated, and `N` sweeps contain fewer than `N` independent pieces of information. The computational-physics book derived the consequences in its §10.4.1; here we state them in the form the course's functions use, and test the functions where the answer is known.

#### The Integrated Autocorrelation Time

For a stationary series `A_t` with variance `σ²` and autocorrelation function `ρ(t) = ⟨(A_s − ⟨A⟩)(A_{s+t} − ⟨A⟩)⟩/σ²`, the variance of the mean of `N` successive values is

    Var(Ā) ≈ (σ²/N) · 2τ_int,    τ_int = ½ + Σ_{t≥1} ρ(t),

so the true error of the mean is `σ√(2τ_int/N)`, not the naive `σ/√N`. The **integrated autocorrelation time** `τ_int` counts, in sweeps, how long the chain takes to produce an effectively new measurement: the series is worth `N/(2τ_int)` independent samples. Asking the same witness twice in a minute does not double the evidence.

Estimating `τ_int` from data has a trap. The estimated `ρ(t)` has noise of order `1/√N` at every `t`, and at large `t`, where the true `ρ` has decayed, the sum adds up noise and nothing else. Summing to the end of the series gives an estimate whose variance does not shrink with `N`. The cure is to sum only up to a **window** `W`, accepting a small bias (the neglected tail) to remove most of the noise. Madras and Sokal (1988) proposed choosing `W` self-consistently as the smallest window with `W ≥ c·τ_int(W)`; with `c ≈ 4`–`10` the bias is a few times `e^{−c}` for an exponential decay, and the statistical error of the estimate is about `τ_int √(2(2W + 1)/N)`. `qfd.integrated_autocorrelation_time(series, window=6.0)` does this, with `ρ(t)` from a fast Fourier transform:

```python
tau = 0.5
for t in range(1, n):
    tau += rho[t]
    if t >= window * tau:
        break
```

For a `(chains, n)` input it averages `ρ(t)` over the chains first, which treats independent chains as independent.

The process `x_{t+1} = φx_t + ξ_t`, with Gaussian noise `ξ` (an **AR(1)** process), is the standard test, because its autocorrelation is `ρ(t) = φ^t` exactly, so `τ_int = ½ + φ/(1 − φ) = (1 + φ)/(2(1 − φ))`.

**Example 12.15** (`τ_int` of an AR(1) series and the window). With `φ = 0.8`, `τ_int = 4.5`. The program sums the measured `ρ(t)` over fixed windows `W`, next to the exactly truncated sum, and then applies the automatic window:

{{12.15}}

Small windows are biased low, by exactly the neglected tail `φ^{W+1}/(1 − φ)`. Large windows are unbiased but noisy: at `W = 1000` the estimate has drifted to 2.93, because a thousand noisy terms of size `1/√N ≈ 0.003` each have been added. The automatic window stops at `W = 27 ≥ 6 × 4.41`, where the bias is `0.8²⁸/0.2 = 0.010` and the statistical error `4.5 √(110/10⁵) ≈ 0.15`; the estimate 4.41 lies within that error of 4.5. A window is a compromise like the aperture of a camera: open it too far and the picture is washed out by stray light, close it too far and it is too dark.

#### Binning

**Binning** (or **blocking**) estimates the true error without computing `ρ` at all (Flyvbjerg and Petersen 1989). Average the series in blocks of `b = 2^k` successive values and compute the naive error of the block means, `σ_b/√(N/b)`. For `b = 1` it is the naive error. As `b` grows the block means absorb the correlations inside each block, and once `b ≫ τ_int` they are independent: the block error then stops changing and equals the true error. Quantitatively,

    error_b² = (σ²/N) [1 + 2 Σ_{t=1}^{b−1} (1 − t/b) ρ(t)],

which rises with `b` toward `(σ²/N)·2τ_int`: a **plateau** whose height, divided by the naive error, is `√(2τ_int)`. The block error is the error of an average of block means, a population that gets smaller as `b` grows; with fewer blocks the estimate of the plateau becomes noisier, about `1/√(2N/b)` relative. `qfd.binning_errors(series)` returns the error for `b = 1, 2, 4, …`, stopping while at least 64 blocks remain, and never lets a block straddle two chains:

```python
for _ in range(levels):
    errs.append(np.std(x, ddof=1) / np.sqrt(x.size))
    m = x.shape[1] // 2 * 2
    x = 0.5 * (x[:, :m:2] + x[:, 1:m:2])
```

Each pass averages neighbouring pairs, so the block length doubles. The method is a coarse-graining of time, the one-dimensional cousin of Wilson's renormalization-group blocking of Chapter 6: average away the short scales until what remains is uncorrelated.

**Example 12.16** (binning an AR(1) series). The same series, with its exact error `σ√(2τ_int/N)`, where `σ² = 1/(1 − φ²)` for unit noise:

{{12.16}}

The error rises until the blocks are several times `τ_int` long and levels off near the exact 0.0158; from `b = 64` on the estimates scatter between 0.0146 and 0.0155, the noise of an error estimated from fewer and fewer blocks (97 at `b = 1024`, an uncertainty of 7%). The plateau-to-naive ratio, 2.79 with the last level, against `√(2τ_int) = 3`, shows the usual slight underestimate of a finite run: honest error bars are themselves uncertain at the 10% level, and a statement like "2.3σ" should not be read to two digits.

#### The Ising Model at the Critical Point as a Test Bench

Before trusting the error analysis on a gauge theory we test it on a model with known answers, the two-dimensional Ising model at Onsager's critical temperature `T_c = 2/ln(1 + √2) = 2.269185`, on a 4×4 torus whose `2¹⁶ = 65536` states can be summed exactly. The computational-physics book did the same at `T = 2.5` with sequential sweeps; here the sampler is the checkerboard Metropolis of `qfd.ising_metropolis`, with 16 chains side by side, and the observable is the energy at the critical point, where correlations are strongest.

**Example 12.17** (the 4x4 Ising model at `T_c`, exactly). `qfd.ising_exact_enumeration` sums all states; the program checks the energy and specific heat against the 16×16 **row-to-row transfer matrix** `T`, with `Z = Tr T⁴` (the construction of Chapter 2 and of the advanced quantum mechanics book, §8.3.2, with a row of four spins as the "time slice"), differentiating `ln Z` numerically:

{{12.17}}

The two methods agree to `10⁻⁶`, the accuracy of the finite-difference second derivative used for `C`.

**Example 12.18** (Metropolis and binning for the 4x4 Ising model). Sixteen chains of 2000 sweeps after 200 of thermalization, seed 3:

{{12.18}}

The Monte Carlo energy lies 0.04 binned errors from the exact value. The binned error rises from 0.00280 to a plateau near 0.0042, and the ratio 1.512 matches `√(2τ_int) = 1.550` within 3%: the two independent estimates of the true error, one from `ρ(t)` and one from blocks, agree. With `τ_int = 1.2` sweeps the Ising energy decorrelates quickly on so small a lattice; the computational-physics book's §10.4.2 showed how the time grows like `L^z`, `z ≈ 2`, on larger ones.

#### Exercises

**Exercise 12.16.** Derive `τ_int = (1 + φ)/(2(1 − φ))` for the AR(1) process, and show that the error of the mean is `√(2τ_int)` times the naive one.

<details><summary>Answer</summary>

Multiplying `x_{t+1} = φx_t + ξ_t` by `x_s` (`s ≤ t`) and averaging, `⟨x_{t+1}x_s⟩ = φ⟨x_t x_s⟩`, so `ρ(t) = φ^t`. Then `τ_int = ½ + Σ_{t≥1} φ^t = ½ + φ/(1 − φ) = (1 + φ)/(2(1 − φ))`. For the mean, `Var(x̄) = (σ²/N)[1 + 2Σ_{t=1}^{N−1}(1 − t/N)ρ(t)] → (σ²/N) 2τ_int` for `N ≫ τ_int`, so the error is `σ√(2τ_int/N) = √(2τ_int) × σ/√N`. For `φ = 0.8`, `√(2 × 4.5) = 3`.

</details>

**Exercise 12.17.** How many samples does the 4×4 Ising energy at `T_c` need for an error of `10⁻⁴`?

<details><summary>Answer</summary>

The standard deviation of one sample of `E/N` is `σ = 0.5012` (the naive error times `√32000`). With `τ_int = 1.2`, `N = 2τ_int σ²/ε² = 6.0×10⁷` samples, about `3.8×10⁶` sweeps of the 16 chains. The error falls only like `1/√N`: one more digit costs a hundred times more computer time.

</details>

**Exercise 12.18.** Why does `qfd.binning_errors` stop while 64 or more blocks remain, rather than going on to a single block?

<details><summary>Answer</summary>

The error estimated from `n_b` block means has a relative uncertainty of about `1/√(2(n_b − 1))`. With 64 blocks that is about 9%; with 4 blocks it would be 41%, and with one block the standard deviation is undefined. The last levels trade bias for noise exactly as the window of `τ_int` does, and a plateau must be judged over several levels, not read from the last one.

</details>

### 12.3.3 Compact U(1) by Monte Carlo

Everything is now in place to simulate the gauge theory and compare with the exact answers. The run is the course's worked example: an 8×8 torus, three couplings side by side, 3000 sweeps after 200 of thermalization from the cold start `θ = 0`, seed 7.

#### The Simulation against the Exact Plaquette

**Example 12.19** (compact U(1) on an 8x8 torus). The plaquette, averaged over the 64 plaquettes after each sweep and then over the run, with its binned error, against the exact torus value from the character expansion and the infinite-volume `I₁/I₀`:

{{12.19}}

All three agree with the exact values. At `β = 1` and 2 the Monte Carlo is a tenth of an error bar away; at `β = 4` it is 1.3 error bars away, an unremarkable fluctuation for one of three independent runs. The exact torus value and the infinite-volume one differ by `7×10⁻⁶` at `β = 4`, a hundred times less than the statistical error: on this lattice, finite volume is invisible in the plaquette.

#### Reading the Error Bars

**Example 12.20** (reading the error bars). The same runs, with the naive error, the plateau of the binning, the ratio of the two, `τ_int` of the plaquette and the deviation in units of the binned error:

{{12.20}}

The binned errors exceed the naive ones by 1.5 to 1.8, and the ratios follow `√(2τ_int)` within about 10%. At `β = 4` the blocks of the last line are still rising slowly at the last level, 0.00075 to 0.00079: the plateau is not quite reached in 3000 sweeps, and the true error is slightly larger than quoted, which makes the 1.27 deviation even less remarkable. The plaquette autocorrelation time grows from 1.1 to 1.7 sweeps between `β = 1` and 4, while the acceptance falls from 0.73 to 0.39: at weak coupling the chain moves less per sweep.

An error bar without its autocorrelation time is not an error bar. Had we quoted the naive errors, the `β = 4` result would be 2.2 "standard errors" from the exact value and would invite a hunt for a bug that does not exist.

#### The Exact Distribution of the Topological Charge

The plaquette is a local observable, and local observables decorrelate fast. The topological charge `Q` is global: it can change only when the field as a whole is rearranged. To test whether the simulation samples it correctly we need its exact distribution, which the gauge-fixed picture also provides.

On the torus, the principal-value plaquette angles `θ_p ∈ (−π, π]` are independent with density `∝ e^{β cos θ_p}`, except for the constraint that their sum is `2π` times an integer, and that integer is `Q`. So

    P(Q) ∝ ∫ Π_p dθ_p e^{β Σ_p cos θ_p} δ(Σ_p θ_p − 2πQ) ∝ ∫ dk e^{2πikQ} F(k)^V,

with `F(k) = ∫_{−π}^{π} e^{β cos θ − ikθ} dθ`, by the Fourier representation of the delta function. At integer `k`, `F(k) = 2πI_k(β)`, the character expansion again; at non-integer `k` the integral reaches the shape of the distribution inside each unit of charge. A second, independent route uses the characteristic function: differentiating `⟨e^{iφQ}⟩ = Σ_n F(n + φ/2π)^V / Σ_n F(n)^V` twice at `φ = 0` gives `⟨Q²⟩` as a sum of one-dimensional integrals. At large `β` both reduce to a Gaussian: `Q` is a sum of `V` nearly independent angles of variance `⟨θ²⟩ ≈ 1/β`, divided by `2π`, so `⟨Q²⟩ ≈ V/(4π²β)`, equivalently `P(Q) ∝ e^{−2π²βQ²/V}`, the Boltzmann factor of the smooth charge-`Q` field of Example 12.6.

**Example 12.21** (the exact distribution of the topological charge). For the 8×8 torus, by the Fourier integral and by the derivative series, with the Gaussian estimate for comparison:

{{12.21}}

The two exact methods agree to all printed digits. At `β = 4` the charge is 0 more than half the time and `|Q| ≥ 2` only 2% of the time; `⟨Q²⟩ = 0.482`, a **topological susceptibility** `χ_t = ⟨Q²⟩/V = 0.0075` per plaquette. The Gaussian estimate `V/(4π²β)` is 16% low at `β = 4` and much worse at `β = 1`, because the compact weight is wider than its Gaussian approximation (Exercise 12.20).

#### Topological Freezing

**Example 12.22** (topology in the short and the long run). The charge series of the 3000-sweep run, with the number of sweeps in which `Q` changed, its autocorrelation time, the plaquette's for comparison, and `⟨Q²⟩` against the exact value; then a separate run of 15000 sweeps at `β = 4`:

{{12.22}}

At `β = 1` the charge changes in most sweeps and its autocorrelation time is below one sweep. At `β = 4` it changed 53 times in 3000 sweeps, its autocorrelation time is 33 sweeps, twenty times the plaquette's, and the short run's `⟨Q²⟩ = 0.221` is less than half the exact 0.482: the run visited `Q = −2 … 1` but spent too long at `Q = 0`. The plaquette of the same run passed its test (Example 12.19). A simulation can be perfectly right about one observable and badly wrong about another, and nothing in the first warns about the second. The long run, with 286 changes of `Q`, gets `⟨Q²⟩ = 0.476 ± 0.042`, within 0.2 errors of the exact value; its autocorrelation time, 35 sweeps, also shows that the short run's estimate of 33 was itself uncertain.

The reason is geometric. `Q` can change only when some plaquette angle passes through `±π`, where its principal value jumps by `2π`; the Boltzmann weight of a plaquette at `θ = π` is `e^{−2β}` times the weight at `θ = 0`. From `β = 2` to `β = 4` that factor falls by `e^{−4} ≈ 1/55`, and the number of changes falls from 1416 to 53. A local algorithm must push a plaquette over this barrier, like a ball that must be shaken over a ridge to move from one valley to the next, and the ridge rises with `β`. In two dimensions the barrier is a single plaquette. In four-dimensional QCD the charge changes when an instanton shrinks to the size of the lattice spacing and falls through it, at a cost of roughly its action `8π²/g²`, which grows without bound as `g → 0` in the continuum limit. There the autocorrelation time of `Q` grows so fast toward the continuum that simulations at small lattice spacings can stay in one topological sector for their whole length, the problem of **topological freezing**. Remedies change the boundary conditions so that topology can flow in and out, or change the algorithm, but the first defence is the one used here: measure the autocorrelation of the slowest observable you can think of, not of the most convenient.

#### Exercises

**Exercise 12.19.** In Example 12.20 the ratio binned/naive is 1.47 at `β = 1` against `√(2τ_int) = 1.51`. Use the block formula of Section 12.3.2 to explain why the last binning level can stay slightly below the plateau even when `b ≫ τ_int`.

<details><summary>Answer</summary>

`error_b² = (σ²/N)[1 + 2Σ_{t<b}(1 − t/b)ρ(t)] = (σ²/N)[2τ_int − 2Σ_{t<b}(t/b)ρ(t) − 2Σ_{t≥b}ρ(t)]`. For `b = 32` and `τ ≈ 1`, the middle term is about `2τ²/b`, a few per cent of `2τ`, so the block error lies a per cent or two below the plateau. The larger part of the difference is statistical: with 93 blocks the error estimate itself has a relative uncertainty of about 7%.

</details>

**Exercise 12.20.** The Gaussian estimate `⟨Q²⟩ ≈ V/(4π²β)` gives 0.4053 at `β = 4`. Replace `1/β` by the exact `⟨θ_p²⟩` of the weight `e^{β cos θ}` and compare with the exact 0.4820.

<details><summary>Answer</summary>

The exact `⟨θ²⟩ = ∫θ²e^{4cos θ}dθ/∫e^{4cos θ}dθ = 0.2982`, larger than `1/β = 0.25` by the `1/(2β²)` of Exercise 12.8 and higher terms. Then `V⟨θ²⟩/(4π²) = 0.4835`, within 0.3% of the exact 0.4820. The small remaining difference is the non-Gaussian shape of `P(Q)` at integer `Q`: the sum of 64 angles is nearly Gaussian, but it is sampled only at multiples of `2π`.

</details>

**Exercise 12.21.** How many sweeps does a 5% measurement of `⟨Q²⟩` at `β = 4` need on the 8×8 torus?

<details><summary>Answer</summary>

From the long run, `Var(Q²) = 0.381` and `τ_int(Q²) = 34.9`, so `N = 2τ Var(Q²)/(0.05 × 0.482)² ≈ 4.6×10⁴` sweeps, fifteen times the course's run. The plaquette reaches 0.1% in 3000 sweeps; the topology needs fifteen times more for 5%.

</details>
</content>
</invoke>
