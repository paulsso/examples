
## 12.3 Monte Carlo and Honest Error Bars

A `16⁴` lattice of SU(3) links is an integral over more than two million real variables; only importance sampling by a Markov chain reaches it. This sub chapter builds the chain for links, estimates the errors of its averages, and runs it on the solvable theory of [§12.2](#122-two-dimensional-compact-u1-an-exact-solution).

### 12.3.1 Metropolis for Link Variables

The computational-physics book proved (its §10.2.1) that a chain obeying detailed balance with respect to `e^{−S}/Z` samples it, and that the Metropolis rule does. We adapt the rule to angles and make it fast.

#### Importance Sampling of Link Angles

`⟨O⟩ = ∫DU O e^{−S}/Z` is estimated by averaging `O` over the chain's configurations. The **Metropolis update** of a U(1) link proposes `θ′ = θ + d`, `d` uniform in `[−s, s]`, and accepts with probability `min(1, e^{−ΔS})`; a rejected proposal counts the old configuration again. The proposal is symmetric and preserves the Haar measure, so detailed balance holds; for SU(N) one multiplies by a random element near the identity, `X` and `X⁻¹` equally likely.

A link enters only `2(d − 1)` plaquettes, two in two dimensions, so

    ΔS = −β [cos(θ_p + s_μ d) − cos θ_p + cos(θ_{p′} − s_μ d) − cos θ_{p′}],

where `p` is the plaquette at `x`, `p′` the one behind it, and `s_μ = +1` for 1-links, `−1` for 2-links. (The product of the other three links of a plaquette is called a **staple**; a link update needs only its staples.) `qfd.u1_metropolis` computes exactly this:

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

The comparison is the Metropolis rule's biased coin: always downhill, uphill with probability `e^{−ΔS}`.

**Example 12.12** (the action change of one link). Three links of a random 8×8 field at `β = 2`, the two-plaquette formula against the full action difference:

{{12.12}}

Two cosines replace 128, and a sweep costs time proportional to the number of links.

#### Updating Many Links at Once

A **sweep** gives every link one update; times are counted in sweeps. Links that share no plaquette can be updated simultaneously, since neither enters the other's acceptance. In two dimensions they fall into four **sublattices**: 1-links on even and on odd rows, 2-links on even and on odd columns. The module updates a sublattice at a time with whole-array operations, three chains (one per `β`) side by side. For the Ising model the analogue is the **checkerboard**.

**Example 12.13** (four sublattices that share no plaquette). How often each sublattice touches each plaquette of the 8×8 torus:

{{12.13}}

Each sublattice touches every plaquette exactly once. On an odd lattice two links of a class meet in a plaquette, so the module requires `L` even. The sweep, a product of sublattice updates, keeps `e^{−S}` stationary without being reversible, like the sequential sweep of the computational-physics book's §10.2.2.

#### The Proposal Step and the Acceptance Rate

Tiny steps are accepted but move little; large ones are rejected. In two-dimensional U(1) the **acceptance rate** can be predicted: a link's two plaquettes are (up to exponentially small finite-volume effects) independent with density `e^{β cos θ}/(2πI₀)`, so the acceptance is a three-dimensional integral over the two angles and the proposal, which the program evaluates on a grid.

**Example 12.14** (predicting the acceptance rate). Prediction against the seeded 3000-sweep run at the default step `s = 1.5`:

{{12.14}}

They agree to better than `10⁻³`, a sharp test: a sign error in `ΔS` would show at once. Acceptance falls with `β` because plaquettes sit deep in their wells. In production the step is tuned by the autocorrelation time of the next section, which is what costs computer time, not by the acceptance.

#### Exercises

**Exercise 12.10.** Show that the Metropolis update with a uniform proposal `d ∈ [−s, s]` satisfies detailed balance with respect to `e^{−S}dθ` on the circle, even when `s > π` so that `θ + d` wraps around.

<details><summary>Answer</summary>

The proposal density from `θ` to `θ′` is `g(θ′ − θ)`, with `g` the uniform density on `[−s, s]` wrapped onto the circle: `g(x) = Σ_k u(x + 2πk)`. Since `u(x) = u(−x)`, `g(θ′ − θ) = g(θ − θ′)`: the proposal is symmetric, wrapping included. The acceptance ratio `min(1, e^{−ΔS})/min(1, e^{+ΔS}) = e^{−ΔS} = π(θ′)/π(θ)`, so `π(θ)g(θ′ − θ)a(θ → θ′) = π(θ′)g(θ − θ′)a(θ′ → θ)`.

</details>

**Exercise 12.11.** Predict the acceptance at `β = 2` for steps `s = 0.5` and `s = π`. Which would you choose?

<details><summary>Answer</summary>

The program's integral gives 0.8326 for `s = 0.5` and 0.3249 for `s = π`, and a short run at `s = 0.5` confirms the first. Neither number decides the choice: a small step is accepted often but moves little, a large step moves far but rarely. The right criterion is the autocorrelation time per unit of computer time, which is usually smallest at intermediate acceptance; the notebook's "Try this" cell lets you measure it.

</details>

### 12.3.2 Autocorrelation and Binning

Successive configurations are correlated, so `N` sweeps hold fewer than `N` independent measurements. The computational-physics book derived the consequences in its §10.4.1; here we state them as the course's functions use them, and test the functions.

#### The Integrated Autocorrelation Time

For a series with variance `σ²` and autocorrelation `ρ(t)`, the variance of the mean of `N` values is

    Var(Ā) ≈ (σ²/N) · 2τ_int,    τ_int = ½ + Σ_{t≥1} ρ(t),

so the true error is `σ√(2τ_int/N)`, not `σ/√N`: the series is worth `N/(2τ_int)` independent samples, as asking one witness twice does not double the evidence.

The estimated `ρ(t)` has noise `~1/√N` at every `t`, and summing it to the end adds noise and nothing else. One sums up to a **window** `W`, trading a small bias for less noise; Madras and Sokal (1988) take the smallest `W ≥ c·τ_int(W)`, `c ≈ 4`–`10`, and the error of the estimate is about `τ_int√(2(2W + 1)/N)`. `qfd.integrated_autocorrelation_time(series, window=6.0)` does this, averaging `ρ` over chains for `(chains, n)` input:

```python
tau = 0.5
for t in range(1, n):
    tau += rho[t]
    if t >= window * tau:
        break
```

The **AR(1)** process `x_{t+1} = φx_t + ξ_t`, Gaussian `ξ`, has `ρ(t) = φ^t` exactly, so `τ_int = (1 + φ)/(2(1 − φ))`: the standard test.

**Example 12.15** (`τ_int` of an AR(1) series and the window). With `φ = 0.8`, `τ_int = 4.5`; fixed windows against the exactly truncated sum, then the automatic window:

{{12.15}}

Small windows are biased low by the tail `φ^{W+1}/(1 − φ)`; at `W = 1000` a thousand noisy terms have dragged the estimate to 2.93. The automatic window stops at `W = 27 ≥ 6 × 4.41`, with bias 0.010 and error `4.5√(110/10⁵) ≈ 0.15`, and 4.41 is within it. Like a camera aperture, opened too far the picture washes out, closed too far it is dark.

#### Binning

**Binning** estimates the true error without `ρ` (Flyvbjerg and Petersen 1989). Average in blocks of `b = 2^k` values and take the naive error of the block means. Once `b ≫ τ_int` the means are independent and the result stops changing; quantitatively

    error_b² = (σ²/N) [1 + 2 Σ_{t=1}^{b−1} (1 − t/b) ρ(t)],

This rises to a **plateau** `(σ²/N)·2τ_int`, `√(2τ_int)` times the naive error, while the estimate grows noisier with fewer blocks. `qfd.binning_errors(series)` stops while at least 64 blocks remain and never lets a block straddle two chains; each pass averages neighbouring pairs:

```python
for _ in range(levels):
    errs.append(np.std(x, ddof=1) / np.sqrt(x.size))
    m = x.shape[1] // 2 * 2
    x = 0.5 * (x[:, :m:2] + x[:, 1:m:2])
```

It is a coarse-graining of time, the one-dimensional cousin of Wilson's blocking in [§6.3](06-renormalization-group.md#63-wilsons-renormalization-group).

**Example 12.16** (binning an AR(1) series). The same series; its exact error is `σ√(2τ_int/N)` with `σ² = 1/(1 − φ²)`:

{{12.16}}

The error levels off near the exact 0.0158 once blocks are several `τ_int` long; beyond `b = 64` it scatters between 0.0146 and 0.0155, the noise of fewer blocks (97 at `b = 1024`, 7%). Honest error bars are themselves uncertain at the 10% level.

#### The Ising Model at the Critical Point as a Test Bench

The test bench is the two-dimensional Ising model at `T_c = 2/ln(1 + √2) = 2.269185` on a 4×4 torus, whose 65536 states can be summed, sampled by the checkerboard Metropolis of `qfd.ising_metropolis` with 16 chains side by side.

**Example 12.17** (the 4x4 Ising model at `T_c`, exactly). `qfd.ising_exact_enumeration` against the 16×16 row-to-row transfer matrix, `Z = Tr T⁴` (the construction of [§2.4.1](02-euclidean-lattice.md#241-the-transfer-matrix-of-the-free-field) and of the advanced quantum mechanics book, §8.3.2), differentiated numerically:

{{12.17}}

They agree to `10⁻⁶`, the accuracy of the numerical second derivative used for `C`.

**Example 12.18** (Metropolis and binning for the 4x4 Ising model). Sixteen chains of 2000 sweeps, seed 3:

{{12.18}}

The energy is 0.04 binned errors from exact, and binned/naive = 1.512 matches `√(2τ_int) = 1.550` within 3%: the two error estimates agree.

#### Exercises

**Exercise 12.12.** Derive `τ_int = (1 + φ)/(2(1 − φ))` for the AR(1) process, and show that the error of the mean is `√(2τ_int)` times the naive one.

<details><summary>Answer</summary>

Multiplying `x_{t+1} = φx_t + ξ_t` by `x_s` (`s ≤ t`) and averaging, `⟨x_{t+1}x_s⟩ = φ⟨x_t x_s⟩`, so `ρ(t) = φ^t`. Then `τ_int = ½ + Σ_{t≥1} φ^t = ½ + φ/(1 − φ) = (1 + φ)/(2(1 − φ))`. For the mean, `Var(x̄) = (σ²/N)[1 + 2Σ_{t=1}^{N−1}(1 − t/N)ρ(t)] → (σ²/N) 2τ_int` for `N ≫ τ_int`, so the error is `σ√(2τ_int/N) = √(2τ_int) × σ/√N`. For `φ = 0.8`, `√(2 × 4.5) = 3`.

</details>

**Exercise 12.13.** How many samples does the 4×4 Ising energy at `T_c` need for an error of `10⁻⁴`?

<details><summary>Answer</summary>

The standard deviation of one sample of `E/N` is `σ = 0.5012` (the naive error times `√32000`). With `τ_int = 1.2`, `N = 2τ_int σ²/ε² = 6.0×10⁷` samples, about `3.8×10⁶` sweeps of the 16 chains. The error falls only like `1/√N`: one more digit costs a hundred times more computer time.

</details>

### 12.3.3 Compact U(1) by Monte Carlo

The run is the course's worked example: 8×8 torus, three couplings side by side, 3000 sweeps after 200 from the cold start `θ = 0`, seed 7.

#### The Simulation against the Exact Plaquette

**Example 12.19** (compact U(1) on an 8x8 torus). The plaquette with its binned error, against the exact torus and infinite-volume values:

{{12.19}}

All three agree: a tenth of an error bar at `β = 1` and 2, 1.3 at `β = 4`, unremarkable for one of three runs. Finite volume, `7×10⁻⁶` at `β = 4`, is invisible.

#### Reading the Error Bars

**Example 12.20** (reading the error bars). Naive and binned errors, `τ_int` of the plaquette, and the deviation in binned errors:

{{12.20}}

The binned errors exceed the naive ones by 1.5 to 1.8, following `√(2τ_int)` within about 10%. At `β = 4` the blocks still creep up at the last level, so the true error is slightly larger. With naive errors the `β = 4` result would sit 2.2 "standard errors" off and invite a hunt for a bug that does not exist: an error bar without its autocorrelation time is not an error bar.

#### The Exact Distribution of the Topological Charge

The plaquette is local and decorrelates fast. The topological charge is global; to test whether it is sampled correctly we need its exact distribution.

The principal-value angles `θ_p ∈ (−π, π]` are independent with density `∝ e^{β cos θ_p}` except that their sum is `2πQ`. So

    P(Q) ∝ ∫ Π_p dθ_p e^{β Σ_p cos θ_p} δ(Σ_p θ_p − 2πQ) ∝ ∫ dk e^{2πikQ} F(k)^V,

with `F(k) = ∫_{−π}^{π}e^{β cos θ − ikθ}dθ`; at integer `k` this is the character expansion again. A second route differentiates `⟨e^{iφQ}⟩ = Σ_n F(n + φ/2π)^V / Σ_n F(n)^V` twice at `φ = 0`. At large `β`, `Q` is a sum of `V` angles of variance `≈ 1/β` divided by `2π`, so `⟨Q²⟩ ≈ V/(4π²β)`, i.e. `P(Q) ∝ e^{−2π²βQ²/V}`, the weight of the smooth field of Example 12.6.

**Example 12.21** (the exact distribution of the topological charge). The 8×8 torus by both methods, with the Gaussian estimate:

{{12.21}}

The two methods agree. At `β = 4`, `Q = 0` more than half the time and `|Q| ≥ 2` 2% of the time; `⟨Q²⟩ = 0.482`, a **topological susceptibility** `χ_t = ⟨Q²⟩/V = 0.0075` per plaquette. The Gaussian estimate is 16% low there, worse at `β = 1`.

#### Topological Freezing

**Example 12.22** (topology in the short and the long run). The charge in the 3000-sweep run, then a 15000-sweep run at `β = 4`:

{{12.22}}

At `β = 4` the charge changed 53 times, its autocorrelation time is twenty times the plaquette's, and `⟨Q²⟩ = 0.221` is less than half the exact 0.482: the run spent too long at `Q = 0`. The plaquette of the same run passed its test. A simulation can be right about one observable and badly wrong about another, with no warning. The long run, with 286 changes, gives `0.476 ± 0.042`, within 0.2 errors; its `τ_int` of 35 also shows that the short run's 33 was itself uncertain.

`Q` changes only when a plaquette angle passes through `±π`, whose weight is `e^{−2β}` relative to `θ = 0`. From `β = 2` to 4 that falls by `e^{−4} ≈ 1/55`, and the changes fall from 1416 to 53: a ball shaken over a ridge that rises with `β`. In four-dimensional QCD an instanton must shrink through the lattice spacing, at a cost of about `8π²/g²`, which grows without bound as `g → 0`. Near the continuum, simulations can stay in one sector for their whole length: **topological freezing**. The first defence is the one used here: measure the autocorrelation of the slowest observable, not the most convenient.

#### Exercises

**Exercise 12.14.** The Gaussian estimate `⟨Q²⟩ ≈ V/(4π²β)` gives 0.4053 at `β = 4`. Replace `1/β` by the exact `⟨θ_p²⟩` of the weight `e^{β cos θ}` and compare with the exact 0.4820.

<details><summary>Answer</summary>

The exact `⟨θ²⟩ = ∫θ²e^{4cos θ}dθ/∫e^{4cos θ}dθ = 0.2982`, larger than `1/β = 0.25` by the `1/(2β²)` of Exercise 12.6 and higher terms. Then `V⟨θ²⟩/(4π²) = 0.4835`, within 0.3% of the exact 0.4820. The small remaining difference is the non-Gaussian shape of `P(Q)` at integer `Q`: the sum of 64 angles is nearly Gaussian, but it is sampled only at multiples of `2π`.

</details>

**Exercise 12.15.** How many sweeps does a 5% measurement of `⟨Q²⟩` at `β = 4` need on the 8×8 torus?

<details><summary>Answer</summary>

From the long run, `Var(Q²) = 0.381` and `τ_int(Q²) = 34.9`, so `N = 2τ Var(Q²)/(0.05 × 0.482)² ≈ 4.6×10⁴` sweeps, fifteen times the course's run. The plaquette reaches 0.1% in 3000 sweeps; the topology needs fifteen times more for 5%.

</details>
