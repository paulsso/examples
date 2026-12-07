
## 10.3 Running Through the Quark Thresholds

The six quarks have masses from a few MeV to 172 GeV, so the number of flavours that take part in the running changes along the way. This sub chapter explains how the running is joined across a quark mass, and then runs `α_s` from the Z mass down to 1 GeV and compares the result with the coupling measured in τ decays.

### 10.3.1 Decoupling

A quark much heavier than the momentum flowing through a diagram cannot be produced, even virtually, for long. Its effects should fade, and the β function should forget it. In MS-bar they do not fade by themselves, and decoupling has to be put in by hand.

#### Heavy Quarks Fall Out

Appelquist and Carazzone (1975) showed that in a physical, momentum-dependent scheme a particle of mass `m` decouples at momenta `Q ≪ m`: its loops contribute only corrections suppressed by powers of `Q/m`. The quark loop of [§10.1.2](10-asymptotic-freedom.md#1012-where-the-sign-comes-from) shows this directly. Its vacuum polarization depends on `ln(Q²/m²)` for `Q ≫ m`, and so screens. For `Q ≪ m` it tends to a constant, which is absorbed into the coupling, plus terms of order `Q²/m²`. The heavy quark's virtual pairs live for a time of order `1/m` and spread only that far. A probe whose resolution `1/Q` is much coarser sees their screening as a fixed part of the charge, not as a running one: the quark is present, but it no longer makes the coupling run.

MS-bar is a *mass-independent* scheme. Its counterterms subtract only the `2/ε` poles, which do not know about masses, so its β function counts every quark at every scale. Used naively below a heavy-quark mass, MS-bar would keep that quark in `β₀` and leave large logarithms `ln(μ/m)` in the amplitudes, which spoil perturbation theory just as the logarithms of Example 10.9 did. The cure is an *effective theory*. Below `m_q`, integrate the heavy quark out and describe the physics by QCD with `n_f − 1` flavours, with its own coupling `α_s^{(n_f−1)}`. The two couplings are matched at a scale near `m_q`. At one loop the matching condition is

    α_s^{(n_f−1)}(μ) = α_s^{(n_f)}(μ) [1 − (α_s/6π) ln(μ²/m_q²)],

which makes `α_s` continuous at `μ = m_q`. Its slope changes there, because `β₀` changes by `2/3`. The running is a chain of segments, one per flavour number, each a straight line in `1/α_s` against `ln Q` at one loop, joined without a jump. This is the same coarse-graining logic as Wilson's picture in Chapter 6. Degrees of freedom heavier than the resolution are integrated out, and their effect is folded into the couplings of the theory that remains.

`qfd.n_flavours` implements the rule. It counts the quarks lighter than `Q`, with thresholds at the MS-bar masses `m_c(m_c) = 1.27 GeV` and `m_b(m_b) = 4.18 GeV` and the top mass 172.5 GeV:

```python
def n_flavours(q):
    return 3 + (q >= M_CHARM_GEV) + (q >= M_BOTTOM_GEV) + (q >= M_TOP_GEV)
```

`alpha_s_run` integrates each segment separately with its own `n_f`, carrying `α_s` across each boundary unchanged.

**Example 10.14** (The slope of 1/α_s changes at each threshold). The program differentiates `1/α_s` with respect to `ln Q` at one loop, at points on either side of each threshold, and compares with `β₀/2π` for the active `n_f`:

```text
--- Example 10.14: The slope of 1/alpha_s changes at each threshold
  Q (GeV)  n_f   d(1/alpha_s)/d ln Q (one loop)   beta0/2pi
    1.0000  3     1.432394                         1.432394
    1.2000  3     1.432394                         1.432394
    1.4000  4     1.326291                         1.326291
    4.0000  4     1.326291                         1.326291
    4.4000  5     1.220188                         1.220188
   91.1876  5     1.220188                         1.220188
  180.0000  6     1.114085                         1.114085
alpha_s just below and above m_b: 0.21216937  0.21216937
```

The slope steps down by `1/3π = 0.1061` at each threshold as a flavour joins in, from `9/2π` with three flavours to `7/2π` with six. The coupling itself is continuous to all eight digits at `m_b`. On a plot of `1/α_s` against `ln Q`, the running is a broken line with kinks at 1.27, 4.18 and 172.5 GeV. Each added flavour screens a little more, so the line is less steep above each kink: the coupling falls more slowly at high energy than it would have with only three flavours.

#### Matching Beyond One Loop

At higher orders the matching relation has a constant term, and the coupling jumps at the threshold even when `μ = m_q`. With the threshold at the MS-bar mass `m_q(m_q)`, the first such term is of relative size `(11/72)(α_s/π)²`. It appears at the same order as three-loop running. `alpha_s_run` neglects it, and the module's docstring says so. Two questions remain: whether the neglect matters, and why the threshold may be placed at `m_q` at all.

The second question has a short answer. The choice of matching scale is free. Moving it from `m_q` to `2m_q` changes the coupling below by terms of order `α_s² ln 2`, which a consistent higher-order matching would cancel. Choosing `μ = m_q` makes the logarithm in the one-loop relation vanish and leaves only a small constant at the next order. Choosing it far from `m_q` would reintroduce the large logarithms that the effective theory was built to remove.

**Example 10.15** (The size of the neglected matching step). The program evaluates the step with the four-loop couplings at the two thresholds:

```text
--- Example 10.15: The size of the neglected matching step
  threshold  alpha_s (4 loops)   step (11/72)(alpha_s/pi)^2
  m_b        0.2246              0.078 %
  m_c        0.3868              0.232 %
```

The step is 0.08 % at the bottom threshold and 0.2 % at the charm threshold, as the module states. That is smaller than the 1 % difference between three- and four-loop running at `m_c` in the next example, and much smaller than the spread of the τ-decay determinations. A program aiming at the precision of the Particle Data Group's average (Navas et al. 2024) would include the matching at the same loop order as the running. For this chapter's purpose, which is to show how the loop orders behave, a continuous coupling is accurate enough.

#### Exercises

**Exercise 10.13.** At one loop `α_s` is continuous at `m_b`. Show that this relates the Λ parameters of the two effective theories by `Λ⁽⁴⁾ = m_b (Λ⁽⁵⁾/m_b)^{β₀⁽⁵⁾/β₀⁽⁴⁾}`, and evaluate `Λ⁽⁴⁾` from `Λ⁽⁵⁾ = 87.8 MeV`.

<details><summary>Answer</summary>

Continuity gives `(β₀⁽⁵⁾/2π) ln(m_b/Λ⁽⁵⁾) = (β₀⁽⁴⁾/2π) ln(m_b/Λ⁽⁴⁾)`, so `ln(Λ⁽⁴⁾/m_b) = (β₀⁽⁵⁾/β₀⁽⁴⁾) ln(Λ⁽⁵⁾/m_b)`. With `β₀⁽⁵⁾/β₀⁽⁴⁾ = 23/25` this gives `Λ⁽⁴⁾ = 119.6 MeV`, which Example 10.21 confirms. Each effective theory has its own Λ, and removing a flavour raises it.

</details>

**Exercise 10.14.** Why is it not a contradiction that MS-bar counts a heavy quark in the β function at all scales, while physics at `Q ≪ m_q` cannot depend on the quark?

<details><summary>Answer</summary>

The coupling is not an observable. In full six-flavour MS-bar the heavy quark does enter `β₀`, but its effect on low-energy amplitudes is cancelled by explicit `ln(μ/m_q)` terms in those amplitudes. The physics is right but the perturbative series is badly behaved, because those logarithms are large. Integrating the quark out moves its effects into the matching, after which no large logarithm appears anywhere.

</details>

### 10.3.2 From M_Z to the τ Mass

Now everything comes together. Starting from `α_s(M_Z) = 0.118`, the coupling is run down through `m_b` and `m_c` at one, two, three and four loops, and compared with the value measured at the τ mass.

#### The Four-Loop Table

The τ lepton, with `m_τ = 1.7768 GeV`, is light enough to decay into hadrons and heavy enough for the decay to be computed in perturbative QCD. Its hadronic width, normalized to the leptonic one, is the low-energy measurement of `α_s` with the longest lever arm against the Z-pole measurements. Between the two lie the bottom threshold and nearly two orders of magnitude in energy.

**Example 10.16** (α_s from M_Z to 1 GeV at one to four loops). `alpha_s_run` integrates each truncation of the β function from `M_Z` down through the thresholds. The program checks the one-loop column against the segment-by-segment closed form and the two-loop column against the implicit solution of [§10.2.2](10-asymptotic-freedom.md#1022-two-loops-and-beyond), at every scale:

```text
--- Example 10.16: alpha_s from M_Z to 1 GeV at one to four loops
  Q        Q/GeV     1-loop   2-loop   3-loop   4-loop
  M_Z       91.1876  0.1180   0.1180   0.1180   0.1180
  m_b        4.1800  0.2122   0.2236   0.2243   0.2246
  m_tau      1.7768  0.2794   0.3133   0.3174   0.3191
  m_c        1.2700  0.3192   0.3743   0.3828   0.3868
  1 GeV      1.0000  0.3583   0.4444   0.4627   0.4730
```

Read the table down a column and the coupling grows toward the infrared, faster and faster. Read it across a row and each loop order adds to the coupling, because at this `n_f` all four `β_k` are positive, so every term pushes `α_s` up as `Q` falls. The increments shrink at high `Q` and stop shrinking at low `Q`. At `m_b` the columns differ in the third decimal, from 0.2122 to 0.2246. At 1 GeV they range from 0.358 to 0.473.

#### Against τ Decays

The τ hadronic width gives `α_s(m_τ) ≈ 0.31–0.33`. The analyses reviewed by the Particle Data Group (Navas et al. 2024), and the analysis of the ALEPH spectral functions by Davier et al. (2014), fall in that range. The spread comes mainly from how the perturbative series of the τ width itself is summed, not from the experimental data.

**Example 10.17** (Against the τ-decay determinations). The program splits the four-loop value at `m_τ` into its pieces:

```text
--- Example 10.17: Against the tau-decay determinations
alpha_s(m_tau): one loop 0.2794, two loops add +0.0339, loops 3 + 4 add +0.0058, four loops 0.3191
one loop is 12.4 % below four loops; tau decays: 0.31 - 0.33
```

The four-loop coupling, 0.319, lands inside the measured range. The one-loop coupling, 0.279, falls 12 % short and outside it. Two loops recover most of the difference. One-loop running is not enough at this level of precision, because the two-loop term of the β function is suppressed only by `β₁α_s/(4πβ₀)`, which is 16 % at the τ mass (Example 10.13). The agreement is a test of QCD. A single parameter fixed at the Z mass, run by a β function computed from Feynman diagrams, predicts a coupling measured in a completely different process at an energy 50 times lower.

#### The Lever Arm

The agreement can be turned around. A precise low-energy measurement fixes `α_s(M_Z)` precisely, because running *up* compresses differences. At one loop the closed form gives the sensitivity exactly. Differentiating `1/α_s(Q) = 1/α_ref + const` gives `dα_s(Q)/α_s(Q)² = dα_ref/α_ref²`, so

    dα_s(Q)/dα_s(M_Z) = (α_s(Q)/α_s(M_Z))².

A coupling that has grown by a factor of 2.4 has had its uncertainty magnified by 5.6.

**Example 10.18** (The lever arm between M_Z and m_τ). The program runs three starting values and differentiates numerically:

```text
--- Example 10.18: The lever arm between M_Z and m_tau
  alpha_s(M_Z)   alpha_s(m_tau), 4 loops   1 loop
  0.117          0.3111                    0.2739
  0.118          0.3191                    0.2794
  0.119          0.3274                    0.2851
d alpha_s(m_tau) / d alpha_s(M_Z): four loops 8.165, one loop 5.609, (alpha(m_tau)/alpha(M_Z))^2 at one loop 5.608
```

At one loop the numerical derivative matches the squared ratio, 5.61. At four loops the magnification is 8.2, larger because the coupling grows faster. A change of 0.001 at the Z mass, under 1 %, becomes a change of 0.008 at the τ mass, 2.6 %. Read the other way, relative errors shrink by a factor of `8.165 × 0.118/0.319 = 3` on the way up, so a 3 % determination of `α_s(m_τ)` fixes `α_s(M_Z)` to 1 %. This is why τ decays, despite their low energy, compete with high-energy measurements of the strong coupling. The notebook's last cell repeats this calculation for the reader to vary.

#### Exercises

**Exercise 10.15.** If `α_s(M_Z) = 0.118 ± 0.001`, what is the four-loop uncertainty of `α_s(m_τ)`? Is the spread 0.31–0.33 of τ determinations consistent with it?

<details><summary>Answer</summary>

`±0.001 × 8.165 = ±0.0082`, so `α_s(m_τ) = 0.319 ± 0.008`, which spans 0.311 to 0.327. That is almost the full range of the τ determinations. Conversely, the τ range by itself pins `α_s(M_Z)` to about `±0.0012`.

</details>

**Exercise 10.16.** Start from `α_s(m_τ) = 0.32` and run up to `M_Z` at one and at four loops. Which flavour numbers are active on the way?

<details><summary>Answer</summary>

`m_τ = 1.777 GeV` is above `m_c = 1.27 GeV`, so the run starts with four flavours and switches to five at `m_b`. At one loop, `1/α_s(M_Z) = 1/0.32 + (25/6π) ln(m_b/m_τ) + (23/6π) ln(M_Z/m_b)`, giving 0.1247. At four loops, `qfd.alpha_s_run(qfd.M_Z_GEV, 0.32, qfd.M_TAU_GEV, loops=4)` gives 0.1181. The one-loop extraction would be off by 6 %, far outside any modern error bar.

</details>
