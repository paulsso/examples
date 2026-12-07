
## 9.4 Quarks, Colour and the R-Ratio

The calculation applies to any pair of point-like charged fermions, and quarks are such fermions at the short distances where they are produced. This sub chapter predicts the rate of `e⁺e⁻ → hadrons`, finds that it works only if quarks come in three colours, and marks where tree-level QED stops being the whole story.

### 9.4.1 The Parton-Model R

Above a few GeV, `e⁺e⁻` annihilation produces hadrons more often than muon pairs. The parton model explains the rate with the diagram already computed.

#### Changing the Charge

Replace the muon by a quark `q` of electric charge `Q_q` (in units of the proton charge: `+2/3` for `u, c, t`, `−1/3` for `d, s, b`). The quark vertex is the muon vertex with `e → Q_q e` (up to a sign that cancels in `|M|²`), so for massless quarks

    ¼Σ|M|² = Q_q² e⁴(1 + cos²θ),   σ(e⁺e⁻ → qq̄) = Q_q² · 4πα²/(3s),

per quark of a given colour. The pair is produced within a distance of order `1/√s`, where the quarks are effectively free; only later, at about 1 fm, does the strong interaction turn them into hadrons. This **hadronization** happens with probability one, so it does not change the total, as how the post office sorts a letter does not change how many letters were posted.

The colour charge of quantum chromodynamics (QCD) adds a factor. Each quark flavour comes in `N_c = 3` colours, which the photon does not distinguish, so each flavour contributes three times.

**Example 9.27** (Quark pairs at the Υ(4S)). At `√s = 10.58 GeV`, the energy of the B factories, the program lists the tree-level cross section for each light flavour, with `N_c = 3` and the charges of `qft.QUARK_CHARGES`, which are stored as exact fractions:

```text
@@OUT 9.27@@
```

Up-type pairs are four times as frequent as down-type ones (`Q² = 4/9` against `1/9`). The b quark is absent: here `bb̄` is made through the Υ(4S) resonance, a bound state outside the parton model. The continuum, 2.59 nb, is more than three times the muon-pair rate.

#### The R Staircase

The ratio

    R = σ(e⁺e⁻ → hadrons)/σ(e⁺e⁻ → μ⁺μ⁻) = N_c Σ_q Q_q²

is independent of energy between quark thresholds, of `α`, and of hadronization. With u, d, s, `R = 3(4/9 + 1/9 + 1/9) = 2`; above the charm threshold (about 3.7 GeV) `10/3`; above the bottom threshold (about 10.6 GeV) `11/3`; above the top threshold, 5. The measured R against `√s` is a staircase with a step at each threshold and resonance spikes (the J/ψ, ψ(2S) and Υ families) near the steps.

**Example 9.28** (The R staircase). `qft.r_ratio(flavours, n_colours=3)` returns R as a `Fraction`, so that the rational values are exact:

```text
@@OUT 9.28@@
```

R is a pure number fixed by the charges and the number of colours; `N_c = 1` lowers each value by exactly 3.

#### The QCD Correction

At high energy the strong coupling `α_s` is small enough for perturbation theory (asymptotic freedom), and a gluon emitted by either quark, with the matching virtual corrections, gives

    R = N_c Σ_q Q_q² (1 + α_s/π + …).

The coefficient of `α_s/π` is exactly 1, the QCD analogue of the QED factor `1 + 3α/(4π)` with QCD's colour factor `4/3`. As a ratio measured in one detector, R is one of the cleanest measurements of `α_s`; how `α_s` runs with energy belongs to a second course in quantum field theory.

**Example 9.29** (The leading QCD correction). With values of `α_s` typical of `√s ≈ 10 GeV` (0.18, applied to five flavours as just above the bottom threshold) and of `√s ≈ 2 GeV` (0.30, three flavours):

```text
@@OUT 9.29@@
```

The correction is 5 to 10 percent, about how far the measured plateaus lie above the parton-model values.

#### Exercises

**Exercise 9.27.** Between the charm and bottom thresholds, what is R including the leading QCD correction `1 + α_s/π`, with `α_s = 0.2`?

<details><summary>Answer</summary>

`R = (10/3)(1 + 0.2/π) = 3.546`.

</details>

**Exercise 9.29.** Explain why hadronization, which is not calculable in perturbation theory, does not spoil the prediction for R, but does spoil a prediction for the rate of `e⁺e⁻ → π⁺π⁻`.

<details><summary>Answer</summary>

R is a total rate: it sums over all hadronic final states. Hadronization redistributes the quark pair among final states with total probability one, so it does not change the sum. The rate into one particular final state, `π⁺π⁻`, depends on exactly the redistribution that perturbation theory cannot compute; it is described instead by the pion's electromagnetic form factor, measured or computed with non-perturbative methods.

</details>

### 9.4.2 Where Tree-Level QED Stops

Tree level is a first approximation. Two failures are treated below: the missing colour factor and the second neutral boson. Two more deserve a mention. Just above threshold the slow muons attract each other, and the exchange of further photons between them adds corrections in powers of `α/β` rather than `α`; summed, they multiply the rate by the Sommerfeld factor `X/(1 − e^{−X})`, `X = πα/β`, and perturbation theory in `α` fails once `β` is as small as `α`. And the incoming electrons radiate before they annihilate, lowering the effective `√s` by amounts that grow with `ln(s/m_e²)`; Chapter 11 treats this initial-state radiation.

#### Forgetting Colour

Without colour R comes out `2/3`, `10/9` and `11/9`, a factor 3 below the measured plateaus, which lie close to `2`, `10/3` and `11/3` raised by the QCD correction. The factor 3 in R was one of the first quantitative pieces of evidence that quarks carry a hidden three-valued charge. (Another came from the rate of `π⁰ → γγ`, whose amplitude is proportional to `N_c`; and the Δ⁺⁺ baryon, three up quarks in the same spin and space state, needs an antisymmetric colour wave function to satisfy the Pauli principle.)

**Example 9.30** (What colour does to the hadron rate). The program computes the parton-model hadron cross section at three energies, with and without colour:

```text
@@OUT 9.30@@
```

At 2 GeV the hadronic cross section is 43 nb with colour and 14 nb without: not a subtle correction but a factor 3 in every rate. The same `N_c` reappears in the hadronic running of `α`, where quark loops screen the charge in proportion to `N_c Q_q²` (Chapter 11).

#### The Z Boson and the Asymmetry

The photon is not the only neutral boson. The Z, with mass `M_Z = 91.19 GeV`, couples to electrons and muons too, with different strengths for left- and right-handed fermions:

    −i(g/cos θ_W)γ^μ(g_L P_L + g_R P_R),   g_L = −½ + sin²θ_W,   g_R = sin²θ_W   (charged leptons),

where `g` is the weak coupling and `θ_W` the weak mixing angle. A second diagram, with the photon replaced by a Z, now contributes. For massless fermions the helicity structure is the same as for the photon, so the amplitude for electron chirality `i` and muon chirality `j` (`i, j = L, R`) is the photon amplitude times a factor:

    M_{ij} = M_γ · [1 + g_i g_j ρ(s)],   ρ(s) = (g²/(e² cos²θ_W)) · s/(s − M_Z²).

Using the relation `G_F/√2 = g²/(8M_W²)` between the Fermi constant and the weak coupling, with `M_W = M_Z cos θ_W`, this is `ρ = √2 G_F M_Z² s/(πα(s − M_Z²))`. The combinations `LL` and `RR` go with `(1 + cos θ)²` and `LR`, `RL` with `(1 − cos θ)²`. If the forward weights `a_F = |1 + g_L²ρ|² + |1 + g_R²ρ|²` and the backward weights `a_B = 2|1 + g_Lg_Rρ|²` differ, the asymmetry is (Exercise 9.31)

    A_FB = (3/4)(a_F − a_B)/(a_F + a_B).

To first order in `ρ`, `a_F − a_B = 2ρ(g_L − g_R)²` and `a_F + a_B ≈ 4`, so `A_FB ≈ (3/8)ρ(g_L − g_R)²`. Since `g_L − g_R = −½` for any `θ_W`, the weak mixing angle drops out:

    A_FB ≈ (3√2 G_F M_Z²/(32πα)) · s/(s − M_Z²) ≈ −3G_F s/(16√2 πα)   for s ≪ M_Z².

It is negative below the pole (the muon prefers to go backward) and grows like `s`, as a weak effect must: the Z propagator is nearly constant at low energy while the photon's `1/s` falls.

**Example 9.31** (The Z boson and the asymmetry). The program evaluates the leading-order formula, with `G_F` from SciPy's constants and `M_Z` from the module, and the complete tree-level γ + Z expression (with `sin²θ_W = 0.2312`, neglecting the Z width) at three energies:

```text
@@OUT 9.31@@
```

At the B factories the asymmetry is below 1%; at 35 GeV it is about −10%, the size the PETRA experiments measured in the early 1980s, an early test of the electroweak theory with charged leptons alone; at 58 GeV it reaches −36%. The leading formula is within a few percent of the complete one at 35 GeV and drifts away as the Z term grows. The last line shows why the interference vanishes on the pole: `1/(s − M_Z² + iM_ZΓ_Z)` is purely imaginary there, and its interference with the real photon amplitude has no real part. The small asymmetry left on the pole comes from Z exchange alone and measures `sin²θ_W`, a different effect from the one at 35 GeV.

#### Exercises

**Exercise 9.30.** If quarks came in `N_c = 4` colours, what would R be with u, d, s? Which value is closer to the measured `R ≈ 2.2–2.3` in the region between 2 and 3 GeV, after the QCD correction?

<details><summary>Answer</summary>

`R = 4 × 2/3 = 8/3 ≈ 2.67` with four colours, against 2 with three. A QCD correction of a few to ten percent raises both, giving roughly 2.1–2.2 for `N_c = 3` and 2.8–2.9 for `N_c = 4`. Three colours fit; four do not. One colour, `2/3`, is far off.

</details>

**Exercise 9.31.** Derive `A_FB = (3/4)(a_F − a_B)/(a_F + a_B)` for `dσ/dΩ ∝ a_F(1 + cos θ)² + a_B(1 − cos θ)²`, and show that `A_FB` lies between `−3/4` and `3/4`.

<details><summary>Answer</summary>

`∫₀¹(1 + c)²dc = 7/3` and `∫₀¹(1 − c)²dc = 1/3`. So `σ_F ∝ (7a_F + a_B)/3` and `σ_B ∝ (a_F + 7a_B)/3`, giving `σ_F − σ_B ∝ 2(a_F − a_B)` and `σ_F + σ_B ∝ 8(a_F + a_B)/3`; the ratio is `(3/4)(a_F − a_B)/(a_F + a_B)`. Since `a_F, a_B ≥ 0`, the ratio lies between `−3/4` (pure `a_B`) and `+3/4` (pure `a_F`).

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- F. Halzen and A. D. Martin, *Quarks and Leptons: An Introductory Course in Modern Particle Physics*, Wiley, 1984.
- F. Mandl and G. Shaw, *Quantum Field Theory*, 2nd ed., Wiley, 2010.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- R. P. Feynman, *Space-Time Approach to Quantum Electrodynamics*, Physical Review, 1949.
- M. L. Perl et al., *Evidence for Anomalous Lepton Production in e⁺–e⁻ Annihilation*, Physical Review Letters, 1975.
