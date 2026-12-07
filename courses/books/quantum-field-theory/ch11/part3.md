
## 11.3 Vacuum Polarization and the Running of α

A photon travelling between two charges can turn into a virtual electron–positron pair and back. The pair is a tiny dipole, and a vacuum full of such dipoles is a dielectric: it screens charge. This sub chapter computes the effect, from its tensor structure and the renormalization of the charge, through the one-loop function and its limits, to the running coupling at the Z mass and the point where perturbation theory hands over to experiment.

### 11.3.1 The Photon Self-Energy

The vacuum polarization `Π^{μν}(q)` is the sum of diagrams with two external photon lines that cannot be split by cutting one internal line (*one-particle irreducible*, 1PI). At one loop it is the electron bubble.

#### Transversality

The Ward identity of [§8.3.2](08-photons.md#832-the-ward-identity), `q_μM^μ = 0`, holds because the photon couples to a conserved current. For the self-energy it says `q_μΠ^{μν}(q) = 0`. Lorentz invariance allows only `g^{μν}` and `q^μq^ν`, so `Π^{μν} = Ag^{μν} + Bq^μq^ν`, and the identity forces `A = −q²B`. Writing `Π = −B`,

    iΠ^{μν}(q) = i(q²g^{μν} − q^μq^ν)Π(q²).

The tensor `P^{μν} = q²g^{μν} − q^μq^ν` is *transverse*: it annihilates `q`. So `Π^{μν}` vanishes at `q = 0` unless `Π(q²)` has a pole there, which a loop of massive electrons cannot produce. A bare `m_γ²g^{μν}`, a photon mass, is forbidden; this is why the cutoff's `J ∝ Λ²` of Example 11.9 was fatal. Gauge invariance is the freedom to choose a reference phase at each point, and a mass term `m_γ²A_μA^μ` would make the energy depend on that arbitrary choice.

**Example 11.10** (Transversality). The program builds `P^{μν}` for a spacelike `q` and checks that `q_μP^{μν} = 0`, that `P/q²` is a projector (with one index lowered, `P·P = q²P`), and that its trace is `3q²`:

{{OUT 11.10}}

So `P/q²` projects onto the three directions orthogonal to `q`, and the vacuum polarization never acts along `q`.

#### Summing the Bubbles

The full propagator is a chain of 1PI insertions,

    D = D₀ + D₀(iΠ)D₀ + D₀(iΠ)D₀(iΠ)D₀ + …,    D₀^{μν} = −ig^{μν}/q²,

with the Feynman-gauge propagator of [§8.3.3](08-photons.md#833-the-photon-propagator).

Each link contributes `(iΠ)D₀ = ΠP̂`, with `P̂ = g − qq/q²` the projector of Example 11.10. Because `P̂² = P̂`, the chain is a geometric series on the transverse subspace:

    D^{μν} = −i/(q²(1 − Π(q²))) (g^{μν} − q^μq^ν/q²) − i q^μq^ν/q⁴.

The `q^μq^ν` terms always meet conserved currents and drop out, so in effect `D^{μν} → −ig^{μν}/(q²(1 − Π(q²)))`. The pole stays at `q² = 0`: the photon is massless to all orders while the Ward identity holds. But its residue is now `1/(1 − Π(0))`, which multiplies every low-momentum photon exchange and is therefore indistinguishable from a change of `e²`.

**Example 11.11** (Summing the bubbles). The program sums 60 terms of the chain as 4 × 4 matrices with `Π = 0.1`, compares with the closed form, and contracts the result between two conserved currents:

{{OUT 11.11}}

Between conserved currents the result is the free propagator divided by `1 − Π`. A geometric series is the natural shape of a chain of independent, identical events: the photon may polarize the vacuum once, twice, or any number of times on its way.

#### Charge Renormalization

The `e` in the Lagrangian, now called the *bare* charge `e₀`, is not what is measured. Coulomb's law at long distance measures the coefficient of the photon pole, so the physical charge is

    e² = e₀²/(1 − Π(0)),    α = 1/137.036.

At one loop, [§11.3.2](#1132-the-vacuum-polarization-function) finds `Π₂(0) = −(α/3π)[2/ε − γ_E + ln 4π − ln(m²/μ²)]`, or `≈ −(α/3π)ln(Λ²/m²)` with a cutoff. The bare charge diverges as the regulator is removed, but nothing measurable depends on it. Every prediction is written in terms of `e`, and what remains is the finite difference `Π̂(q²) = Π(q²) − Π(0)`, with the effective coupling

    α_eff(q²) = α/(1 − Π̂(q²)).

That is renormalization at this order: a divergent constant is absorbed into a measured parameter, whose value at one scale then predicts its value at all others. Normal ordering in [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering) was the simplest case: the zero of energy is set, like the zero of a kitchen scale, and only differences are measured. Here what is set is the strength of the charge at long distance.

**Example 11.12** (The bare charge). At leading log with the electron loop alone, `1/α₀ = 1/α − ln(Λ²/m_e²)/3π`. The program evaluates it for cutoffs at 1 TeV and the Planck mass, and finds where `1/α₀` reaches zero, the *Landau pole*:

{{OUT 11.12}}

The bare `1/α₀` would be 133.96 at 1 TeV and 126.10 at the Planck scale, still weak; the bare coupling would become infinite only at `10^277` GeV, a scale with no physical meaning. Landau, who found this pole in the 1950s, read it as an inconsistency of QED; today QED is understood as an effective theory valid far below it. The sign is what matters: in QED the bare charge grows with the cutoff, the screening picture. Non-Abelian gauge theories reverse it, the asymptotic freedom of a second course in quantum field theory.

#### Exercises

**Exercise 11.9.** Suppose a regulator gave `Π^{μν}` an extra term `M²g^{μν}`. Sum the chain and show that the photon acquires a mass. What would that do to Coulomb's law?

<details><summary>Answer</summary>

On the transverse part each link now adds `Π + M²/q²`, and the chain sums to `−i/(q²(1 − Π) − M²)`, a pole near `q² = M²`. The static potential becomes a Yukawa potential `e^{−Mr}/r`, cut off beyond `1/M`, and a massive vector has three polarizations instead of two. Both are excluded by experiment to extraordinary precision, so a regulator that generates `M² ∝ Λ²` is unusable without extra counterterms.

</details>

**Exercise 11.10.** At leading log with the electron loop alone, at what cutoff would the bare `1/α₀` be 100?

<details><summary>Answer</summary>

`ln(Λ²/m_e²) = 3π(137.036 − 100)`, so `Λ = m_e exp(3π × 37.036/2) ≈ 10^{72.5} GeV`. A coupling only 37% stronger than the measured one needs a cutoff absurdly beyond any physical scale: the logarithm makes the running slow.

</details>

### 11.3.2 The Vacuum Polarization Function

This section computes `Π̂(q²)` at one loop. The tool is the Feynman parameter, which merges the bubble's two propagators into one.

#### Feynman Parameters

The bubble has denominators `A = k² − m²` and `B = (k + q)² − m²`. With a single denominator depending on `k²` alone, the methods of [§11.2](#112-regularization) would apply. Feynman's identity merges them:

    1/(AB) = ∫₀¹ dx 1/[xA + (1 − x)B]².

The proof is one line: `∫₀¹dx/[B + x(A − B)]² = (1/(A − B))(1/B − 1/A) = 1/(AB)`. Differentiating with respect to `A` gives `1/(A²B) = ∫₀¹dx 2x/[xA + (1 − x)B]³`, and for three factors, as the vertex of [§11.4](#114-the-vertex-g--2-and-soft-photons) needs,

    1/(ABC) = 2∫₀¹dx∫₀^{1−x}dy 1/[xA + yB + (1 − x − y)C]³.

The merged denominator is a weighted average of the separate ones, and the Feynman parameter is the weight: a loop with several denominators becomes an average, over all ways of sharing the weight, of loops with one. For the bubble, completing the square with `ℓ = k + (1 − x)q` gives

    xA + (1 − x)B = ℓ² − Δ,    Δ = m² − x(1 − x)q².

The shift of integration variable is allowed in dimensional regularization; with a cutoff it would move the boundary, one more way the cutoff misbehaves.

**Example 11.13** (Feynman parameters). The program checks the three identities for `A = 2`, `B = 5`, `C = 3`:

{{OUT 11.13}}

All three hold to quadrature precision. They are algebraic identities, valid for complex arguments as long as the merged denominator does not vanish on the range, which the propagators' `iε` ensures.

#### The Closed Form and Its Limits

The one-loop vacuum polarization of a fermion of charge `e` is

    iΠ₂^{μν}(q) = −(−ie)² ∫d^dk/(2π)^d Tr[γ^μ i(k̸ + m)γ^ν i(k̸ + q̸ + m)] / ((k² − m²)((k + q)² − m²)),

with the `−1` of a closed fermion loop from the rules of [§9.1.2](09-qed-tree-level.md#912-from-wicks-theorem-to-feynman-rules). Merge the denominators, shift to `ℓ` (the fermion momenta become `ℓ − (1 − x)q` and `ℓ + xq`), and take the trace with the theorems of [§9.2.2](09-qed-tree-level.md#922-spin-sums-and-traces). Odd terms in `ℓ` vanish, `ℓ^μℓ^ν → g^{μν}ℓ²/d`, and the `d`-dimensional integrals of [§11.2.2](#1122-dimensional-regularization) finish the job. The `g^{μν}` terms not multiplied by `q²` cancel by the identity of Example 11.9, the Ward identity at work, and the result is transverse, with

    Π₂(q²) = −(2α/π) ∫₀¹dx x(1 − x) [2/ε − γ_E + ln 4π − ln(Δ/μ²)].

Everything except `ln Δ` is independent of `q²` and cancels in `Π̂ = Π − Π(0)`. Since `Δ(0) = m²`, at spacelike `q² = −Q²`, the momentum transfer of a scattering experiment,

    Π̂(−Q²) = (2α/π) N_c Q_f² ∫₀¹dx x(1 − x) ln(1 + x(1 − x)Q²/m²),

where the colour number `N_c` and the charge `Q_f` (in units of `e`) generalize to any fermion: each colour is a separate loop, and the charge enters at both vertices. The integral is elementary. With `r = 4m²/Q²` and `β = √(1 + r)`,

    Π̂(−Q²) = (α/3π) N_c Q_f² [−5/3 + r + (1 − r/2) β ln((β + 1)/(β − 1))].

The course's `qft.vacuum_polarization` evaluates this closed form, switching to the power series of the logarithm for `Q² < 0.1m²`, where the bracket is a small difference of large terms. Its two limits are the point.

- **`Q ≫ m`.** `ln(1 + x(1 − x)Q²/m²) ≈ ln(Q²/m²) + ln(x(1 − x))`, and with `∫x(1 − x)dx = 1/6` and `∫x(1 − x)ln(x(1 − x))dx = −5/18` (Exercise 11.12),

      Π̂(−Q²) ≈ (α/3π) N_c Q_f² [ln(Q²/m²) − 5/3].

  The regulator's `ln Λ²` has become `ln Q²`, with coefficient `(α/3π)N_cQ_f²`: the bubble's `1/16π²` times `e²` and the trace factors. The bare leading log is `qft.vacuum_polarization_leading_log`.
- **`Q ≪ m`.** `ln(1 + y) ≈ y` and `6∫x²(1 − x)²dx = 1/5` give `Π̂(−Q²) ≈ (α/15π)N_cQ_f² Q²/m²`. Multiplied by the propagator's `1/Q²` this is a constant, a contact interaction: the Uehling term of the next topic.

**Example 11.14** (The electron loop from 100 keV to the Z). The program compares the closed form with quadrature of the Feynman-parameter integral at four momenta, and prints the leading log with and without the `−5/3`:

{{OUT 11.14}}

Closed form and quadrature agree to eight digits at every scale. The leading log is useless near and below `Q ≈ 2m_e`, and below `Q = m_e` it has the wrong sign, since `ln(Q²/m²) < 0` while the exact integrand is positive. At 1 GeV and above, the form with `−5/3` matches the exact result to the printed digits (the difference is `1.2 × 10⁻⁹` at 1 GeV, of order `(m²/Q²)ln(Q²/m²)`). Between 100 keV and the Z the effect grows from `6 × 10⁻⁶` to `1.7 × 10⁻²`.

#### The Uehling Potential

The static potential of a nucleus of charge `Ze` is the Fourier transform of the photon propagator at `q⁰ = 0`:

    Ṽ(q) = −Ze²/(|q|²(1 − Π̂(−|q|²))) ≈ −(Ze²/|q|²)(1 + Π̂(−|q|²)).

For `|q| ≪ m` the correction is the constant `−Ze²α/(15πm²) = −4Zα²/(15m²)`, whose transform is a delta function:

    V(r) ≈ −Zα/r − (4Zα²/(15m²)) δ³(r).

Beyond the Compton wavelength `1/m` the potential is Coulomb's with the measured `α`; inside it the charge looks larger, and the delta function summarizes that extra attraction for a probe whose wave function barely changes over `1/m`. The full radial form, the **Uehling potential** (Uehling 1935), follows from the dispersion relation of [§11.3.3](#1133-the-running-coupling):

    V(r) = −(Zα/r)[1 + (2α/3π) ∫₁^∞du (1 + 1/(2u²)) (√(u² − 1)/u²) e^{−2mur}].

Each `u` is a Yukawa potential of range `1/(2mu)`, the range of a virtual pair of mass `2mu`.

In hydrogen the delta function shifts only `s` states, with `|ψ_{nS}(0)|² = (Zαm)³/(πn³)`:

    ΔE_{nS} = −4α(Zα)⁴m/(15πn³).

The advanced quantum mechanics book, §9.4.2, wrote Bethe's Lamb-shift estimate as `(4α⁵mc²/3πn³)[ln(α⁻²) − ln(k₀/Ry) + 19/30]`, with `19/30 = 5/6 − 1/5`. The `−1/5` is this term. Vacuum polarization lowers `s` levels, opposite to the dominant self-energy, because it strengthens the attraction at short distance.

**Example 11.15** (The Uehling potential and the 2S level). The program checks that the `u`-integral weighted for a delta function gives the strength `2/5` (so that `(2α/3π)·4π·(2/5)/(4m²) = 4α/(15m²)`), then evaluates the contact shift of hydrogen's 2S level and the expectation value of the full potential by quadrature:

{{OUT 11.15}}

The contact term gives `−27.129 MHz`, one fifth of the 135.644 MHz prefactor of Bethe's formula. The full potential gives 0.9% less, because the 2S wave function varies slightly over the range `1/2m` of the potential, a correction of relative order `Zα`; the known next term of the `Zα` expansion predicts the ratio `1 − (25π/64)α = 0.99104`, within `7 × 10⁻⁵` of the computed 0.99110. The measured 1057.8 MHz Lamb shift is dominated by the self-energy, but its 27 MHz of vacuum polarization was early evidence that the vacuum polarizes.

#### Exercises

**Exercise 11.11.** Expand `Π̂(−Q²)` for `Q ≪ m` to show that the leading term is `αQ²/(15πm²)`, find the next term, and evaluate the ratio of the exact `Π̂` to the leading term at `Q = 10⁻⁵ GeV`.

<details><summary>Answer</summary>

`ln(1 + y) ≈ y − y²/2` with `y = x(1 − x)Q²/m²`, and `∫x²(1 − x)² = 1/30`, `∫x³(1 − x)³ = 1/140`, give `Π̂ = (2α/π)[Q²/(30m²) − Q⁴/(280m⁴)] = αQ²/(15πm²)[1 − (3/28)Q²/m² + …]`. At `Q = 10⁻⁵ GeV ≈ 0.02m_e` the ratio is 0.99996, as `qft.vacuum_polarization` confirms.

</details>

**Exercise 11.12.** Show that `∫₀¹x(1 − x)ln(x(1 − x))dx = −5/18`, and hence derive the `−5/3` of the large-`Q` limit.

<details><summary>Answer</summary>

By symmetry the integral is `2∫x(1 − x)ln x dx`, and `∫₀¹xⁿ ln x dx = −1/(n + 1)²` gives `2(−1/4 + 1/9) = −5/18`. Then `(2α/π)[(1/6)ln(Q²/m²) − 5/18] = (α/3π)[ln(Q²/m²) − 5/3]`. The program evaluates the integral as −0.2777777778.

</details>

### 11.3.3 The Running Coupling

Summing `Π̂` over all charged fermions gives the strength of electromagnetism at any momentum transfer.

#### Screening and α(Q²)

The coupling that multiplies `1/Q²` in every photon exchange at spacelike momentum transfer `Q` is

    α(Q²) = α/(1 − Σ_f Π̂_f(−Q²)) ≈ α/(1 − (α/3π) Σ_f N_c Q_f² ln(Q²/m_f²)).

It grows with `Q`, in the picture of Gell-Mann and Low (1954). A charge polarizes the virtual pairs around it, attracting opposite charges, so a cloud of opposite charge surrounds it. Seen from far away (`Q ≪ m_f`) the cloud screens part of the charge, leaving the `1/137.036` of atomic physics. A probe at shorter distances penetrates the cloud and sees more of the charge, like an ion seen through a solvent that cannot come closer than a molecular radius. Each fermion contributes only above `Q ≈ m_f`, where its pairs are light enough to respond at that resolution. The course function `qft.alpha_running` implements the formula:

```python
def alpha_running(q, fermions=None, leading_log=True, alpha=ALPHA):
    if fermions is None:
        fermions = [(mass, -1.0, 1) for mass in LEPTON_MASSES_GEV.values()]
    pol = vacuum_polarization_leading_log if leading_log else vacuum_polarization
    total = sum(pol(q, mf, qf, nc, alpha) for mf, qf, nc in fermions)
    return alpha / (1 - total)
```

By default it takes the three charged leptons, with the leading log or the full one-loop `Π̂`.

**Example 11.16** (Running to the Z with lepton loops). The program evaluates `1/α` at `Q = M_Z = 91.1876 GeV` with the electron alone and with all three leptons, at leading log and at one loop, checking each by hand or by quadrature:

{{OUT 11.16}}

The electron alone takes `1/α` from 137.036 to 134.65; the leading log, 134.47, misses the `−5/3` term, `5/(9π) ≈ 0.18`. The muon and tau bring it to 132.73. The one-loop value is the leading log plus `3 × (5/3)/(3π) = 0.531` to within `2.5 × 10⁻⁴`: at `M_Z/m_τ ≈ 51` the tau's `−5/3` limit is not yet exact. Each lepton lowers `1/α` by `Π̂_f/α`, and the electron, with the largest logarithm, lowers it most: by 2.39, against 1.26 for the muon and 0.66 for the tau.

#### The Dispersion Relation

A second route to `Π̂` needs no Feynman parameters and works even when the loop cannot be computed. `Π̂(q²)` is analytic except along the real axis above `q² = 4m²`, where the virtual photon can become a real pair. There its imaginary part is fixed by unitarity, through the optical theorem, by the rate for `γ* → f f̄`, and so by the cross section `σ(e⁺e⁻ → f f̄)`. Cauchy's theorem applied to `Π̂(q²)/q²` on a contour wrapping the cut gives

    Π̂(−Q²) = (αQ²/3π) ∫_{4m²}^∞ ds R(s)/(s(s + Q²)),

with `R(s) = σ(e⁺e⁻ → f f̄)/σ_pt` the ratio to the point-like cross section `σ_pt = 4πα²/(3s)` of [§9.3.1](09-qed-tree-level.md#931-the-cross-section), and `|Im Π̂(s)| = (α/3)R(s)`. For leptons, the massive cross section of [§9.3.3](09-qed-tree-level.md#933-threshold), `σ_ptβ(3 − β²)/2`, gives

    R_ℓ(s) = β(3 − β²)/2 = (1 + 2m²/s)√(1 − 4m²/s),    β = √(1 − 4m²/s).

The spacelike photon is a superposition of virtual states of every invariant mass `√s`, weighted by how strongly it couples to pairs of that mass, which is what `R(s)` measures. Heavy pairs (`s ≫ Q²`) contribute `∝ Q²/s²`, little; light pairs contribute `∝ 1/s`, whose integral is the logarithm.

**Example 11.17** (The dispersion relation). The program evaluates the dispersion integral with `R_ℓ(s)` and compares with `qft.vacuum_polarization` for the electron at 1 MeV and at the Z, and for the muon and tau at the Z:

{{OUT 11.17}}

The routes agree to nine digits for every lepton and scale, although the dispersion integral knows only the threshold factor of the cross section of [§9.3.3](09-qed-tree-level.md#933-threshold). When a loop cannot be calculated, one can measure `R(s)` and integrate.

#### Where It Fails: Leptons Alone

The measured coupling at the Z is `1/α(M_Z) ≈ 128.9`, not 132.73. Write `α(Q²) = α/(1 − Δα)`.

**Example 11.18** (What the leptons leave to the hadrons). The program prints each lepton's `Π̂` at the Z, their sum `Δα_lep`, and the hadronic part the measured value then requires:

{{OUT 11.18}}

The leptons give `Δα_lep = 0.03142`; the measurement needs `Δα_had = 0.0279` more, from hadronic vacuum polarization. A quark loop is the same diagram with `N_c = 3` and `Q_f = 2/3` or `−1/3`, but its `ln(Q²/m_q²)` needs a quark mass, and confined quarks have no pole mass; worse, below 1–2 GeV, where the logarithm gets much of its weight, the strong interaction is not weak enough for perturbation theory. Exercise 11.14 shows the perturbative answer swinging by half with the choice of masses. The dispersion relation is the way out. It needs only `R(s)`, which for hadrons is measured: the ratio of [§9.4.1](09-qed-tree-level.md#941-the-parton-model-r), approaching `N_cΣQ_q²` (2 with u, d, s; 10/3 with c; 11/3 with b) at high energy and dominated by the ρ, ω and φ resonances at low energy. Dispersion analyses of the measured `R(s)` agree with the 0.028 inferred here, and [Chapter 12](12-symmetry-breaking.md) uses `α(M_Z) = 1/128.9` to predict the W mass. Where perturbation theory cannot supply a number, unitarity and analyticity tie it to a measurement.

#### Exercises

**Exercise 11.13.** Compute `1/α` at `Q = 10 GeV` from the three lepton loops at one loop.

<details><summary>Answer</summary>

`1/qft.alpha_running(10.0, leading_log=False)` gives 134.120, which the program confirms by quadrature of the three Feynman-parameter integrals. From 10 GeV to the Z each fully active lepton lowers `1/α` by a further `ln(M_Z²/(10 GeV)²)/3π = 0.47`.

</details>

**Exercise 11.14.** Put the five light quarks into the leading-log formula with `N_c = 3`, first with "constituent" masses `(0.3, 0.3, 0.5, 1.5, 4.5)` GeV for u, d, s, c, b, then with "current" masses `(0.0022, 0.0047, 0.095, 1.27, 4.18)` GeV. Compare with the 0.028 needed.

<details><summary>Answer</summary>

`Δα_had = (α/3π)Σ_q 3Q_q² ln(M_Z²/m_q²)`, or `1 − α/qft.alpha_running(qft.M_Z_GEV, quarks)` with `quarks = [(m, Q, 3), …]`, gives 0.0275 with constituent masses, close to the data, and 0.0410 with current masses. The perturbative quark loop has no predictive power here: the answer is whatever mass one assumes. The constituent masses happen to work because they put the effective threshold near where hadron production really sets in.

</details>
