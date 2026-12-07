
## 11.4 The Vertex: g − 2 and Soft Photons

The third primitive divergence is the vertex. By the Ward identity its divergent part cancels against the electron's wave-function renormalization, so every particle's charge is renormalized the same way, by the photon's `Π(0)` alone; that is why an electron and a proton, with very different strong interactions, have exactly opposite charges. What remains of the vertex is finite and measurable: the anomalous magnetic moment, and, at low photon momenta, an infrared divergence that teaches what an experiment can observe.

### 11.4.1 The Anomalous Magnetic Moment

The Dirac equation predicts `g = 2`, as the advanced quantum mechanics book, §12.3.1, derived from its non-relativistic limit. Experiments in the late 1940s found `g` slightly above 2, and Schwinger (1948) computed the difference from the one-loop vertex; the same book, §12.4.3, quoted his result and the two-loop term, and this section derives the first and follows the series to four loops. Today the electron's `g` is the most precisely measured and most precisely predicted property of an elementary particle.

#### Form Factors and the Gordon Identity

Between on-shell spinors, the full vertex `−ieΓ^μ(p′, p)` for an electron going from `p` to `p′ = p + q` can contain only `γ^μ`, `(p + p′)^μ` and `q^μ`. The Ward identity forbids `q^μ`, and the **Gordon identity**

    ū(p′)γ^μu(p) = ū(p′)[(p + p′)^μ/(2m) + iσ^{μν}q_ν/(2m)]u(p),    σ^{μν} = (i/2)[γ^μ, γ^ν],

trades `(p + p′)^μ` for `σ^{μν}q_ν`. So

    Γ^μ = γ^μF₁(q²) + (iσ^{μν}q_ν/2m) F₂(q²),

with two **form factors**; at tree level `F₁ = 1`, `F₂ = 0`. The Gordon identity splits the Dirac current into a convection part, the current of a spinless charge, and a spin part, the magnetization current of a dipole. Applying it to the `γ^μF₁` term,

    Γ^μ = (p + p′)^μ F₁/(2m) + (iσ^{μν}q_ν/2m)(F₁ + F₂).

In a static magnetic field the spin term becomes, in the non-relativistic limit (`ū…u → 2mχ†…χ`), `−μ·B` with `μ = (e/m)(F₁(0) + F₂(0))S`. `F₁(0)` multiplies the coupling to a constant potential, which measures the charge, so `F₁(0) = 1` after renormalization at every order. Comparing with `μ = g(e/2m)S`,

    g = 2[F₁(0) + F₂(0)] = 2 + 2F₂(0),    a ≡ (g − 2)/2 = F₂(0).

**Example 11.19** (The Gordon identity). The program checks the identity with the course's `qft.dirac_spinor_u` (normalized to `ūu = 2m`) for four random pairs of on-shell momenta, all spin combinations and all components:

{{OUT 11.19}}

The identity is exact on shell and fails off shell, since its proof uses `p̸u(p) = mu(p)` on both sides; that is why the form factors are defined between spinors.

#### Schwinger's α/2π

The one-loop correction is a photon exchanged across the vertex:

    ū(p′)δΓ^μu(p) = ∫d⁴k/(2π)⁴ (−ig_{νρ}/((k − p)² + iε)) ū(p′)(−ieγ^ν) (i(k̸′ + m)/(k′² − m²)) γ^μ (i(k̸ + m)/(k² − m²)) (−ieγ^ρ)u(p),

with `k′ = k + q`. The three-parameter identity of Example 11.13, with `x`, `y` for the electron propagators and `z` for the photon, merges the denominators; the shift `ℓ = k + yq − zp` completes the square with

    Δ = −xyq² + (1 − z)²m².

After the shift, symmetric integration and the Gordon identity, the long numerator sorts into a `γ^μ` part and a `σ^{μν}q_ν` part. The `γ^μ` part carries the ultraviolet logarithm, which cancels against wave-function renormalization, and an infrared divergence ([§11.4.2](#1142-infrared-divergences)). The `σ^{μν}q_ν` part already carries a power of external momentum, so its integrand has one power of `ℓ` fewer: `D = −1`, convergent. Its `ℓ` integral is `∝ 1/Δ`:

    F₂(q²) = (α/2π) ∫₀¹dx dy dz δ(x + y + z − 1) 2m²z(1 − z)/Δ.

At `q² = 0`, `Δ = (1 − z)²m²`, and the `x`, `y` integral at fixed `z` is the length `1 − z` of the line `x + y = 1 − z`:

    F₂(0) = (α/2π) ∫₀¹dz (1 − z)·2z(1 − z)/(1 − z)² = (α/π) ∫₀¹ z dz = α/2π.

This is Schwinger's result (Schwinger 1948), `a_e = α/2π = 0.0011614`. It converges because a magnetic moment measures the size of the electron's cloud of virtual photons, set by `1/m`, not what happens at short distances. At spacelike `q² = −Q²` the substitution `x = (1 − z)ξ` separates the parameters, `Δ = (1 − z)²[m² + ξ(1 − ξ)Q²]`, the `z` integral gives 1, and

    F₂(−Q²) = (α/2π) ∫₀¹dξ 1/(1 + ξ(1 − ξ)Q²/m²) = (α/2π)(2m²/(Q²β)) ln((β + 1)/(β − 1)),

with the same `β = √(1 + 4m²/Q²)` as in the vacuum polarization.

**Example 11.20** (Schwinger's form factor). The program evaluates the two-dimensional Feynman-parameter integral by quadrature and compares with the closed form at `Q/m = 0`, 1 and 10:

{{OUT 11.20}}

At `Q = 0` both give exactly 1 in units of `α/2π`. The form factor falls to 86% at `Q = m` and to 9% at `Q = 10m`: the anomalous moment is a long-distance property, and a probe that resolves distances below the Compton wavelength sees less of it (Exercise 11.16).

#### Four Loops Against Experiment

The QED series is written in powers of `α/π`:

    a_e = Σ Cₙ(α/π)ⁿ + (terms in m_e/m_μ, m_e/m_τ) + (hadronic, weak).

The mass-independent coefficients are `C₁ = ½` (Schwinger 1948); `C₂ = 197/144 + π²/12 − (π²/2)ln 2 + (3/4)ζ(3) = −0.328479`, from seven two-loop diagrams (Petermann 1957; Sommerfield 1957); `C₃ = 1.181241`, from 72 three-loop diagrams, known analytically (Laporta and Remiddi 1996); and `C₄ = −1.912246`, from 891 four-loop diagrams, computed numerically to over a thousand digits (Laporta 2017). The course provides `qft.electron_anomaly_c2` and the partial sums `qft.electron_anomaly_qed(order)`.

A heavier lepton enters first at two loops, as a vacuum-polarization loop on the vertex's internal photon. The dispersion relation of [§11.3.3](#1133-the-running-coupling) writes the dressed photon as a superposition of massive photons weighted by `R(s)`, and a photon of mass `M` gives `(α/π)∫₀¹dx x²(1 − x)/(x² + (1 − x)M²/m²)`. Combining the two integrals,

    a^{VP} = (α/π) ∫₀¹dx (1 − x) Π̂(−x²m²/(1 − x)),

with the loop's `Π̂` at the spacelike `Q² = x²m²/(1 − x)`. For a heavy loop the Uehling limit applies and gives `(α/π)(α/15π)(m²/M²)∫x²dx = (1/45)(m/M)²(α/π)²`, the course's `qft.electron_anomaly_heavy_vp`. A heavy particle decouples like `1/M²`.

**Example 11.21** (Four loops against experiment). The program prints the partial sums against the measured `a_e = 0.00115965218046` (Fan et al. 2023; CODATA 2022), checks `C₂` against its literature value, evaluates the muon insertion exactly and in its `1/45` limit, and forms the remainder:

{{OUT 11.21}}

The first three orders each gain about two digits; the fourth gains one, because by then mass-dependent terms dominate the residual. The exact muon insertion reproduces the literature coefficient `5.19738676 × 10⁻⁷`, and the `1/45` limit is within 0.01% of it. After four loops and the muon and tau insertions, theory and measurement differ by `2.08 × 10⁻¹²`, 1.8 parts per billion, the size of the hadronic and five-loop terms that this chapter does not compute.

CODATA's `α` is partly fitted to `a_e` itself, so this is a consistency check. The independent test takes `α` from atom recoil (a caesium or rubidium atom absorbing a photon measures `h/m_atom`), and then tests QED at a part in `10¹⁰`.

#### Exercises

**Exercise 11.15.** For the muon, the electron loop is a *light* insertion. Evaluate the insertion formula with `m = m_μ` and the electron loop, and compare with the leading terms `(1/3)ln(m_μ/m_e) − 25/36`. Why is the result so much larger than for the electron?

<details><summary>Answer</summary>

The integral gives `1.0942583(α/π)²`, the literature value. The leading terms give 1.0827551; the next, `(π²/4)(m_e/m_μ) = 0.0119`, brings it to 1.0947, and the rest is of order `(m_e/m_μ)² ln(m_μ/m_e)`. Between `m_e` and `m_μ` the coupling runs, as in [§11.3.3](#1133-the-running-coupling), and the muon's vertex samples the stronger short-distance coupling, hence the logarithm. Conversely a heavy particle of mass `M` affects `a_ℓ` as `(m_ℓ/M)²`, so the muon's anomaly is `(m_μ/m_e)² ≈ 43,000` times more sensitive to new heavy particles than the electron's.

</details>

**Exercise 11.16.** Show that for `Q ≫ m`, `F₂(−Q²) ≈ (α/π)(m²/Q²)ln(Q²/m²)`, and evaluate the ratio of the exact form factor to this form at `Q = 100m`.

<details><summary>Answer</summary>

For `τ = Q²/m² ≫ 1`, `β ≈ 1 + 2/τ`, so `(β + 1)/(β − 1) ≈ τ` and `F₂ ≈ (α/2π)(2/τ)ln τ`. The program finds the ratio 0.99982 at `Q = 100m`. The anomalous moment fades at short distances just as the Uehling term grows: both say that the cloud of virtual particles has a size of order `1/m`.

</details>

### 11.4.2 Infrared Divergences

Ultraviolet divergences come from large loop momenta. A second kind comes from photons of very low energy. Renormalization does not cure them; asking a question an experiment can answer does.

#### Soft Photons and the Bloch–Nordsieck Cancellation

With a massless photon, the vertex's `Δ = −xyq² + (1 − z)²m²` vanishes at `z = 1`, where the photon carries all the weight, and `F₁(q²)` diverges logarithmically there, from virtual photons of vanishing energy. A small photon mass `μ_γ` adds `zμ_γ²` to `Δ`, and for `−q² ≫ m²`

    dσ_virtual = dσ₀ [1 − (α/π) ln(−q²/m²) ln(−q²/μ_γ²) + …].

A photon mass is not physical, and neither is the elastic cross section (Bloch and Nordsieck 1937). A scattered electron can emit a photon too soft to detect, and every detector has a finite resolution `E_ℓ`. The rate for emitting such a photon diverges with the opposite sign,

    dσ_real(ω < E_ℓ) = dσ₀ (α/π) ln(−q²/m²) ln(E_ℓ²/μ_γ²),

and the measured sum is finite:

    dσ_obs = dσ₀ [1 − (α/π) ln(−q²/m²) ln(−q²/E_ℓ²) + …].

The cancellation is no accident. Soft emission from a charged line factorizes: the amplitude with an extra photon of momentum `k` is the one without it times `e(p′·ε/p′·k − p·ε/p·k)`, which depends only on the external momenta. Soft photons cannot resolve the collision, only that a charge changed velocity; virtual and real soft photons are governed by the same factor, and unitarity forces their divergences to cancel.

**Example 11.22** (The photon mass cancels). For an electron scattered with `−q² = (10 GeV)²` and resolution `E_ℓ = 1 GeV`, the program evaluates the leading-log virtual and real factors for three photon masses:

{{OUT 11.22}}

Each piece depends strongly on `μ_γ` and becomes absurd as `μ_γ → 0`: the virtual factor turns negative and the soft "probability" exceeds one. Their sum, 0.788591, is the same for every photon mass. Like a census, the answer depends on where the city limits are drawn (the resolution), not on the map's grid (the regulator).

#### The Sudakov Double Logarithm

The observable correction is a *double logarithm*, first studied by Sudakov: one logarithm from soft photons (energies between `E_ℓ` and `Q`), the other from collinear ones (angles between `m/E` and 1). Both are large at high energy, and their product can make a correction of order `α` larger than one.

**Example 11.23** (The size of the Sudakov logarithm). The program evaluates the correction for three momentum transfers and resolutions, with its exponential:

{{OUT 11.23}}

At `−q² = 100 GeV²` and 1 GeV resolution the correction is 21%; at 100 MeV resolution, 42%; at `−q² = 10⁴ GeV²`, 78%. A first-order correction of 78% means perturbation theory in `α` has broken down for this observable, though `α` is small. The cure is to sum the double logarithms to all orders: for independent soft emissions the leading terms exponentiate (Yennie, Frautschi and Suura 1961), `1 − L → e^{−L}`, so the probability of no hard photon falls to 46%, not 22%. In every gauge theory, exclusive cross sections are suppressed at high energy; inclusive ones behave well.

#### Radiation from the Beams

In `e⁺e⁻` collisions the beams themselves radiate. Squaring the soft factor of the two beams and summing over polarizations, the probability for a photon of energy `ω` in the direction `n̂` is

    dP = (α/4π²) (dω/ω) dΩ [2p₁·p₂/((p₁·n)(p₂·n)) − m²/(p₁·n)² − m²/(p₂·n)²],    n = (1, n̂).

With beam energy `E` and velocity `v`, `p₁·n = E(1 − v cos θ)`, `p₂·n = E(1 + v cos θ)`, `p₁·p₂ = E²(1 + v²)`. The first term integrates to `2(1 + v²)·2π·(1/v)ln((1 + v)/(1 − v)) ≈ 8π ln(s/m²)`, since `(1 + v)/(1 − v) ≈ 4E²/m² = s/m²`; it comes from narrow cones of width `m/E` around the beams, the collinear logarithm. Each mass term gives `2π(m²/E²)·2/(1 − v²) = 4π`. So

    dP = β dω/ω,    β = (2α/π)[ln(s/m_e²) − 1],

the **radiator**, the emission probability per unit of `ln ω`, evaluated by `qft.isr_radiator`.

**Example 11.24** (Radiation from the beams). The program checks the radiator against numerical integration of the angular factor at the φ factory, the B factories and the Z pole:

{{OUT 11.24}}

Closed form and angular integral agree to six digits. The radiator grows only logarithmically, from 0.066 at 1 GeV to 0.108 at the Z, because the electron mass enters only through the collinear logarithm. Every measured `e⁺e⁻` cross section must be corrected for this initial-state radiation, which lowers the effective collision energy.

#### Exercises

**Exercise 11.17.** Compute the beam radiator `β` at `√s = 10.58 GeV`. Roughly what fraction of events radiate a photon with `1% < ω/E < 10%`?

<details><summary>Answer</summary>

`qft.isr_radiator(10.58)` gives `β = 0.0877`, and `P ≈ β∫dω/ω = β ln 10 = 0.202` over the decade: one event in five. This is a first-order estimate; Exercise 11.18 refines it.

</details>

**Exercise 11.18.** Summing independent soft emissions to all orders (to leading-log accuracy), the fraction `x` of the beam energy radiated has the distribution `βx^{β−1}dx`. Check its normalization, and compute the fraction of events with `0.01 < x < 0.1` at `√s = 10.58 GeV`. Why does it differ from the first-order estimate? What happens as the resolution goes to zero?

<details><summary>Answer</summary>

`∫₀¹βx^{β−1}dx = 1`. The fraction is `0.1^β − 0.01^β = 0.149`, against 0.202 at first order: with `β ln(1/0.01) = 0.40` not small, multiple emission matters, and the first-order formula ignores events whose radiated energy went elsewhere. A fraction `0.01^β = 0.668` radiates less than 1% in total. As the resolution `x → 0`, `x^β → 0`: the probability of radiating nothing at all vanishes. Every deflection of a charge emits infinitely many soft photons with finite total energy, so only cross sections inclusive of radiation below a resolution are physical. Classically, a sudden kick radiates a flat energy spectrum at low frequency, so the photon number per unit frequency goes as `1/ω`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- J. Schwinger, *On Quantum-Electrodynamics and the Magnetic Moment of the Electron*, Physical Review, 1948.
- E. A. Uehling, *Polarization Effects in the Positron Theory*, Physical Review, 1935.
- G. 't Hooft and M. Veltman, *Regularization and renormalization of gauge fields*, Nuclear Physics B, 1972.
- M. Gell-Mann and F. E. Low, *Quantum Electrodynamics at Small Distances*, Physical Review, 1954.
- F. Bloch and A. Nordsieck, *Note on the Radiation Field of the Electron*, Physical Review, 1937.
- D. R. Yennie, S. C. Frautschi and H. Suura, *The infrared divergence phenomena and high-energy processes*, Annals of Physics, 1961.
- S. Laporta, *High-precision calculation of the 4-loop contribution to the electron g-2 in QED*, Physics Letters B, 2017.
