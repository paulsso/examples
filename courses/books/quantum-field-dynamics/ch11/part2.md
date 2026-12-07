
## 11.2 Anomalies in Nature

An anomaly in a *global* symmetry is a prediction; an anomaly in a *gauge* symmetry is a contradiction. The axial isospin current of the light quarks is not gauged, and its anomaly fixes the rate of `π⁰ → γγ` with no free parameter. The currents of the Standard Model's gauge fields are gauged, and their anomalies must cancel among the fermions of each generation, which they do only for the charges nature uses.

### 11.2.1 The Neutral Pion Counts Colours

The neutral pion lives about `8.4 × 10⁻¹⁷` s and decays into two photons 98.8% of the time. Before the anomaly was understood, current algebra predicted that this decay should be strongly suppressed.

#### Current Algebra and the Sutherland–Veltman Puzzle

The pions are the pseudo-Goldstone bosons of the chiral symmetry of QCD with light `u` and `d` quarks (the quantum field theory book, §12.2.2). The broken currents are the axial isospin currents `j⁵^{μa} = q̄γ^μγ⁵(τ^a/2)q`, `q = (u, d)`, and the amplitude with which they create pions defines the *pion decay constant*:

    ⟨0| j⁵^{μa}(x) |π^b(p)⟩ = i f_π p^μ δ^{ab} e^{−ip·x},     f_π ≈ 92 MeV.

Its divergence, `f_π m_π²`, vanishes in the chiral limit: the axial current is "partially conserved" (PCAC). The other convention in use, the Particle Data Group's, is `f_π√2 ≈ 130` MeV.

Lorentz invariance, parity (the pion is a pseudoscalar) and gauge invariance allow one form for the decay amplitude,

    𝓜 = g ε^{μνρσ} ε₁*_μ ε₂*_ν k₁_ρ k₂_σ,

with `g` of dimension 1/mass: each photon enters through its field strength, and the `ε` tensor makes the pair a pseudoscalar. Sutherland and Veltman (1967) showed that a conserved axial current would force `g → 0` in the chiral limit, since the two powers of momentum in the field strengths leave no room for a pion pole to survive. The pion would be nearly stable against this decay. It is not.

The anomaly resolves the puzzle. Summed over the quarks in the loop, with their colours and charges `Q_q e`,

    ∂_μ j⁵^{μ3} = f_π m_π² π³ + N_c Tr[(τ³/2) Q²] (e²/2π²) E·B,     N_c Tr[(τ³/2)Q²] = (N_c/2)(Q_u² − Q_d²) = N_c/6.

(For the current `ūγ^μγ⁵u − d̄γ^μγ⁵d` without the ½ the factor is `N_c(Q_u² − Q_d²) = N_c/3`.) In the chiral limit only the anomaly remains, and matching the pion pole to it gives

    g = α N_c / (3π f_π),     Γ(π⁰ → γγ) = g² m_π³ / 64π = (α² m_π³ / 64π³ f_π²) (N_c/3)².

The whole decay is anomaly, with no free parameter and a rate quadratic in `N_c`.

**Example 11.9** (The colour factor and the two-photon amplitude). The program computes the colour factor in fractions, sums `|ε^{μνρσ}ε₁_με₂_νk₁_ρk₂_σ|²` over linear polarizations of back-to-back photons, and converts to a width with phase space `1/8π`, flux `1/2m` and ½ for identical photons:

@@OUT 11.9@@

Only perpendicular polarizations contribute, each with `|𝓜/g| = m²/2`, so `Γ = ½ · (1/2m) · (1/8π) · g²m⁴/2 = g²m³/64π`, the closed form of `pi0_two_photon_width`.

#### The Width Against Experiment

`pi0_two_photon_width(n_c, f_pi, m_pi, alpha)` evaluates the formula with `m_π⁰ = 134.9768` MeV, `f_π = 92.1` MeV and `α` from CODATA 2022, vectorized in `n_c`:

```python
anomaly = np.asarray(n_c, dtype=float) * (Fraction(4, 9) - Fraction(1, 9)).__float__()
width_mev = alpha**2 * m_pi**3 / (64 * np.pi**3 * f_pi**2) * anomaly**2
return width_mev * 1e6
```

**Example 11.10** (The width against the number of colours). The PrimEx-II experiment measured `7.80 ± 0.12` eV (Larin et al. 2020), by producing pions from photons in the Coulomb field of a nucleus:

@@OUT 11.10@@

Three colours give 7.78 eV, 0.17 errors from the measurement; every other `N_c` is excluded by more than 36 errors. The partial lifetime `ħ/Γ` is `8.46 × 10⁻¹⁷` s, and the 1.2% of decays to `e⁺e⁻γ` make the total lifetime correspondingly shorter. The strong dynamics enters only through `f_π`, measured independently in `π⁺ → μ⁺ν`.

#### Exercises

**Exercise 11.9.** Recompute `Γ(π⁰ → γγ)` with `f_π = 130.2/√2` MeV and show that `Γ ∝ 1/f_π²`.

<details><summary>Answer</summary>

`130.2/√2 = 92.065` MeV and `Γ = 7.7855` eV, larger by `(92.1/92.065)² = 1.000754`, a difference well inside the 1.5% measurement.

</details>

**Exercise 11.10.** Evaluate the width with the charged-pion mass 139.57039 MeV and explain why it scales as `m_π³`.

<details><summary>Answer</summary>

`Γ = 8.6013` eV. The coupling `g` has dimension 1/mass, `|𝓜|² ∝ g²m⁴`, and dividing by the flux `2m` leaves `g²m³`.

</details>

**Exercise 11.11.** Why must the `π⁰γγ` amplitude contain the `ε` tensor, while a scalar `σ → γγ` would use `F_μνF^{μν}`?

<details><summary>Answer</summary>

`F_μνF^{μν} = 2(B² − E²)` is parity even and couples to scalars; `F_μνF̃^{μν} = −4E·B` is parity odd and couples to pseudoscalars. A scalar decays to parallel linear polarizations, a pseudoscalar to perpendicular ones, which is why only perpendicular pairs contributed in Example 11.9.

</details>

### 11.2.2 Gauge Anomalies Must Cancel

Had the isospin current been gauged, the same equation would mean that a gauge symmetry fails at one loop, and that is fatal.

#### The Anomaly Coefficient of a Gauge Group

If a gauge current is anomalous, the effective action changes under a gauge transformation by `∫α^a∂_μ⟨J^{μa}⟩ ≠ 0`. The Ward identities fail, the BRST charge of [§9.3.1](09-gauge-theories.md#931-the-brst-transformation) is no longer conserved, the unphysical polarizations stop decoupling and unitarity is lost; renormalizability goes with it (Gross and Jackiw 1972). To state the condition, write every fermion as a left-handed Weyl field: a right-handed field is the conjugate of a left-handed one in the conjugate representation, with generators `−T*`. The triangle of three gauge currents is proportional to

    A^{abc} = Σ_{left-handed Weyl fields} Tr(T^a {T^b, T^c}),

symmetrized by the two orientations of the loop, and it must vanish for every triple. A representation equivalent to its conjugate contributes `A = −A* = −A`, that is nothing. The SU(2) doublet is pseudo-real (`σ₂Tσ₂ = −T*`), so SU(2) has no cubic anomaly. The SU(3) triplet has `Tr(T^a{T^b, T^c}) = ½d^{abc}`, with the symmetric `d`-symbols of the Gell-Mann matrices, and the antitriplet the opposite sign.

**Example 11.11** (The anomaly coefficient of a gauge group). The program evaluates `A^{abc}` with `sun_generators(2)`, `gell_mann_matrices()/2` and their conjugates `−T*`:

@@OUT 11.11@@

The triplet gives `d₁₁₈/2 = 1/(2√3)` and `d₈₈₈/2 = −1/(2√3)`. QCD is safe because it is *vectorlike*: each flavour has a left-handed triplet (`q_L`) and a left-handed antitriplet (the conjugate of `q_R`), and they cancel. A Dirac fermion with a vector coupling never has a gauge anomaly; only theories that treat left and right differently, like the electroweak theory, have anything to check.

#### One Standard-Model Generation

One generation as left-handed Weyl fields, with SU(3) and SU(2) dimensions and hypercharge `Y` (`Q = T₃ + Y`), is the module's `SM_GENERATION`:

    Q (3, 2, 1/6),   u^c (3̄, 1, −2/3),   d^c (3̄, 1, 1/3),   L (1, 2, −1/2),   e^c (1, 1, 1).

`u^c`, `d^c`, `e^c` are the conjugates of the right-handed fields. The independent conditions are `ΣY³ = 0` (each field weighted by colours × SU(2) components); `ΣY = 0` (the triangle with two gravitons); `SU(3)²U(1)`, the sum of `Y` over coloured fields weighted by SU(2) dimension; `SU(2)²U(1)`, the sum of `Y` over doublets weighted by colours; and `SU(3)³`, triplets minus antitriplets. Triangles with one non-Abelian generator vanish because `Tr T^a = 0`. `sm_anomaly_sums(fields, n_c)` evaluates the five sums in exact `Fraction`s, with the number of doublets.

**Example 11.12** (One Standard-Model generation).

@@OUT 11.12@@

The cubic sum is `1/36 − 8/9 + 1/9 − 1/4 + 1 = 0`, a cancellation among five unrelated-looking numbers, and every other sum vanishes. The hypercharges were measured long before anyone checked; they could have failed.

#### Quarks Against Leptons, and the Global Anomaly

The quarks give `ΣY³ = −3/4` and the leptons `+3/4`; the quark contributions carry a factor `N_c` and the lepton ones do not. One more condition is invisible to triangles. Witten (1982) showed that an SU(2) gauge theory with an odd number of doublets is inconsistent: under a gauge transformation that cannot be deformed to the identity (`π₄(SU(2)) = ℤ₂`), a single doublet's fermion determinant changes sign, and the path integral cancels itself. The sign is the Pfaffian sign of [§1.4.2](01-path-integrals.md#142-determinants-propagators-and-pfaffians), which a determinant cannot see. One generation has `N_c + 1` doublets.

**Example 11.13** (Quarks against leptons, and the number of colours). The program splits the generation, then keeps the hypercharges and varies `N_c`:

@@OUT 11.13@@

`ΣY³ = (3 − N_c)/4` and `SU(2)²U(1) = (N_c − 3)/6`; the linear sums vanish for every `N_c`. Both nonzero conditions select `N_c = 3`, and Witten's excludes even `N_c`. With the observed hypercharges, quarks and leptons are consistent only together and only with three colours.

#### Charges Fixed by Consistency

Turn the question around: given `N_c`, which quark hypercharges make one generation anomaly free, with the lepton charges kept? The solution is

    Y_Q = 1/(2N_c),     Q_u = ½(1 + 1/N_c),     Q_d = ½(−1 + 1/N_c),

with `Y_{u^c} = −Q_u`, `Y_{d^c} = −Q_d`. Then `Q_u − Q_d = 1`, the `W` charge, and `N_c(Q_u + Q_d) = 1` is fixed by the leptons: the anomaly conditions tie the quark charges to the electron's, one explanation of why hydrogen is exactly neutral.

**Example 11.14** (Charges fixed by anomaly cancellation).

@@OUT 11.14@@

Every perturbative anomaly cancels for every `N_c`, and then `N_c(Q_u² − Q_d²) = N_c(Q_u − Q_d)(Q_u + Q_d) = 1`: in such a world the `π⁰` width would not count colours at all (Bär and Wiese 2001). What `Γ(π⁰ → γγ)` measures is `N_c(Q_u² − Q_d²)`, and it says "three" only together with the quark charges `2/3` and `−1/3`, which other measurements, deep-inelastic scattering among them, determine. Witten's condition still requires odd `N_c`.

#### Exercises

**Exercise 11.12.** Add a right-handed neutrino (`Y = 0`) to the generation. Do any sums change? Now gauge `B − L`, with charges `1/3, −1/3, −1/3, −1, +1` for `Q, u^c, d^c, L, e^c` and `+1` for `ν^c`, and evaluate `Σ(B − L)³` and `Σ(B − L)` with and without `ν^c`.

<details><summary>Answer</summary>

A singlet with `Y = 0` changes nothing. Without `ν^c`, `Σ(B − L)³ = 6/27 − 3/27 − 3/27 − 2 + 1 = −1` and `Σ(B − L) = 2 − 1 − 1 − 2 + 1 = −1`; with it both are 0. Gauged `B − L` requires a right-handed neutrino in every generation.

</details>

**Exercise 11.13.** For gauged `B − L`, evaluate `SU(2)²(B − L)` and `SU(3)²(B − L)` without `ν^c`.

<details><summary>Answer</summary>

`SU(2)²(B − L) = 3·(1/3) − 1 = 0` and `SU(3)²(B − L) = 2·(1/3) − 1/3 − 1/3 = 0`. Only the cubic and gravitational conditions need `ν^c`, a singlet of both non-Abelian groups.

</details>

**Exercise 11.14.** Show that adding a vectorlike pair of lepton doublets, `L′ (1, 2, −1/2)` and `L̄′ (1, 2, +1/2)`, keeps the theory consistent.

<details><summary>Answer</summary>

Every sum is odd in `Y`, so the pair cancels term by term: it is a Dirac doublet with a vector coupling. It adds two doublets, 4 → 6, still even.

</details>
