
## 10.2 The Klein–Nishina Formula

Klein and Nishina (1929) computed Compton scattering from Dirac's equation a year after it appeared, with the old perturbation theory and its negative-energy states. With the rules of [Chapter 9](09-qed-tree-level.md) the calculation fills a few pages, in three stages: write the two diagrams, sum over spins and polarizations, and convert the squared amplitude into a laboratory cross section. Each stage teaches something the one-diagram process of [Chapter 9](09-qed-tree-level.md) could not.

### 10.2.1 The Two Diagrams

At order `e²` the incoming photon is absorbed at one vertex and the outgoing photon emitted at another, with a virtual electron in between. There are exactly two orders in which this can happen.

#### Absorb First or Emit First

In the first diagram the electron absorbs the incoming photon, becoming a virtual electron of momentum `p + k`, and then emits the outgoing photon. In the second it emits first, becoming a virtual electron of momentum `p − k′`, and absorbs the incoming photon afterwards. The intermediate momentum squared is `(p + k)² = s` in the first, the *s-channel* diagram, and `(p − k′)² = u` in the second, the *u-channel* diagram. Wick's theorem ([§5.2](05-feynman-diagrams.md#52-wicks-theorem)) generates both from the same second-order term of the Dyson series, because the photon operators can contract with either vertex.

Read the fermion line backwards from its outgoing end, as in [§9.1.3](09-qed-tree-level.md#913-reading-a-diagram): `ū(p′)`, then vertices and propagator, then `u(p)`. The vertex is `−ieγ^μ`, the propagator `i(q̸ + m)/(q² − m²)`, an incoming photon gives `ε_μ(k)` and an outgoing one `ε*_ν(k′)`. Since `(−ie)² · i = −ie²`,

    M = −e² ε′*_ν ε_μ ū(p′) [ γ^ν(p̸ + k̸ + m)γ^μ/(2p·k) + γ^μ(p̸ − k̸′ + m)γ^ν/(−2p·k′) ] u(p).

The denominators follow from the mass shell, `(p + k)² − m² = 2p·k` and `(p − k′)² − m² = −2p·k′`, which are `2mω` and `−2mω′` in the rest frame. Neither vanishes: the intermediate electron is *virtual*, as Exercise 10.3 required. In the s-channel diagram the electron swallows a photon and spits out another; in the u-channel diagram it spits one out first, borrowing the energy, and repays the loan when the incoming photon arrives. The uncertainty principle permits either loan for a time of order `1/|q² − m²|`, so the farther off shell, the smaller the contribution.

**Example 10.6** (The two propagator denominators). The program builds the rest-frame momenta for `k = 1.957` (a 1 MeV photon) at 60°, with `m = 1`, evaluates both denominators with `qft.minkowski_dot`, and checks that `p′ = p + k − k′` is on its mass shell:

@@OUT 10.6@@

The u-channel electron is closer to its mass shell, so its propagator is larger: the outgoing photon is softer than the incoming one, and emitting it first costs less.

#### Gauge Invariance Needs Both Diagrams

[§8.3.2](08-photons.md#832-the-ward-identity) showed that an amplitude `M = ε_μM^μ` with an external photon obeys the *Ward identity* `k_μM^μ = 0`. Its origin is gauge invariance: `ε^μ` is defined only up to `ε^μ → ε^μ + ck^μ`, the momentum-space image of `A_μ → A_μ + ∂_μλ`, and a physical amplitude must not care. For Compton scattering we can verify it directly, and find that each diagram alone fails.

Replace `ε` by `k` in the s-channel term. With `(p̸ − m)u = 0`, `k̸p̸ = 2p·k − p̸k̸` and `k̸k̸ = k² = 0`,

    (p̸ + k̸ + m)k̸ u = [(p̸ + m)k̸ + k̸k̸] u = [2p·k − k̸(p̸ − m)] u = 2p·k u,

so the propagator cancels its own denominator and the s-channel term becomes `−e² ū′ε̸′*u`. In the u-channel term, with `ū′(p̸′ − m) = 0` and `p − k′ = p′ − k`,

    ū′k̸(p̸′ − k̸ + m) = ū′[2k·p′ − (p̸′ − m)k̸ − k̸k̸] = 2k·p′ ū′ = 2p·k′ ū′,

using `k·p′ = k·(p + k − k′) = p·k − k·k′ = p·k′` from [§10.1.1](#1011-the-compton-formula). Divided by `−2p·k′`, the u-channel term becomes `+e² ū′ε̸′*u`. The two cancel. Neither diagram is gauge invariant; only the sum is. This is general: the Ward identity holds only once the photon has been attached at every possible place along the charged line. It is like a bank fee charged on one instalment of a bill and refunded on the other: no single instalment shows the true cost, only the total does, and the term `ck^μ` is such a fee.

**Example 10.7** (The Ward identity diagram by diagram). The program writes the amplitude with open photon indices, `M^{μν}` (`μ` incoming, `ν` outgoing), from explicit spinors `qft.dirac_spinor_u` and the matrices `qft.dirac_gamma_matrices()`. It contracts the incoming index with `k_μ`, the outgoing one with a physical polarization along `y`, and prints each diagram, the sum, and the predicted size `|ū′ε̸′u|`:

@@OUT 10.7@@

Each diagram alone gives exactly `|ū′ε̸′u|` for every spin combination, and the sum vanishes, as the algebra predicted.

#### Exercises

**Exercise 10.6.** Explain why the Compton amplitude has no pole in the physical region, while an s-channel heavy neutral boson in `e⁺e⁻ → μ⁺μ⁻` does produce one.

<details><summary>Answer</summary>

For `γe → γe`, `s − m² = 2mω > 0` and `u − m² = −2mω′ < 0` for every real photon; the intermediate electron would be on shell only for `ω = 0`. A pole needs an intermediate state that can be real, a particle whose mass the available `√s` can reach, and by Exercise 10.3 none exists here. In `e⁺e⁻ → μ⁺μ⁻` the s-channel boson can be real when `√s` equals its mass, which is how the Z appears as a resonance.

</details>

**Exercise 10.7.** Repeat the Ward-identity argument for the outgoing photon: replace `ε′*` by `k′` and show that the two diagrams again cancel.

<details><summary>Answer</summary>

In the s-channel term write `p + k = p′ + k′`. Then `ū′k̸′(p̸′ + k̸′ + m) = ū′[2k′·p′ − (p̸′ − m)k̸′ + k̸′k̸′] = 2p′·k′ ū′`, and squaring `p + k = p′ + k′` gives `p′·k′ = p·k`, so the denominator cancels and the term is `−e² ū′ε̸u`. In the u-channel term, `(p̸ − k̸′ + m)k̸′u = [2p·k′ − k̸′(p̸ − m) − k̸′k̸′]u = 2p·k′ u`, and the denominator `−2p·k′` makes the term `+e² ū′ε̸u`. The sum vanishes.

</details>

### 10.2.2 Spin Sums and the Cross Section

An unpolarized beam on an unpolarized target, with no final polarizations or spins observed, means averaging over 2 × 2 initial states and summing over 2 × 2 final ones: sixteen amplitudes. They can be summed by brute force or by traces, and the agreement of the two is the best check of the method.

#### Summing over Photon Polarizations

A real photon has two transverse polarizations, and the sum `Σ_λ ε_λ^μ ε_λ^{α*}` over them is not covariant: which directions are transverse depends on the frame. [§8.3.2](08-photons.md#832-the-ward-identity) showed how the Ward identity restores covariance. With `k = (ω, 0, 0, ω)`, `k_μM^μ = 0` says `M⁰ = M³`, so

    |M¹|² + |M²|² = |M¹|² + |M²|² + |M³|² − |M⁰|² = −g_{μα} M^μ M^{α*}.

The timelike and longitudinal components cancel each other, and we may replace `Σ_λ ε_λ^μ ε_λ^{α*} → −g^{μα}` for each external photon, provided the amplitude obeys the Ward identity in that photon's index. For Compton scattering that is true only for the sum of the two diagrams. Adding the unphysical polarizations is like adding two columns known to cancel: the total is unchanged, and the formula `−g^{μα}` looks the same in every frame.

**Example 10.8** (Transverse polarizations against −g). For `k = 1.957` at 60°, the program sums `|M|²` over the four electron spin combinations and two explicit transverse polarizations per photon, and compares with the covariant `g_{μα}g_{νβ}M^{μν}M^{αβ*}` (the two minus signs cancel), for the full amplitude and for the s-channel diagram alone:

@@OUT 10.8@@

With both diagrams the two sums agree and equal four times the Klein–Nishina numerator (nothing has been averaged yet). With the s-channel alone they disagree badly, 15.79 against 10.22: the shortcut fails for an amplitude that is not gauge invariant, and a calculation that kept one diagram and used `−g` would not even get the right wrong answer.

#### The Trace

With `−g` for both photons and `Σ_s u ū = p̸ + m` (Chapter 7) for both electrons, the spin sum closes into one trace, as in [§9.2.2](09-qed-tree-level.md#922-spin-sums-and-traces):

    ¼Σ|M|² = (e⁴/4) g_{μα}g_{νβ} Tr[(p̸′ + m) Γ^{μν} (p̸ + m) Γ̄^{αβ}],

where `Γ^{μν}` is the bracket in the amplitude and `Γ̄ = γ⁰Γ†γ⁰` reverses the order of the gamma matrices. There are four terms (two squares, two interferences), each a trace of up to eight gamma matrices, reduced with `γ^μγ_μ = 4`, `γ^μa̸γ_μ = −2a̸`, `γ^μa̸b̸γ_μ = 4a·b`, `γ^μa̸b̸c̸γ_μ = −2c̸b̸a̸` and the trace theorems of [§9.2.2](09-qed-tree-level.md#922-spin-sums-and-traces). Peskin and Schroeder (1995) carry the algebra through in their section 5.5. The result is

    ¼Σ|M|² = 2e⁴ [ p·k′/p·k + p·k/p·k′ + 2m²(1/p·k − 1/p·k′) + m⁴(1/p·k − 1/p·k′)² ].

In the rest frame `p·k = mω` and `p·k′ = mω′`, and the Compton formula gives `1/p·k − 1/p·k′ = (ω′ − ω)/(mωω′) = −(1 − cos θ)/m²`. The last two terms become `−2(1 − cos θ) + (1 − cos θ)² = −sin²θ`, so

    ¼Σ|M|² = 2e⁴ [ ω′/ω + ω/ω′ − sin²θ ].

This is the Klein–Nishina numerator. The `−sin²θ` is the classical dipole pattern, and `ω′/ω + ω/ω′ ≥ 2` with equality only when the photon keeps its energy; at low energy the bracket tends to `1 + cos²θ`, Thomson's distribution.

**Example 10.9** (Four routes to the spin-averaged |M|²). The program computes `¼Σ|M|²/e⁴` four ways: `qft.compton_msq_spinors` sums the sixteen amplitudes from explicit spinors and transverse polarization vectors with no `−g` anywhere; a helper multiplies the 4×4 matrices and takes the trace numerically with the `−g` sums; a second helper evaluates the invariant dot-product formula; and the last column is `2(P + 1/P − sin²θ)` with `P = ω′/ω`:

@@OUT 10.9@@

All four agree to eight decimals, near the Thomson limit, at 1 MeV and deep in the relativistic regime. The spinor sum adds complex numbers and the trace multiplies matrices; their agreement confirms the completeness relations and the Ward identity at once.

#### The Laboratory Cross Section

Compton scattering is measured with the electron at rest and with unequal masses in the final state, so the CM formula of [§6.3.3](06-scattering.md#633-the-cm-cross-section-and-laboratory-units) does not apply directly. Start from `dσ = |M|² dΠ₂/(2E_A 2E_B |v_A − v_B|)`, with flux factor `2ω · 2m · 1 = 4mω`. The momentum δ-function removes `d³p′`, leaving

    dΠ₂ = ω′² dω′ dΩ/((2π)³ 2ω′ · 2E′) · 2π δ(ω + m − ω′ − E′),   E′ = √(m² + |k − k′|²).

The energy δ-function contributes `1/|∂(ω′ + E′)/∂ω′|`. From `E′² = m² + ω² + ω′² − 2ωω′ cos θ`, `∂E′/∂ω′ = (ω′ − ω cos θ)/E′`, and with `E′ = m + ω − ω′` and the Compton formula,

    ∂(ω′ + E′)/∂ω′ = (m + ω(1 − cos θ))/E′ = mω/(ω′E′).

Assembling, `dΠ₂ = ω′² dΩ/(16π² mω)` and `dσ/dΩ = (ω′/ω)² ¼Σ|M|²/(64π²m²)`. With `e² = 4πα` and `r_e = α/m` this is the **Klein–Nishina formula**,

    dσ/dΩ = (r_e²/2) (ω′/ω)² [ ω′/ω + ω/ω′ − sin²θ ].

The factor `(ω′/ω)²` comes from flux and phase space: the scattered photon, having less energy, has less phase space. This is the recoil suppression Thomson's theory lacks. The course implements the formula as `qft.klein_nishina_dcs(k, theta)` in units of `r_e²` per steradian.

**Example 10.10** (Lab-frame phase space). The program computes the Jacobian `∂(ω′ + E′)/∂ω′` by a central finite difference at fixed angle, compares it with `mω/(ω′E′)`, and builds `dσ/dΩ` from the spinor `|M|²`, the flux and this numerical Jacobian:

@@OUT 10.10@@

The Jacobian matches its closed form, and the cross section built from it reproduces `klein_nishina_dcs`. The Jacobian is near 1 where the electron barely moves and reaches 1.54 at `k = 10`, 120°, where the recoiling electron absorbs most of any change in `ω′`.

#### From Thomson to Forward Peaking

As `k → 0`, `ω′/ω → 1` and the formula becomes `(r_e²/2)(1 + cos²θ)`, the unpolarized Thomson result of Exercise 10.4: quantum mechanics reproduces the classical theory in its own domain. As `k` grows, `(ω′/ω)²` falls at large angles, where the loss is largest, and the distribution swings forward. Exactly forward, `ω′ = ω` and `sin θ = 0`, so `dσ/dΩ = r_e²` at every energy.

**Example 10.11** (The angular distribution). The program tabulates `klein_nishina_dcs` from 0° to 180° for four energies, with the Thomson row for comparison, and checks the forward value `r_e²` and the backward value `½(1 + 2k)⁻²[(1 + 2k)⁻¹ + 1 + 2k]` at every energy:

@@OUT 10.11@@

At `k = 0.001` the row is Thomson's to a few parts in a thousand, symmetric front to back. At 1 MeV backscattering is a tenth of forward scattering, at `k = 10` a fortieth. The notebook draws these rows as a polar plot: a peanut at low energy that becomes a forward lobe.

#### Exercises

**Exercise 10.8.** Carry out the rest-frame reduction of the invariant `¼Σ|M|²` to `2e⁴[ω′/ω + ω/ω′ − sin²θ]` in detail.

<details><summary>Answer</summary>

`p·k′/p·k = ω′/ω` and `p·k/p·k′ = ω/ω′`. From `m(ω − ω′) = ωω′(1 − cos θ)`, `1/(mω) − 1/(mω′) = −(1 − cos θ)/m²`. Then `2m²(1/p·k − 1/p·k′) = −2(1 − cos θ)` and `m⁴(…)² = (1 − cos θ)²`, which sum to `(1 − cos θ)(−1 − cos θ) = −sin²θ`.

</details>

**Exercise 10.9.** Show that the Klein–Nishina `dσ/dΩ` at `θ = 0` equals `r_e²` at every energy, and check it with `qft.klein_nishina_dcs(50.0, 0.0)`.

<details><summary>Answer</summary>

At `θ = 0`, `P = 1` and `sin θ = 0`, so `dσ/dΩ = (r_e²/2)(1 + 1) = r_e²`; the function returns 1.000000 at `k = 50`. Forward, the photon transfers no momentum and the electron does not recoil, so nothing distinguishes the quantum from the classical calculation.

</details>

**Exercise 10.10.** Show that `dσ/dΩ → (r_e²/2)(1 + cos²θ)` as `k → 0`, and evaluate the Klein–Nishina formula at `k = 10⁻⁷`, `θ = 60°`.

<details><summary>Answer</summary>

`ω′/ω = 1 − k(1 − cos θ) + O(k²)`, so the bracket tends to `1 + cos²θ` and the prefactor to `r_e²/2`. At 60° the limit is 0.625; the formula gives 0.62499994 at `k = 10⁻⁷`, low by `0.625 · 2k(1 − cos θ) ≈ 6 × 10⁻⁸`, from the `(ω′/ω)²` factor at first order.

</details>

### 10.2.3 The Total Cross Section

Integrating Klein–Nishina over angles gives the probability that a photon Compton-scatters at all, which decides how far gamma rays travel in matter.

#### Integrating over Angles

Let `x = ω/ω′ = 1 + k(1 − cos θ)`, running from 1 (forward) to `1 + 2k` (backward). Then `d cos θ = −dx/k` and `sin²θ = y(2 − y)` with `y = (x − 1)/k`, and

    σ = (πr_e²/k) ∫₁^{1+2k} [ x⁻³ + x⁻¹ − x⁻² y(2 − y) ] dx.

Every term is a power of `x` or a logarithm, and collecting them gives

    σ = 2πr_e² { (1 + k)/k³ [ 2k(1 + k)/(1 + 2k) − ln(1 + 2k) ] + ln(1 + 2k)/(2k) − (1 + 3k)/(1 + 2k)² },

which the course evaluates as `qft.klein_nishina_total(k)` in units of `r_e²`; `σ/σ_T` is that divided by `8π/3`. At small `k` this exact formula is numerically treacherous. The bracket multiplying `(1 + k)/k³` is of order `k³`, the difference of two quantities of order `k` whose first two terms agree, and in double precision the relative error grows like `10⁻¹⁶/k²`. This is the cancellation the computational-physics book, §1.2.2, analyses for `1 − cos x`: the problem is well conditioned, the formula is not. Below `k ≈ 10⁻⁴` the series `σ/σ_T = 1 − 2k + (26/5)k² − …` is the better program.

**Example 10.12** (The total cross section: quadrature against closed form). The program integrates `klein_nishina_dcs` over `cos θ` by adaptive quadrature, which has no cancellation, and compares with the closed form from a 5 keV X-ray (`k = 0.01`) to a 511 MeV gamma ray (`k = 1000`). It also tests the closed form at `k = 10⁻⁶` against the series:

@@OUT 10.12@@

Quadrature and closed form agree to all printed digits. Even at `k = 0.01` the cross section is 2% below Thomson, at 1 MeV it is down to 0.317 `σ_T`, and at `k = 1000` to 0.0030 `σ_T`. At `k = 10⁻⁶` the closed form misses by more than `10⁻⁶`, as the rounding estimate predicts: an exact formula is not the same as an accurate program.

#### High Energies: The Logarithmic Fall

For `k ≫ 1` keep the leading terms: `ln(1 + 2k) ≈ ln 2k`, the first term tends to `(1/k²)(k − ln 2k) ≈ 1/k`, the second is `ln 2k/(2k)` and the third `−3/(4k)`. Together,

    σ ≈ (πr_e²/k)(ln 2k + ½),   σ/σ_T ≈ (3/8k)(ln 2k + ½).

The cross section falls almost as `1/ω`. Its origin is the forward peak of Example 10.11: only a cone with `k(1 − cos θ) ≲ 1`, of solid angle about `2π/k`, scatters with anything like Thomson's strength. The peak keeps its height and narrows, so its area shrinks; the logarithm comes from the slow `1/x` tail outside the cone.

**Example 10.13** (The high-energy logarithm). The program compares the closed form with the asymptote for `k` from 10 to 10⁴:

@@OUT 10.13@@

The asymptote lies above throughout. It is 7% high at `k = 10` and good to 0.13% only at `k = 1000`, a guide to the trend rather than a formula for the 1–10 MeV range where shielding is designed.

#### Gamma Rays in Matter

Here the classical failure costs something. A photon beam in matter falls off as `e^{−μx}` with `μ = n_eσ` for Compton scattering on `n_e` electrons per unit volume (free electrons, good far above atomic binding energies). Between about 0.1 and 10 MeV in light materials Compton scattering dominates: the photoelectric effect has died away and pair production has not yet taken over. Thomson's theory predicts the same `μ` at every energy; Klein–Nishina says matter grows steadily more transparent.

**Example 10.14** (Gamma rays in water). Water has 10 electrons per molecule and a molar mass of 18.015 g/mol. The program computes the electrons per gram, the Klein–Nishina cross section per electron, the mass attenuation coefficient `μ/ρ = (n_e/ρ)σ` and the half-value layer `ln 2/μ` for water of density 1 g/cm³, against Thomson's:

@@OUT 10.14@@

At 1 MeV the Compton coefficient of water is 0.0706 cm²/g, within a fraction of a per cent of the tabulated total of about 0.0707 cm²/g, and half the photons get through 9.8 cm of water. Thomson's cross section would put the half-value layer at 3.1 cm, too thin by a factor 3.15, and at 10 MeV by a factor 13. (Tabulated coefficients also contain coherent scattering on whole atoms and, above 1.022 MeV, pair production, which at 10 MeV already adds a sizeable fraction.)

#### Exercises

**Exercise 10.11.** At what photon energy has the total Compton cross section fallen to half of `σ_T`?

<details><summary>Answer</summary>

Solving `klein_nishina_total(k)/(8π/3) = ½` with `scipy.optimize.brentq` on `[0.01, 10]` gives `k = 0.6902`, `ω = 352.7 keV`. Quadrature of `dσ/dΩ` there returns 0.50000000 of `σ_T`.

</details>

**Exercise 10.12.** Compare the first-order estimate `σ/σ_T ≈ 1 − 2k` with the exact value at `k = 0.01`. How much does the `k²` term `(26/5)k²` fix?

<details><summary>Answer</summary>

`1 − 2k = 0.98`; adding `0.00052` gives 0.98052; the exact value is 0.98051 (0.98050702). The first-order estimate is off by `5 × 10⁻⁴`, the second-order one by `1.3 × 10⁻⁵`, the size of the next term, `−(133/10)k³`.

</details>
