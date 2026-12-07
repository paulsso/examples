
## 10.3 Mott Scattering

An electron scattered by a nucleus is Rutherford's problem with a relativistic, spinning electron, which Mott (1929) solved with the Dirac equation. In field theory it is the simplest process with an *external field*: the heavy nucleus is a fixed classical source of the potential, not a particle to be scattered. The electron's spin then reshapes the angular distribution through helicity conservation.

### 10.3.1 Scattering off a Static Charge

Treat the nucleus of charge `Ze` as infinitely heavy and at rest at the origin. It produces the Coulomb potential `A⁰(x) = Ze/(4π|x|)` and no vector potential.

#### An External Potential

The QED interaction is `H_int = e∫d³x ψ̄γ^μψ A_μ` ([Chapter 9](09-qed-tree-level.md)), with the sign of the electron charge absorbed into the convention; the overall sign of an amplitude never matters for a cross section. When `A_μ` is a given classical function, there are no photon operators to contract, and to first order

    ⟨p′|iT|p⟩ = −ie ū(p′)γ^μu(p) Ã_μ(p′ − p),   Ã_μ(q) = ∫d⁴x e^{iq·x} A_μ(x).

This is one vertex with the photon line replaced by the Fourier transform of the background. For a static potential the time integral gives `2πδ(E′ − E)`: energy is conserved because the potential does not change in time, but momentum is not, because the potential is not translation invariant. The nucleus absorbs any momentum transfer `q = p′ − p` without taking energy, as an infinitely heavy body does. So the amplitude is defined by `⟨p′|iT|p⟩ = iM · 2πδ(E′ − E)`, with a one-dimensional δ-function instead of the four-dimensional one of [§6.3.1](06-scattering.md#631-from-the-amplitude-to-a-rate).

The Fourier transform of the Coulomb potential is `1/|q|²`. The integral does not converge absolutely; the standard cure is to screen the potential, `e^{−μr}/(4πr)`, transform to `1/(|q|² + μ²)`, and let `μ → 0`. The screening is physical: the atomic electrons cancel the nuclear charge beyond the atomic radius. So

    Ã⁰(q) = Ze/|q|²,   M = Ze² ū(p′)γ⁰u(p)/|q|²,   |q|² = 4p² sin²(θ/2),

with `p = |p| = |p′|` since the energy is unchanged. The `1/|q|²` is the photon propagator at zero energy transfer: the nucleus exchanges with the electron a photon of purely spatial momentum.

**Example 10.15** (Fourier transform of a screened Coulomb potential). For a radial function the transform is `(4π/q)∫₀^∞ r sin(qr) V(r) dr`. The program evaluates this oscillatory integral with SciPy's Fourier-weighted quadrature for screening lengths `1/μ` from 1 to 1000 and compares with `1/(q² + μ²)`:

@@OUT 10.15@@

The quadrature reproduces `1/(q² + μ²)` to ten digits, and as the screening length grows the result approaches the Coulomb `1/q²`. Screening matters only for `q` of order `μ`, which for an atom means angles far too small to separate from the beam.

#### Rutherford Recovered

The cross section is the rate per incident flux, as in [§6.3.1](06-scattering.md#631-from-the-amplitude-to-a-rate), but with the one-dimensional δ-function:

    dσ = (1/(2E · v)) |M|² d³p′/((2π)³ 2E′) 2πδ(E′ − E).

With `d³p′ = p′E′ dE′ dΩ`, the δ-function sets `E′ = E`, and with `v = p/E`,

    dσ/dΩ = |M|²/(16π²)

for any static source. This is the Born approximation of non-relativistic quantum mechanics (the advanced quantum mechanics book, §6.2.1) in relativistic dress. There `dσ/dΩ = |f|²` with `f = −(m/2π)Ṽ(q)`; here `ū′γ⁰u ≈ 2m` for slow electrons of unchanged spin, so `M ≈ 2mṼ` and `|M|²/(16π²) = |f|²`. The `2m` is the relativistic normalization of states chosen in Chapter 3.

For a *spinless* particle of the same charge, scalar QED replaces `ū′γ^μu` by `(p + p′)^μ`, whose time component is `2E`. Then `|M|² = Z²e⁴(2E)²/|q|⁴` and

    dσ/dΩ = Z²α²E²/(4p⁴ sin⁴(θ/2))   (spinless),

Rutherford's formula with relativistic kinematics, the course's `qft.rutherford_dcs`. With `E → m` and `p² = 2mT` it becomes the classical `(Zα/(4T))²/sin⁴(θ/2)` of the advanced quantum mechanics book, §6.2.2. That classical mechanics, the Born approximation and the exact quantum result agree for `1/r` is a famous coincidence of the Coulomb potential, not a general rule.

**Example 10.16** (Rutherford recovered). The program compares `rutherford_dcs` for a slow electron, `p = 0.01m_e`, with the non-relativistic formula, and evaluates the Rutherford and Mott cross sections for a 1 GeV electron on gold (`Z = 79`) at 90°:

@@OUT 10.16@@

For the slow electron the two forms differ by the angle-independent factor `(2E/(E + m))² = 1.00005`, the first relativistic correction. On gold the Rutherford value is 129.4 μb/sr and the Mott value exactly half of it, 64.7 μb/sr: at 90° and `β → 1` the spin factor of [§10.3.2](#1032-the-spin-factor) is `cos²45° = ½`.

#### Exercises

**Exercise 10.13.** Derive `dσ/dΩ = |M|²/(16π²)` for a static source. Why is there no `1/s`, as in the two-body formula of [§6.3.3](06-scattering.md#633-the-cm-cross-section-and-laboratory-units)?

<details><summary>Answer</summary>

`dσ = |M|²/(2Ev) · p′E′dE′dΩ/((2π)³2E′) · 2πδ(E′ − E)` gives `dσ/dΩ = |M|²p/(16π²Ev) = |M|²/(16π²)`. The two-body `1/s` comes from the target's recoil phase space and its normalization `2E_B`; a static source has neither, because it is not a quantum particle with a normalized state.

</details>

**Exercise 10.14.** How much energy does a 1 GeV electron scattered at 90° lose to the recoil of a gold nucleus (`M ≈ 197 u`)?

<details><summary>Answer</summary>

Compton-like kinematics with a massless projectile gives `E′/E = 1/(1 + (E/M)(1 − cos θ))`. With `M = 183.47 GeV`, `E′/E = 0.99458` at 90°, a 0.54% loss. The static-source approximation is good to that order.

</details>

**Exercise 10.15.** What momentum transfer does the 1 GeV, 90° example involve, in fm⁻¹? Compare `1/|q|` with the radius of the gold nucleus, about 7 fm, and say what this means for the point-nucleus formula.

<details><summary>Answer</summary>

`|q| = 2p sin(θ/2) = 1.414 GeV = 7.17 fm⁻¹`, so `1/|q| = 0.14 fm`, fifty times smaller than the nucleus. The electron sees the charge spread out, and the real cross section is the Mott value times the squared *form factor* `|F(q)|²`, the Fourier transform of the charge density, which at this `q` is tiny. Comparing data with the Mott formula is how nuclear charge radii were first measured, in the electron-scattering experiments of the 1950s. The point-nucleus number is the reference, not the measurement.

</details>

### 10.3.2 The Spin Factor

The only difference between the electron and a spinless particle is the factor `ū′γ⁰u` in place of `2E`. Summing it over spins turns Rutherford's formula into Mott's.

#### The Spin Sum

Average over the two initial spins and sum over the two final ones; completeness closes the sum into a trace:

    ½Σ_{s,s′} |ū(p′)γ⁰u(p)|² = ½ Tr[(p̸′ + m)γ⁰(p̸ + m)γ⁰].

Odd numbers of gamma matrices trace to zero. What remains is `m² Tr[γ⁰γ⁰] = 4m²` and `Tr[p̸′γ⁰p̸γ⁰] = 4(2E′E − p′·p)` by the four-gamma identity of [§9.2.2](09-qed-tree-level.md#922-spin-sums-and-traces), with `p′·p = EE′ − p⃗·p⃗′`. So `½Σ|ū′γ⁰u|² = 2(EE′ + p⃗·p⃗′ + m²)`. For elastic scattering `E′ = E` and `p⃗·p⃗′ = p² cos θ`, and the bracket is `2E² − p²(1 − cos θ) = 2E²(1 − β² sin²(θ/2))` with `β = p/E`. Against `(2E)²` for the spinless particle,

    dσ/dΩ = Z²α²E²/(4p⁴ sin⁴(θ/2)) · (1 − β² sin²(θ/2))   (Mott).

The second factor is the electron's spin. It is 1 forward and for slow electrons, where spin plays no role in a Coulomb collision, and at `β → 1` it becomes `cos²(θ/2)`, which vanishes at 180°. The course implements the formula as `qft.mott_dcs` and the spin sum, with explicit spinors and no trace, as `qft.mott_spin_factor_spinors`.

**Example 10.17** (The Mott factor from spinors). The program evaluates `mott_spin_factor_spinors`, which sums `|ū′γ⁰u|²` over spins up and down along `z` and divides by `2 · 4E²`, against `1 − β² sin²(θ/2)`, and then builds the full `|M|²/(16π²)` for gold at 1 GeV from the spinor sum:

@@OUT 10.17@@

At `p = m_e`, `β² = ½` and the factor at 90° is 0.75. At 1 GeV, `β² = 1 − 2.6 × 10⁻⁷`; the factor at 90° is `½` plus that tiny excess, and at 170° it is `cos²85° = 0.0076`. Spinor sum, trace and cross section agree.

#### Helicity and the Missing Backscatter

Why should a spinning electron refuse to bounce straight back off a nucleus that a spinless particle bounces back from happily? The answer is conservation of *helicity*, the spin component along the motion (the advanced quantum mechanics book, §12.2.3). In the Dirac representation a spinor of helicity `h = ±1` is `u(p, h) = (√(E + m) χ_h, h|p| χ_h/√(E + m))`, with `σ·p̂ χ_h = hχ_h`. Since `γ⁰γ⁰ = 1`, `ū′γ⁰u = u′†u = χ′†χ[(E + m) + hh′(E − m)]`: the bracket is `2E` without a flip and `2m` with one. The overlap of two-spinors along `p̂` and `p̂′` is `cos(θ/2)` for equal helicities and `sin(θ/2)` in magnitude for opposite ones. So

    |ū′γ⁰u|²/(4E²) = cos²(θ/2)   (no flip),      (m/E)² sin²(θ/2)   (flip),

whose sum is `1 − β² sin²(θ/2)`: Mott's factor split exactly into its two parts at every energy. The flip is suppressed by `m/E`, because a vector coupling preserves the helicity of a massless particle, the chirality conservation [§9.3.2](09-qed-tree-level.md#932-why-1--cos²θ-helicity) used to explain `1 + cos²θ`. The no-flip amplitude vanishes at 180° by angular momentum. An electron moving along `+z` with helicity `+½` has `J_z = +½`; sent straight back with the same helicity it has `J_z = −½`. A spherically symmetric static source cannot change `J_z`, and a particle moving along the `z` axis has no orbital `L_z`, so that amplitude must vanish. The flip, which conserves `J_z`, is allowed only up to `m/E`. A fast electron is like a rifle bullet whose spin is locked to its flight: it can come back only by reversing its spin relative to its motion, which the vector interaction will not do.

The structure survives beyond first order. For a massless Dirac particle in any electrostatic potential, chirality is exactly conserved, so the suppression of backscattering does not depend on the Born approximation. The magnitude of the Mott formula does: higher orders bring corrections of relative order `Zα`, which for gold (`Zα = 0.58`) are large; Mott's original paper already went beyond first order.

**Example 10.18** (Helicity amplitudes). The program builds helicity spinors with a helper, checks that they are eigenvectors of the helicity operator with `ūu = 2m`, and computes `|ū′(h′)γ⁰u(+)|²/(4E²)` for both final helicities, against `cos²(θ/2)`, `(m/E)² sin²(θ/2)` and the spin-summed `mott_spin_factor_spinors`:

@@OUT 10.18@@

At `p = m_e` the flip is a third of the total at 90°. At 1 GeV it is `10⁻⁷` of it, and at 180° the no-flip term vanishes exactly, leaving only the flip, `(m/E)² = 2.6 × 10⁻⁷`. That is the whole of Mott backscattering at 1 GeV.

#### Exercises

**Exercise 10.16.** Show that for 1 GeV electrons Mott backscattering (`θ = 180°`) is suppressed relative to Rutherford by exactly `1 − β² = (m/E)²`, and evaluate it.

<details><summary>Answer</summary>

At 180°, `sin²(θ/2) = 1` leaves `1 − β² = m²/E² = 2.6112 × 10⁻⁷`, which `mott_spin_factor_spinors(1.0, np.pi)` reproduces. By Example 10.18 it is all helicity flip.

</details>

**Exercise 10.17.** Compare a 1 GeV electron with a spinless particle of the same momentum scattered by gold at 90°. Repeat for `p = m_e`.

<details><summary>Answer</summary>

The ratio is the Mott factor, independent of `Z`: 0.50000013 at 1 GeV and 0.75 at `p = m_e`, from `qft.mott_dcs(p, θ, Z=79)/qft.rutherford_dcs(p, θ, Z=79)`.

</details>
