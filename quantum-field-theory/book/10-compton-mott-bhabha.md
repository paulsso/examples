# Chapter 10 — More QED Processes: Compton, Mott and Bhabha

[Chapter 9](09-qed-tree-level.md) built the Feynman rules of quantum electrodynamics and applied them to `e⁺e⁻ → μ⁺μ⁻`: one diagram, two traces, and the answer `1 + cos²θ`. That process was chosen because nothing in it can go wrong. This chapter takes three processes in which something can, and in each the something is physics. In Compton scattering, `γe⁻ → γe⁻`, two diagrams are needed, and neither alone is gauge invariant. In Mott scattering, an electron off a nucleus, the electron's spin removes backscattering at high energy. In Bhabha scattering, `e⁺e⁻ → e⁺e⁻`, two diagrams interfere with a minus sign that only Fermi statistics can supply. Each is also a measurement that mattered: Compton's shift showed in 1923 that X-rays scatter as particles, the Klein–Nishina cross section underlies every gamma-ray shielding calculation, Mott's formula was the reference against which nuclear sizes were measured, and Bhabha scattering is how electron–positron colliders count their luminosity.

[Sub chapter 10.1](#101-compton-kinematics-and-the-classical-limit) treats Compton kinematics and the classical Thomson theory. [Sub chapter 10.2](#102-the-kleinnishina-formula) derives the Klein–Nishina formula, justifies the `−g_{μν}` polarization sum, and integrates the result. [Sub chapter 10.3](#103-mott-scattering) scatters an electron off a static charge, recovers Rutherford's formula and explains Mott's spin factor through helicity. [Sub chapter 10.4](#104-bhabha-scattering-and-crossing) adds annihilation to exchange in Bhabha scattering, derives the Fermi sign from the operator algebra, introduces crossing symmetry, and ends with the small-angle pole that makes Bhabha scattering a standard candle.

After the chapter you will be able to set up a tree-level amplitude with several diagrams, sum it over spins and polarizations in three independent ways, convert it into a laboratory cross section in barns, and say where the classical, the spinless and the "forget the sign" calculations go wrong, and by how much. The ingredients come from earlier chapters: the Dirac spinors and completeness relations of [Chapter 7](07-dirac-field.md#723-spin-sums-and-completeness), the Ward identity of [Chapter 8](08-photons.md#832-the-ward-identity), the Feynman rules and traces of [Chapter 9](09-qed-tree-level.md) and the cross-section formulas of [Chapter 6](06-scattering.md#63-rates-phase-space-and-cross-sections). [Chapter 11](11-running-alpha.md) goes on to loops.

Conventions are those of the book: `ħ = c = 1`, with `ħc = 197.327 MeV·fm` and `1 GeV⁻² = 0.3894 mb`; metric `(+, −, −, −)`; gamma matrices in the Dirac representation, `γ⁰ = diag(1, 1, −1, −1)` and `γ^i = [[0, σ^i], [−σ^i, 0]]` in 2×2 blocks; spinors normalized to `ūu = 2m`, `v̄v = −2m`. No trace here contains `γ⁵`, so the sign of `ε^{0123}` never enters. As in [§9.1.1](09-qed-tree-level.md#911-minimal-coupling), `e` is the electron's charge, `e = −|e|`; only `e²` appears at tree level, and `α = e²/4π`. Every number below is printed and checked by `book/examples/ch10.py`, which calls the course module `qft`; the notebook `notebooks/ch10-compton-mott-bhabha.ipynb` draws the figures described here in words.

## 10.1 Compton Kinematics and the Classical Limit

Conservation of energy and momentum already says a great deal about Compton scattering before any amplitude is computed. This sub chapter extracts it, and sets the classical theory beside it so that [Sub chapter 10.2](#102-the-kleinnishina-formula) has something definite to correct.

### 10.1.1 The Compton Formula

A photon hits an electron at rest and leaves at angle `θ`. This is two-body kinematics, the subject of [Chapter 6](06-scattering.md), with one particle massless.

#### Energy and Momentum Conservation

The electron comes in with `p = (m, 0)` and the photon with `k = (ω, ωẑ)`; the photon leaves with `k′ = (ω′, ω′n̂)` at angle `θ` to `ẑ`, and the electron with `p′`. Conservation is the four-vector equation `p + k = p′ + k′`. Rather than solve for every unknown, isolate the particle we don't care about, the recoiling electron, and use the one thing we know about it: it is on its mass shell. Write `p′ = p + k − k′` and square:

    p′² = p² + k² + k′² + 2p·k − 2p·k′ − 2k·k′.

With `p′² = p² = m²` and `k² = k′² = 0` everything else cancels, and

    p·k − p·k′ = k·k′.

This is all of Compton kinematics in invariant form. In the rest frame, `p·k = mω`, `p·k′ = mω′` and `k·k′ = ωω′(1 − cos θ)`, so `m(ω − ω′) = ωω′(1 − cos θ)`. Define `k ≡ ω/m`, the photon energy in units of the electron rest energy (the same letter as the four-vector, but a plain number when it stands alone, as in the course module). Then

    ω′/ω = 1/(1 + k(1 − cos θ)),

which the course implements as `qft.compton_energy_ratio(k, theta)`. At `θ = 0` the photon keeps its energy; at `θ = π` it loses the most, `ω′ = ω/(1 + 2k)`. Large `k` means a large loss, because a photon with momentum comparable to `m` makes the electron recoil hard.

**Example 10.1** (The Compton formula from the mass shell). The 662 keV gamma line of ¹³⁷Cs, scattered at 90°, is a standard laboratory exercise. The program evaluates the formula, and independently solves `p′² = m²` for `ω′` with a root finder, building the electron's energy `ω + m − ω′` and momentum `k − k′` component by component:

```text
--- Example 10.1: The Compton formula from the mass shell
photon 662 keV, k = omega/m = 1.295502, theta = 90 deg
omega' from 1/(1 + k(1 - cos theta)): 288.3901 keV
omega' from p'^2 = m^2 (root finder):  288.3901 keV
electron kinetic energy T = omega - omega' = 373.6099 keV
```

The two agree to every digit. At `k = 1.296` one 90° scattering leaves the photon 44% of its energy, and the electron takes the other 374 keV.

#### A Shift Fixed by the Electron Mass

Invert the ratio and use `λ = 2π/ω`:

    1/ω′ − 1/ω = (1 − cos θ)/m,   so   λ′ − λ = (2π/m)(1 − cos θ) = λ_c(1 − cos θ),

with `λ_c = h/(m_e c) = 2.426 pm` the electron's *Compton wavelength*. The photon energy has dropped out: every photon scattered through a given angle is shifted by the same length. This is what Compton (1923) found with molybdenum X-rays on graphite, and why the quantum mechanics book, §1.2.2, used it as evidence for the photon's momentum. A classical wave scattered by a free charge comes out at its own frequency ([§10.1.2](#1012-thomson-scattering-and-the-classical-electron-radius)), so a shift of any size is the mark of a particle collision.

The collision has only one length to offer, and a fixed length is a very different fraction of different wavelengths: nothing to visible light, a few per cent of an X-ray, the whole story for a gamma ray.

**Example 10.2** (A shift fixed by the electron mass). The program scatters three photons through 90°: the 17.48 keV molybdenum Kα line of Compton's experiment, the caesium line and a 10 MeV gamma ray. It finds `ω′` by root finding on the mass shell, converts to wavelengths with `hc` from SI constants, and compares the shift with `qft.compton_shift(np.pi / 2)`:

```text
--- Example 10.2: A shift fixed by the electron mass
theta = 90 deg   omega [keV]    omega' [keV]   omega'/omega   lambda' - lambda [pm]
                   17.48       16.9018      0.966924     2.426310
                  662.00      288.3901      0.435635     2.426310
                10000.00      486.1564      0.048616     2.426310
shift / lambda for the 17.48 keV X-ray: 3.42%
lambda_c = h/(m_e c) = 2.426310 pm   (qft.compton_shift(pi/2) = 2.426310 pm)
```

The three shifts are identical while the fraction of energy kept falls from 97% to 5%. For the X-ray the shift is 3.42% of the wavelength, enough for Compton's crystal spectrometer. The 10 MeV photon comes out at 486 keV: at 90°, `ω′ = ω/(1 + k)` can never exceed `m`, however energetic the incoming photon.

#### The Recoil Electron and the Compton Edge

What the photon loses the electron gains, `T = ω − ω′`, which grows with `θ`. The largest energy a single scattering can give the electron is at `θ = π`:

    T_max = ω · 2k/(1 + 2k).

In a gamma-ray detector, photons that Compton-scatter once and escape deposit only `T`, which ranges from 0 to `T_max`. The spectrum shows a flat *Compton continuum* ending at a fairly sharp *Compton edge*, below the *photopeak* of fully absorbed photons. The gap `ω − T_max = ω/(1 + 2k)` is the energy of the backscattered photon, which approaches `m/2 = 255.5 keV` for energetic photons; photons backscattered from the shielding produce a small *backscatter peak* there.

**Example 10.3** (Compton edges of cobalt-60). ⁶⁰Co emits lines at 1173.2 and 1332.5 keV and is the standard calibration source in this range. The program computes the backscattered photon energy and the edge, checks the edge against `ω·2k/(1 + 2k)`, and checks that it is the maximum by maximizing `T(θ)` numerically:

```text
--- Example 10.3: Compton edges of cobalt-60
line [keV]     k        backscattered omega' [keV]   Compton edge T_max [keV]
   1173.2    2.2959            209.8                      963.4
   1332.5    2.6076            214.4                     1118.1
```

The edges fall at 963 and 1118 keV, and the backscattered photons, at 210 and 214 keV, are already close to their limit. In a real spectrum the edges are rounded by the detector resolution and by electron binding, which this free-electron calculation ignores.

#### Exercises

**Exercise 10.1.** A ¹³⁷Cs source emits 662 keV photons. Where is the Compton edge?

<details><summary>Answer</summary>

With `k = 662/511 = 1.2955`, `T_max = 662 · 2k/(1 + 2k) = 477.7 keV`, 184 keV below the photopeak.

</details>

**Exercise 10.2.** Show that a backscattered photon has energy `ω/(1 + 2k)`, which tends to `m/2` as `ω → ∞`. Evaluate it for 662 keV and for 10 MeV photons.

<details><summary>Answer</summary>

At `θ = π`, `1 − cos θ = 2` and `ω′ = ω/(1 + 2ω/m) → m/2`; equivalently `1/ω′ = 1/ω + 2/m` can never fall below `2/m`. For 662 keV, `ω′ = 184.3 keV`; for 10 MeV, `249.1 keV`, within 3% of the limit 255.5 keV.

</details>

**Exercise 10.3.** Show that a free electron cannot absorb a photon, `γe⁻ → e⁻`. Why does the photoelectric effect not contradict this?

<details><summary>Answer</summary>

Squaring `p′ = p + k` gives `m² = m² + 2p·k`, so `p·k = mω = 0` in the rest frame, which needs `ω = 0`. A photon's energy-to-momentum ratio is 1, a massive particle's always larger, so a free electron cannot take both. In the photoelectric effect the electron is bound and the atom takes up the momentum. This is why Compton scattering needs a second photon, and why both its diagrams have an *off-shell* intermediate electron.

</details>

### 10.1.2 Thomson Scattering and the Classical Electron Radius

Before Compton, X-ray scattering was described by J. J. Thomson's classical theory of a free charge driven by an electromagnetic wave. It is the low-energy limit the quantum result must reproduce, and the way it fails is instructive.

#### Three Electron Lengths

An electron defines three lengths, which in natural units differ by powers of `α`. The **reduced Compton wavelength** `ƛ_c = 1/m` is the distance below which locating an electron would cost enough energy to make a pair, the scale of relativistic quantum effects. The **Bohr radius** `a₀ = 1/(αm)` is the size of hydrogen, set by the balance of kinetic and Coulomb energy. The **classical electron radius** `r_e = α/m` (in SI, `e²/(4πε₀mc²)`) is the radius at which the electrostatic energy `α/r` equals the rest energy. They form a ladder with step `α`:

    r_e = α ƛ_c = α² a₀.

The classical radius is not the size of the electron, which experiments show to be point-like far below 2.8 fm. It is the scale of the electron's coupling to radiation, and it enters Thomson scattering because a driven charge radiates with an amplitude proportional to `e²/m`.

**Example 10.4** (Three electron lengths). The program takes `r_e` from `qft.R_E_CLASSICAL` (CODATA), `ƛ_c` from `qft.compton_wavelength_fm` and `a₀` from SciPy, and compares their ratios with `α`:

```text
--- Example 10.4: Three electron lengths
r_e = alpha/m_e           = 2.817940 fm
lambda-bar_c = 1/m_e      = 386.1593 fm
a_0 = 1/(alpha m_e)       = 52917.7 fm
r_e / lambda-bar_c = 0.0072973526   lambda-bar_c / a_0 = 0.0072973526   alpha = 0.0072973526
```

From 2.8 fm through 386 fm to 52,918 fm, each step is a factor 137.036. Atoms are big because `α` is small, and `r_e` is small for the same reason.

#### The Thomson Cross Section

A plane wave `E₀ε̂ cos ωt` falls on a free charge `e` of mass `m`. If the charge moves slowly, Newton's law gives `a = (eE₀/m)ε̂ cos ωt`, and the Larmor formula in Heaviside–Lorentz units gives the radiated power per solid angle

    dP/dΩ = (e²/(16π²)) |a|² sin²ψ,

with `ψ` the angle between `ε̂` and the direction of observation. A cross section is radiated power divided by incident flux, here `⟨S⟩ = E₀²/2`; with `⟨cos²ωt⟩ = ½`,

    dσ/dΩ = (e²/(4πm))² sin²ψ = r_e² sin²ψ,   σ_T = (8π/3) r_e² = 0.6652 b,

since `sin²ψ` integrates to `8π/3`. This is the *Thomson cross section*. It is independent of frequency, it scales as `1/m²` so that electrons scatter light and nuclei hardly do, and the scattered wave has the incident frequency. The charge never recoils, because a classical wave carries no discrete momentum to give it.

The classical charge is a cork on a pond: a passing wave makes it bob at the wave's own frequency, and the bobbing cork sends out ripples at that frequency without drifting away. Compton's photon is a stone thrown at the cork. It knocks the cork away and bounces off with less energy. The classical limit is the limit of negligible recoil, `k → 0`; [Sub chapter 10.2](#102-the-kleinnishina-formula) shows how fast the truth departs from it.

**Example 10.5** (The Thomson cross section). In natural units `σ_T = 8πα²/(3m²)`, a number in GeV⁻². The program evaluates `qft.thomson_cross_section()` (CODATA's `r_e` in metres), the natural-unit route converted with `1 GeV⁻² = 0.3894 mb`, and a third route from `α`, `ħ`, `m_e` and `c` in SI:

```text
--- Example 10.5: The Thomson cross section
sigma_T = (8 pi/3) r_e^2            = 0.665246 b
sigma_T = 8 pi alpha^2/(3 m_e^2)    = 1708.477434 GeV^-2 = 0.665246 b
compare sigma(e+e- -> mu+mu-) at 20 GeV = 0.2171 nb: ratio 3.06e+09
```

All routes give `σ_T = 0.66525 b`, or `1708 GeV⁻²`. By particle-physics standards it is huge, three billion times the muon-pair cross section of [Chapter 9](09-qed-tree-level.md) at 20 GeV, because `1/m_e²` is a large area.

#### Exercises

**Exercise 10.4.** Fill in the classical derivation of `dσ/dΩ = r_e² sin²ψ`, then average over the two polarizations of an unpolarized beam to get `(r_e²/2)(1 + cos²θ)`, with `θ` the scattering angle.

<details><summary>Answer</summary>

`dP/dΩ = (e²/16π²)(eE₀/m)² cos²ωt sin²ψ`; average in time and divide by `E₀²/2` to get `r_e² sin²ψ`. With the beam along `z` and `n̂ = (sin θ, 0, cos θ)`: for `ε̂ = x̂`, `sin²ψ = cos²θ`; for `ε̂ = ŷ`, `sin²ψ = 1`. The average is `½(1 + cos²θ)`, which [Sub chapter 10.2](#102-the-kleinnishina-formula) recovers as the `k → 0` limit of Klein–Nishina.

</details>

**Exercise 10.5.** By what factor does the Thomson cross section of a proton fall below that of an electron? Why do X-rays see the electrons of an atom and not its nucleus?

<details><summary>Answer</summary>

`σ_T ∝ (e²/m)²`, so the ratio is `(m_e/m_p)² = 2.966 × 10⁻⁷`, and the proton's Thomson cross section is `1.973 × 10⁻⁷ b`. The force is the same, but the heavy proton barely moves, and radiation comes from acceleration. A nucleus of charge `Z` and mass `A` nucleon masses scatters `Z⁴/A²` times a proton, about 10³ for gold, still some 10⁵ times less than its 79 electrons together. This is why X-ray crystallography maps electron density.

</details>

## 10.2 The Klein–Nishina Formula

Klein and Nishina (1929) computed Compton scattering from Dirac's equation a year after it appeared, with the old perturbation theory and its negative-energy states. With the rules of [Chapter 9](09-qed-tree-level.md) the calculation fills a few pages, in three stages: write the two diagrams, sum over spins and polarizations, and convert the squared amplitude into a laboratory cross section. Each stage teaches something the one-diagram process of [Chapter 9](09-qed-tree-level.md) could not.

### 10.2.1 The Two Diagrams

At order `e²` the incoming photon is absorbed at one vertex and the outgoing photon emitted at another, with a virtual electron in between. There are exactly two orders in which this can happen.

#### Absorb First or Emit First

In the first diagram the electron absorbs the incoming photon, becoming a virtual electron of momentum `p + k`, and then emits the outgoing photon. In the second it emits first, becoming a virtual electron of momentum `p − k′`, and absorbs the incoming photon afterwards. The intermediate momentum squared is `(p + k)² = s` in the first, the *s-channel* diagram, and `(p − k′)² = u` in the second, the *u-channel* diagram. Wick's theorem ([§5.2](05-feynman-diagrams.md#52-wicks-theorem)) generates both from the same second-order term of the Dyson series, because the photon operators can contract with either vertex.

Read the fermion line backwards from its outgoing end, as in [§9.1.3](09-qed-tree-level.md#913-reading-a-diagram): `ū(p′)`, then vertices and propagator, then `u(p)`. The vertex is `−ieγ^μ`, the propagator `i(q̸ + m)/(q² − m²)`, an incoming photon gives `ε_μ(k)` and an outgoing one `ε*_ν(k′)`. Since `(−ie)² · i = −ie²`,

    M = −e² ε′*_ν ε_μ ū(p′) [ γ^ν(p̸ + k̸ + m)γ^μ/(2p·k) + γ^μ(p̸ − k̸′ + m)γ^ν/(−2p·k′) ] u(p).

The denominators follow from the mass shell, `(p + k)² − m² = 2p·k` and `(p − k′)² − m² = −2p·k′`, which are `2mω` and `−2mω′` in the rest frame. Neither vanishes: the intermediate electron is *virtual*, as Exercise 10.3 required. In the s-channel diagram the electron swallows a photon and spits out another; in the u-channel diagram it spits one out first, borrowing the energy, and repays the loan when the incoming photon arrives. The uncertainty principle permits either loan for a time of order `1/ΔE`, with `ΔE ≈ |q² − m²|/(2E)` the energy borrowed, so the farther off shell, the smaller the contribution.

**Example 10.6** (The two propagator denominators). The program builds the rest-frame momenta for `k = 1.957` (a 1 MeV photon) at 60°, with `m = 1`, evaluates both denominators with `qft.minkowski_dot`, and checks that `p′ = p + k − k′` is on its mass shell:

```text
--- Example 10.6: The two propagator denominators
k = 1.957, theta = 60 deg, m = 1: omega = 1.957000, omega' = 0.989133
s-channel (p + k)^2 - m^2  = 3.914000   2 m omega  = 3.914000
u-channel (p - k')^2 - m^2 = -1.978266   -2 m omega' = -1.978266
p'^2 = 1.000000000000  (on shell)
```

The u-channel electron is closer to its mass shell, so its propagator is larger: the outgoing photon is softer than the incoming one, and emitting it first costs less.

#### Gauge Invariance Needs Both Diagrams

[§8.3.2](08-photons.md#832-the-ward-identity) showed that an amplitude `M = ε_μM^μ` with an external photon obeys the *Ward identity* `k_μM^μ = 0`. Its origin is gauge invariance: `ε^μ` is defined only up to `ε^μ → ε^μ + ck^μ`, the momentum-space image of `A_μ → A_μ + ∂_μλ`, and a physical amplitude must not care. For Compton scattering we can verify it directly, and find that each diagram alone fails.

Replace `ε` by `k` in the s-channel term. With `(p̸ − m)u = 0`, `k̸p̸ = 2p·k − p̸k̸` and `k̸k̸ = k² = 0`,

    (p̸ + k̸ + m)k̸ u = [(p̸ + m)k̸ + k̸k̸] u = [2p·k − k̸(p̸ − m)] u = 2p·k u,

so the propagator cancels its own denominator and the s-channel term becomes `−e² ū′ε̸′*u`. In the u-channel term, with `ū′(p̸′ − m) = 0` and `p − k′ = p′ − k`,

    ū′k̸(p̸′ − k̸ + m) = ū′[2k·p′ − (p̸′ − m)k̸ − k̸k̸] = 2k·p′ ū′ = 2p·k′ ū′,

using `k·p′ = k·(p + k − k′) = p·k − k·k′ = p·k′` from [§10.1.1](#1011-the-compton-formula). Divided by `−2p·k′`, the u-channel term becomes `+e² ū′ε̸′*u`. The two cancel. Neither diagram is gauge invariant; only the sum is. This is general: the Ward identity holds only once the photon has been attached at every possible place along the charged line. It is like a bank fee charged on one instalment of a bill and refunded on the other: no single instalment shows the true cost, only the total does, and the term `ck^μ` is such a fee.

**Example 10.7** (The Ward identity diagram by diagram). The program writes the amplitude with open photon indices, `M^{μν}` (`μ` incoming, `ν` outgoing), from explicit spinors `qft.dirac_spinor_u` and the matrices `qft.dirac_gamma_matrices()`. It contracts the incoming index with `k_μ`, the outgoing one with a physical polarization along `y`, and prints each diagram, the sum, and the predicted size `|ū′ε̸′u|`:

```text
--- Example 10.7: The Ward identity diagram by diagram
replace eps(k) by k; outgoing photon eps' = y-polarized; k = 1.957, theta = 60 deg
  spins (s, s')   |s-channel|    |u-channel|    |sum|        |u'bar eps' u|
    (0, 0)         0.703199      0.703199      < 1e-12      0.703199
    (0, 1)         1.200519      1.200519      < 1e-12      1.200519
    (1, 0)         1.200519      1.200519      < 1e-12      1.200519
    (1, 1)         0.703199      0.703199      < 1e-12      0.703199
```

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

```text
--- Example 10.8: Transverse polarizations against -g
k = 1.957, theta = 60 deg, sum over electron spins, |M|^2 / e^4 (not averaged)
  both diagrams :  transverse sum 13.87146727   g_{mu a} g_{nu b} M^{mu nu} M^{a b}* 13.87146727
  s-channel only:  transverse sum 15.78546727   g_{mu a} g_{nu b} M^{mu nu} M^{a b}* 10.22021210
  Klein-Nishina 4 x 2(P + 1/P - sin^2 theta) = 13.87146727
```

With both diagrams the two sums agree and equal four times the Klein–Nishina numerator (nothing has been averaged yet). With the s-channel alone they disagree badly, 15.79 against 10.22: the shortcut fails for an amplitude that is not gauge invariant, and a calculation that kept one diagram and used `−g` would not even get the right wrong answer.

#### The Trace

With `−g` for both photons and `Σ_s u ū = p̸ + m` ([§7.2.3](07-dirac-field.md#723-spin-sums-and-completeness)) for both electrons, the spin sum closes into one trace, as in [§9.2.2](09-qed-tree-level.md#922-spin-sums-and-traces):

    ¼Σ|M|² = (e⁴/4) g_{μα}g_{νβ} Tr[(p̸′ + m) Γ^{μν} (p̸ + m) Γ̄^{αβ}],

where `Γ^{μν}` is the bracket in the amplitude and `Γ̄ = γ⁰Γ†γ⁰` reverses the order of the gamma matrices. There are four terms (two squares, two interferences), each a trace of up to eight gamma matrices, reduced with `γ^μγ_μ = 4`, `γ^μa̸γ_μ = −2a̸`, `γ^μa̸b̸γ_μ = 4a·b`, `γ^μa̸b̸c̸γ_μ = −2c̸b̸a̸` and the trace theorems of [§9.2.2](09-qed-tree-level.md#922-spin-sums-and-traces). Peskin and Schroeder (1995) carry the algebra through in their section 5.5. The result is

    ¼Σ|M|² = 2e⁴ [ p·k′/p·k + p·k/p·k′ + 2m²(1/p·k − 1/p·k′) + m⁴(1/p·k − 1/p·k′)² ].

In the rest frame `p·k = mω` and `p·k′ = mω′`, and the Compton formula gives `1/p·k − 1/p·k′ = (ω′ − ω)/(mωω′) = −(1 − cos θ)/m²`. The last two terms become `−2(1 − cos θ) + (1 − cos θ)² = −sin²θ`, so

    ¼Σ|M|² = 2e⁴ [ ω′/ω + ω/ω′ − sin²θ ].

This is the Klein–Nishina numerator. The `−sin²θ` is the classical dipole pattern, and `ω′/ω + ω/ω′ ≥ 2` with equality only when the photon keeps its energy; at low energy the bracket tends to `1 + cos²θ`, Thomson's distribution.

**Example 10.9** (Four routes to the spin-averaged |M|²). The program computes `¼Σ|M|²/e⁴` four ways: `qft.compton_msq_spinors` sums the sixteen amplitudes from explicit spinors and transverse polarization vectors with no `−g` anywhere; a helper multiplies the 4×4 matrices and takes the trace numerically with the `−g` sums; a second helper evaluates the invariant dot-product formula; and the last column is `2(P + 1/P − sin²θ)` with `P = ω′/ω`:

```text
--- Example 10.9: Four routes to the spin-averaged |M|^2
    k     theta   16 spinor amps   numerical traces   dot products   2(P + 1/P - sin^2)
    0.001   60.0      2.50000050       2.50000050       2.50000050       2.50000050
    1.957   60.0      3.46786682       3.46786682       3.46786682       3.46786682
   50.000  150.0    188.12374900     188.12374900     188.12374900     188.12374900
```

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

```text
--- Example 10.10: Lab-frame phase space
dsigma/dOmega / r_e^2 from |M|^2 and the numerical Jacobian |d(omega' + E')/d omega'|
    k     theta   Jacobian (numeric)   m omega/(omega' E')   from |M|^2      klein_nishina_dcs
   0.100   30.0     1.01205948          1.01205948          0.85210357      0.85210357
   1.957   60.0     1.00540341          1.00540341          0.22147786      0.22147786
  10.000  120.0     1.54216867          1.54216867          0.02990723      0.02990723
```

The Jacobian matches its closed form, and the cross section built from it reproduces `klein_nishina_dcs`. The Jacobian is near 1 where the electron barely moves and reaches 1.54 at `k = 10`, 120°, where the recoiling electron absorbs most of any change in `ω′`.

#### From Thomson to Forward Peaking

As `k → 0`, `ω′/ω → 1` and the formula becomes `(r_e²/2)(1 + cos²θ)`, the unpolarized Thomson result of Exercise 10.4: quantum mechanics reproduces the classical theory in its own domain. As `k` grows, `(ω′/ω)²` falls at large angles, where the loss is largest, and the distribution swings forward. Exactly forward, `ω′ = ω` and `sin θ = 0`, so `dσ/dΩ = r_e²` at every energy.

**Example 10.11** (The angular distribution). The program tabulates `klein_nishina_dcs` from 0° to 180° for four energies, with the Thomson row for comparison, and checks the forward value `r_e²` and the backward value `½(1 + 2k)⁻²[(1 + 2k)⁻¹ + 1 + 2k]` at every energy:

```text
--- Example 10.11: The angular distribution
dsigma/dOmega / r_e^2;  photon in along theta = 0
     k            0      30      60      90     120     150     180   back/forward
    0.001    1.0000  0.8748  0.6244  0.4990  0.6231  0.8717  0.9960   0.9960
    0.100    1.0000  0.8521  0.5680  0.4170  0.4800  0.6319  0.7060   0.7060
    1.957    1.0000  0.5663  0.2215  0.1312  0.1110  0.1067  0.1060   0.1060
   10.000    1.0000  0.2299  0.0752  0.0417  0.0299  0.0252  0.0239   0.0239
  Thomson    1.0000  0.8750  0.6250  0.5000  0.6250  0.8750  1.0000
```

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

```text
--- Example 10.12: The total cross section: quadrature against closed form
     k      quadrature    closed form   sigma/sigma_T
     0.010   8.21427640    8.21427640    0.98050702
     0.100   7.04837800    7.04837800    0.84133815
     1.957   2.65975256    2.65975256    0.31748457
    10.000   1.02842980    1.02842980    0.12275976
  1000.000   0.02541606    0.02541606    0.00303382
(the closed form and quadrature are in units of r_e^2; sigma_T = 8 pi/3 = 8.37758041)
closed form at k = 1e-6 off by more than 1e-6: yes (cancellation in the 1/k^3 term)
```

Quadrature and closed form agree to all printed digits. Even at `k = 0.01` the cross section is 2% below Thomson, at 1 MeV it is down to 0.317 `σ_T`, and at `k = 1000` to 0.0030 `σ_T`. At `k = 10⁻⁶` the closed form misses by more than `10⁻⁶`, as the rounding estimate predicts: an exact formula is not the same as an accurate program.

#### High Energies: The Logarithmic Fall

For `k ≫ 1` keep the leading terms: `ln(1 + 2k) ≈ ln 2k`, the first term tends to `(1/k²)(k − ln 2k) ≈ 1/k`, the second is `ln 2k/(2k)` and the third `−3/(4k)`. Together,

    σ ≈ (πr_e²/k)(ln 2k + ½),   σ/σ_T ≈ (3/8k)(ln 2k + ½).

The cross section falls almost as `1/ω`. Its origin is the forward peak of Example 10.11: only a cone with `k(1 − cos θ) ≲ 1`, of solid angle about `2π/k`, scatters with anything like Thomson's strength. The peak keeps its height and narrows, so its area shrinks; the logarithm comes from the slow `1/x` tail outside the cone.

**Example 10.13** (The high-energy logarithm). The program compares the closed form with the asymptote for `k` from 10 to 10⁴:

```text
--- Example 10.13: The high-energy logarithm
     k       sigma/sigma_T    (3/8k)(ln 2k + 1/2)    ratio
        10    0.12275976       0.13108996          1.0679
       100    0.02151062       0.02174369          1.0108
      1000    0.00303382       0.00303784          1.0013
     10000    0.00039007       0.00039013          1.0001
```

The asymptote lies above throughout. It is 7% high at `k = 10` and good to 0.13% only at `k = 1000`, a guide to the trend rather than a formula for the 1–10 MeV range where shielding is designed.

#### Gamma Rays in Matter

Here the classical failure costs something. A photon beam in matter falls off as `e^{−μx}` with `μ = n_eσ` for Compton scattering on `n_e` electrons per unit volume (free electrons, good far above atomic binding energies). Between about 0.1 and 10 MeV in light materials Compton scattering dominates: the photoelectric effect has died away and pair production has not yet taken over. Thomson's theory predicts the same `μ` at every energy; Klein–Nishina says matter grows steadily more transparent.

**Example 10.14** (Gamma rays in water). Water has 10 electrons per molecule and a molar mass of 18.015 g/mol. The program computes the electrons per gram, the Klein–Nishina cross section per electron, the mass attenuation coefficient `μ/ρ = (n_e/ρ)σ` and the half-value layer `ln 2/μ` for water of density 1 g/cm³, against Thomson's:

```text
--- Example 10.14: Gamma rays in water
electrons per gram of water: 3.3428e+23
  E [MeV]     k      sigma_KN [b]   mu/rho [cm^2/g]   half-value layer [cm]   Thomson HVL [cm]
     0.1    0.1957     0.49275        0.16472               4.21              3.12
     1.0    1.9570     0.21121        0.07060               9.82              3.12
    10.0   19.5695     0.05099        0.01704              40.67              3.12
Thomson underestimates the half-value layer at  1.0 MeV by a factor 3.15
Thomson underestimates the half-value layer at 10.0 MeV by a factor 13.05
```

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

## 10.3 Mott Scattering

An electron scattered by a nucleus is Rutherford's problem with a relativistic, spinning electron, which Mott (1929) solved with the Dirac equation. In field theory it is the simplest process with an *external field*: the heavy nucleus is a fixed classical source of the potential, not a particle to be scattered. The electron's spin then reshapes the angular distribution through helicity conservation.

### 10.3.1 Scattering off a Static Charge

Treat the nucleus of charge `Z|e| = −Ze` as infinitely heavy and at rest at the origin. It produces the Coulomb potential `A⁰(x) = −Ze/(4π|x|)` and no vector potential.

#### An External Potential

The QED interaction is `H_int = e∫d³x ψ̄γ^μψ A_μ` ([Chapter 9](09-qed-tree-level.md)), with the sign of the electron charge absorbed into the convention; the overall sign of an amplitude never matters for a cross section. When `A_μ` is a given classical function, there are no photon operators to contract, and to first order

    ⟨p′|iT|p⟩ = −ie ū(p′)γ^μu(p) Ã_μ(p′ − p),   Ã_μ(q) = ∫d⁴x e^{iq·x} A_μ(x).

This is one vertex with the photon line replaced by the Fourier transform of the background. For a static potential the time integral gives `2πδ(E′ − E)`: energy is conserved because the potential does not change in time, but momentum is not, because the potential is not translation invariant. The nucleus absorbs any momentum transfer `q = p′ − p` without taking energy, as an infinitely heavy body does. So the amplitude is defined by `⟨p′|iT|p⟩ = iM · 2πδ(E′ − E)`, with a one-dimensional δ-function instead of the four-dimensional one of [§6.3.1](06-scattering.md#631-from-the-amplitude-to-a-rate).

The Fourier transform of the Coulomb potential is `1/|q|²`. The integral does not converge absolutely; the standard cure is to screen the potential, `e^{−μr}/(4πr)`, transform to `1/(|q|² + μ²)`, and let `μ → 0`. The screening is physical: the atomic electrons cancel the nuclear charge beyond the atomic radius. So

    Ã⁰(q) = −Ze/|q|²,   M = Ze² ū(p′)γ⁰u(p)/|q|²,   |q|² = 4p² sin²(θ/2),

with `p = |p| = |p′|` since the energy is unchanged. The `1/|q|²` is the photon propagator at zero energy transfer: the nucleus exchanges with the electron a photon of purely spatial momentum.

**Example 10.15** (Fourier transform of a screened Coulomb potential). For a radial function the transform is `(4π/q)∫₀^∞ r sin(qr) V(r) dr`. The program evaluates this oscillatory integral with SciPy's Fourier-weighted quadrature for screening lengths `1/μ` from 1 to 1000 and compares with `1/(q² + μ²)`:

```text
--- Example 10.15: Fourier transform of a screened Coulomb potential
V(r) = e^{-mu r}/(4 pi r);  V~(q) = (4 pi/q) int r sin(qr) V(r) dr  vs  1/(q^2 + mu^2)
    mu       q     V~(q) by quadrature    1/(q^2 + mu^2)     1/q^2
   1.000    1.0      0.5000000000         0.5000000000    1.0000000000
   1.000    3.0      0.1000000000         0.1000000000    0.1111111111
   0.100    1.0      0.9900990099         0.9900990099    1.0000000000
   0.100    3.0      0.1109877913         0.1109877913    0.1111111111
   0.001    1.0      0.9999990000         0.9999990000    1.0000000000
   0.001    3.0      0.1111110988         0.1111110988    0.1111111111
```

The quadrature reproduces `1/(q² + μ²)` to ten digits, and as the screening length grows the result approaches the Coulomb `1/q²`. Screening matters only for `q` of order `μ`, which for an atom means angles far too small to separate from the beam.

#### Rutherford Recovered

The cross section is the rate per incident flux, as in [§6.3.1](06-scattering.md#631-from-the-amplitude-to-a-rate), but with the one-dimensional δ-function:

    dσ = (1/(2E · v)) |M|² d³p′/((2π)³ 2E′) 2πδ(E′ − E).

With `d³p′ = p′E′ dE′ dΩ`, the δ-function sets `E′ = E`, and with `v = p/E`,

    dσ/dΩ = |M|²/(16π²)

for any static source. This is the Born approximation of non-relativistic quantum mechanics (the advanced quantum mechanics book, §6.2.1) in relativistic dress. There `dσ/dΩ = |f|²` with `f = −(m/2π)Ṽ(q)`; here `ū′γ⁰u ≈ 2m` for slow electrons of unchanged spin, so `M ≈ 2mṼ` and `|M|²/(16π²) = |f|²`. The `2m` is the relativistic normalization of states chosen in [§3.3.1](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states).

For a *spinless* particle of the same charge, scalar QED replaces `ū′γ^μu` by `(p + p′)^μ`, whose time component is `2E`. Then `|M|² = Z²e⁴(2E)²/|q|⁴` and

    dσ/dΩ = Z²α²E²/(4p⁴ sin⁴(θ/2))   (spinless),

Rutherford's formula with relativistic kinematics, the course's `qft.rutherford_dcs`. With `E → m` and `p² = 2mT` it becomes the classical `(Zα/(4T))²/sin⁴(θ/2)` of the advanced quantum mechanics book, §6.2.2. That classical mechanics, the Born approximation and the exact quantum result agree for `1/r` is a famous coincidence of the Coulomb potential, not a general rule.

**Example 10.16** (Rutherford recovered). The program compares `rutherford_dcs` for a slow electron, `p = 0.01m_e`, with the non-relativistic formula, and evaluates the Rutherford and Mott cross sections for a 1 GeV electron on gold (`Z = 79`) at 90°:

```text
--- Example 10.16: Rutherford recovered
p = 0.01 m_e, theta = 30.0: relativistic Rutherford / (alpha/4T)^2/sin^4 = 1.000050
p = 0.01 m_e, theta = 90.0: relativistic Rutherford / (alpha/4T)^2/sin^4 = 1.000050
gold, p = 1 GeV, 90 deg: Rutherford 0.33234179 GeV^-2/sr = 129.4070 ub/sr
                         Mott       0.16617094 GeV^-2/sr = 64.7035 ub/sr
```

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

```text
--- Example 10.17: The Mott factor from spinors
1/2 sum |u'bar gamma^0 u|^2 / (4E^2)  vs  1 - beta^2 sin^2(theta/2)
  p = 0.000511 GeV, theta =  90.0:  0.75000000  vs  0.75000000
  p = 1.000000 GeV, theta =  90.0:  0.50000013  vs  0.50000013
  p = 1.000000 GeV, theta = 170.0:  0.00759638  vs  0.00759638
gold at 1 GeV, 90 deg: |M|^2/(16 pi^2) from spinors = 0.16617094 GeV^-2; mott_dcs = 0.16617094
```

At `p = m_e`, `β² = ½` and the factor at 90° is 0.75. At 1 GeV, `β² = 1 − 2.6 × 10⁻⁷`; the factor at 90° is `½` plus that tiny excess, and at 170° it is `cos²85° = 0.0076`. Spinor sum, trace and cross section agree.

#### Helicity and the Missing Backscatter

Why should a spinning electron refuse to bounce straight back off a nucleus that a spinless particle bounces back from happily? The answer is conservation of *helicity*, the spin component along the motion (the advanced quantum mechanics book, §12.2.3). In the Dirac representation a spinor of helicity `h = ±1` is `u(p, h) = (√(E + m) χ_h, h|p| χ_h/√(E + m))`, with `σ·p̂ χ_h = hχ_h`. Since `γ⁰γ⁰ = 1`, `ū′γ⁰u = u′†u = χ′†χ[(E + m) + hh′(E − m)]`: the bracket is `2E` without a flip and `2m` with one. The overlap of two-spinors along `p̂` and `p̂′` is `cos(θ/2)` for equal helicities and `sin(θ/2)` in magnitude for opposite ones. So

    |ū′γ⁰u|²/(4E²) = cos²(θ/2)   (no flip),      (m/E)² sin²(θ/2)   (flip),

whose sum is `1 − β² sin²(θ/2)`: Mott's factor split exactly into its two parts at every energy. The flip is suppressed by `m/E`, because a vector coupling preserves the helicity of a massless particle, the chirality conservation [§9.3.2](09-qed-tree-level.md#932-why-1--cos²θ-helicity) used to explain `1 + cos²θ`. The no-flip amplitude vanishes at 180° by angular momentum. An electron moving along `+z` with helicity `+½` has `J_z = +½`; sent straight back with the same helicity it has `J_z = −½`. A spherically symmetric static source cannot change `J_z`, and a particle moving along the `z` axis has no orbital `L_z`, so that amplitude must vanish. The flip, which conserves `J_z`, is allowed only up to `m/E`. A fast electron is like a rifle bullet whose spin is locked to its flight: it can come back only by reversing its spin relative to its motion, which the vector interaction will not do.

The structure survives beyond first order. For a massless Dirac particle in any electrostatic potential, chirality is exactly conserved, so the suppression of backscattering does not depend on the Born approximation. The magnitude of the Mott formula does: higher orders bring corrections of relative order `Zα`, which for gold (`Zα = 0.58`) are large; Mott's original paper already went beyond first order.

**Example 10.18** (Helicity amplitudes). The program builds helicity spinors with a helper, checks that they are eigenvectors of the helicity operator with `ūu = 2m`, and computes `|ū′(h′)γ⁰u(+)|²/(4E²)` for both final helicities, against `cos²(θ/2)`, `(m/E)² sin²(θ/2)` and the spin-summed `mott_spin_factor_spinors`:

```text
--- Example 10.18: Helicity amplitudes
|u'bar(h') gamma^0 u(+)|^2 / (4E^2), incoming helicity +, along z
   p [GeV]   theta   no flip (h' = +)   cos^2(theta/2)   flip (h' = -)   (m/E)^2 sin^2(theta/2)
   0.000511   90.0     5.000000e-01       5.000000e-01     2.500000e-01      2.500000e-01
   1.000000   90.0     5.000000e-01       5.000000e-01     1.305599e-07      1.305599e-07
   1.000000  180.0     0                  0                2.611199e-07      2.611199e-07
```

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

## 10.4 Bhabha Scattering and Crossing

Electron–positron elastic scattering, `e⁻e⁺ → e⁻e⁺`, was first computed by Bhabha (1936). It is `e⁺e⁻ → μ⁺μ⁻` with the muons replaced by electrons, and that one change doubles the diagrams: since the final particles are the same species as the initial ones, the pair can exchange a photon and fly on, or annihilate into a photon that makes a new pair. The two interfere with a sign fixed by Fermi statistics. The process also shows that apparently different reactions are one function of the Mandelstam variables, a property called crossing.

### 10.4.1 Two Diagrams and a Fermi Sign

Label the reaction `e⁻(p₁) e⁺(p₂) → e⁻(p₃) e⁺(p₄)` in the CM frame, with the outgoing electron at angle `θ` to the incoming one.

#### Exchange and Annihilation

In the *t-channel* diagram the pair exchanges a virtual photon of momentum `p₁ − p₃` and keeps its identities, with propagator `1/t`, `t = (p₁ − p₃)²`. In the *s-channel* diagram the pair annihilates into a photon of momentum `p₁ + p₂` that makes the final pair, with propagator `1/s`. Reading the fermion lines backwards as in [§9.1.3](09-qed-tree-level.md#913-reading-a-diagram), the t-channel lines are `ū₃γ^μu₁` and `v̄₂γ_μv₄`, the s-channel lines `v̄₂γ_μu₁` (annihilation) and `ū₃γ^μv₄` (creation). With a relative sign `η` still to be found,

    M = e² { [ū₃γ^μu₁][v̄₂γ_μv₄]/t + η [ū₃γ^μv₄][v̄₂γ_μu₁]/s }.

With energy `√s/2` and momentum `p` for each particle in the CM frame,

    t = −2p²(1 − cos θ),   u = −2p²(1 + cos θ),   s + t + u = 4m²,

which for `m → 0` become `t = −(s/2)(1 − cos θ)` and `u = −(s/2)(1 + cos θ)`. The s-channel photon is timelike (`s > 0`), carrying energy but no momentum; the t-channel photon is spacelike (`t < 0`), carrying momentum but no energy, like the Coulomb photon of [Sub chapter 10.3](#103-mott-scattering). At small angles `t → 0`, and the t-channel will dominate everything.

**Example 10.19** (Bhabha kinematics). The program builds the momenta with `qft.qed_cm_kinematics` at `√s = 10 GeV`, `cos θ = 0.5`, with the physical electron mass, and computes the invariants with `qft.mandelstam_invariants`:

```text
--- Example 10.19: Bhabha kinematics
sqrt(s) = 10 GeV, cos theta = 0.5: s = 100.000000, t = -25.000000, u = -74.999999 GeV^2
s + t + u = 1.044480e-06 GeV^2 = 4 m_e^2 = 1.044480e-06
```

`s = 100`, `t = −25` and `u = −75 GeV²` up to the electron mass, which shifts `u` in the sixth decimal, and `s + t + u = 4m_e²` exactly.

#### Where the Minus Sign Comes From

The sign `η` is not a convention. Both diagrams come from the same second-order term of the Dyson series and differ in which field operator destroys or creates which particle. The field `ψ` contains `a` (destroy an electron) and `b†` (create a positron), and `ψ̄` contains `a†` and `b`, as in [§7.4.1](07-dirac-field.md#741-mode-expansion-and-the-sign-problem). The t-channel uses `a₃†a₁` at one vertex and `b₂b₄†` at the other, which normal-orders to `−b₄†b₂`. The s-channel uses `a₃†b₄†` (create the final pair) and `b₂a₁` (destroy the initial one). To carry the initial state `a₁†b₂†|0⟩` to the final state `a₃†b₄†|0⟩`, the operators must be moved past one another, and each exchange of two fermion operators costs a sign. The two strings need numbers of exchanges that differ by an odd number.

This is the rule [§9.1.3](09-qed-tree-level.md#913-reading-a-diagram) stated as "diagrams that differ by exchanging two identical fermions carry a relative −1", the field-theory face of the Pauli principle. The scalar operators of [Chapter 3](03-canonical-quantization.md) commuted, and every Wick contraction came with `+`. Fermion operators anticommute, and the order in which they meet is recorded in the sign.

**Example 10.20** (The Fermi sign from operator algebra). Rather than count exchanges by hand, the program represents the four modes (`a₁`, `b₂`, `a₃`, `b₄`) as 16×16 matrices with `qft.jordan_wigner_annihilators(4)` from [§7.4.1](07-dirac-field.md#741-mode-expansion-and-the-sign-problem), which obey the anticommutation relations exactly, and evaluates the two operator strings between the initial and final states:

```text
--- Example 10.20: The Fermi sign from operator algebra
<f| (a3^dag a1)(-b4^dag b2) |i> = -1   (t-channel operator string)
<f| (a3^dag b4^dag)(b2 a1)  |i> = +1   (s-channel operator string)
relative sign = -1
```

The t-channel string gives `−1`, the s-channel string `+1`. With the spinor factors in the order written above, `η = −1`:

    M = e² { [ū₃γ^μu₁][v̄₂γ_μv₄]/t − [ū₃γ^μv₄][v̄₂γ_μu₁]/s }.

The overall sign of `M` is unobservable; only the relative one matters.

#### What the Sign Does

The course function `qft.bhabha_msq_spinors` sums the sixteen spin amplitudes from explicit spinors and takes `relative_sign` as an argument, so the sign can be tested directly.

**Example 10.21** (What the sign does to the cross section). At `√s = 10 GeV`, `cos θ = 0.5`, the program evaluates `bhabha_msq_spinors` with both signs and decomposes the massless result into the three terms of [§10.4.2](#1042-the-squared-amplitude-and-crossing):

```text
--- Example 10.21: What the sign does to the cross section
sqrt(s) = 10 GeV, cos theta = 0.5, (1/4) sum |M|^2 / e^4:
  spinors, relative sign -1: 42.250000     relative sign +1: 60.250001
  t-channel 50.0000 + s-channel 1.2500 + interference -9.0000 = 42.2500
  wrong sign / right sign = 1.4260
```

The physical sign gives `50 + 1.25 − 9 = 42.25` (in units of `e⁴`); the wrong sign flips the interference and gives 60.25, a cross section 43% too large at this angle. Bhabha scattering has been measured far better than that, so the minus sign required by Fermi statistics is an experimental fact, confirmed at every electron–positron collider.

#### Exercises

**Exercise 10.18.** For Møller scattering, `e⁻(p₁)e⁻(p₂) → e⁻(p₃)e⁻(p₄)`, write the two diagrams and their relative sign. Which Mandelstam variables appear in the propagators?

<details><summary>Answer</summary>

Both exchange a photon: directly, with momentum `p₁ − p₃` (propagator `1/t`), and crossed, with `p₁ − p₄` (propagator `1/u`). `M = e²{[ū₃γ^μu₁][ū₄γ_μu₂]/t − [ū₄γ^μu₁][ū₃γ_μu₂]/u}`, the minus sign because swapping the identical final electrons is an odd permutation of fermion operators. There is no annihilation diagram, since two electrons cannot annihilate, and the total cross section needs the `½` for identical particles of [§6.4.3](06-scattering.md#643-identical-particles).

</details>

**Exercise 10.19.** Show that the interference of the two Bhabha diagrams, summed over spins, is a single trace, and evaluate it for massless electrons.

<details><summary>Answer</summary>

With `A = [ū₃γ^μu₁][v̄₂γ_μv₄]` and `B* = [v̄₄γ^νu₃][ū₁γ_νv₂]`, the spinors chain into one loop: `Σ AB* = Tr[p̸₃γ^μp̸₁γ_νp̸₂γ_μp̸₄γ^ν]`. The identity `γ^μa̸γ_νb̸γ_μ = −2b̸γ_νa̸` and then `γ_νp̸₁p̸₄γ^ν = 4p₁·p₄` give `−8(p₁·p₄)Tr[p̸₃p̸₂] = −32(p₁·p₄)(p₂·p₃) = −8u²`. In `¼Σ|M|²` the cross term is `¼e⁴ · 2 · η(−8u²)/(st) = 4e⁴u²/(st)` for `η = −1`, negative because `t < 0 < s`.

</details>

### 10.4.2 The Squared Amplitude and Crossing

With the sign fixed, the spin sum proceeds as in [Chapter 9](09-qed-tree-level.md). Two of the three terms are squared amplitudes of processes we already know, with their variables relabelled.

#### The Three Terms

Squaring `M` gives the squared t-channel term and the squared s-channel term, each a product of two traces, and the single-trace interference of Exercise 10.19. For massless electrons,

    ¼Σ|M|² = 2e⁴ [ (s² + u²)/t² + 2u²/(st) + (t² + u²)/s² ].

The last term is `e⁺e⁻ → μ⁺μ⁻` from [Chapter 9](09-qed-tree-level.md): the annihilation diagram does not care which lepton pair it makes. The first is the same function with `s ↔ t`. The middle term, `4e⁴u²/(st)`, is always negative because `s` and `t` have opposite signs. The t-channel term grows as `1/(1 − cos θ)²` forward, the s-channel term is the gentle `1 + cos²θ`, and the interference sits between. The course evaluates the formula as `qft.bhabha_msq_massless(s, t, u)` and the cross section `|M|²/(64π²s)` ([§6.3.3](06-scattering.md#633-the-cm-cross-section-and-laboratory-units)) as `qft.bhabha_dcs`.

**Example 10.22** (The massless formula against spinors). At `√s = 10 GeV` the program compares `bhabha_msq_spinors` (physical electron mass, sign `−1`) with `bhabha_msq_massless` over a range of angles and prints the three terms:

```text
--- Example 10.22: The massless formula against spinors
sqrt(s) = 10 GeV;  (1/4) sum |M|^2 / e^4
  cos theta   spinors (m_e kept)   massless formula   t-channel   s-channel   interference
    -0.80           4.089383           4.089383       2.4938     1.6400      -0.0444
     0.00           9.000000           9.000000      10.0000     1.0000      -2.0000
     0.50          42.250000          42.250000      50.0000     1.2500      -9.0000
     0.90        1451.610015        1451.610000    1522.0000     1.8100     -72.2000
     0.99      158411.961754      158411.960100   159202.0000     1.9801    -792.0200
```

Spinors and formula agree to about one part in 10⁸; the differences visible at forward angles are the electron-mass corrections the massless formula drops. The t-channel term rises from 2.5 at `cos θ = −0.8` to 159,202 at `cos θ = 0.99` while the s-channel term stays between 1 and 2. The interference is about a fifth of the total near 90° and 0.5% of it at `cos θ = 0.99`.

#### Crossing Symmetry

That the t-channel term is the muon-pair result with `s ↔ t` is an example of *crossing symmetry*. The same field operator `ψ` destroys an incoming electron and creates an outgoing positron, and the amplitude is one analytic function of the momenta. So the amplitude with an incoming particle of momentum `p` continues into the amplitude with an outgoing antiparticle of momentum `−p`, and negated momenta permute the Mandelstam variables.

Take `e⁻(p₁)e⁺(p₂) → μ⁻(p₃)μ⁺(p₄)` and move the positron to the final state as an electron of momentum `p₃′ = −p₂`, and the `μ⁻` to the initial state as a `μ⁺` of momentum `p₂′ = −p₃`. The new reaction is `e⁻μ⁺ → e⁻μ⁺`; the old `s = (p₁ + p₂)²` becomes `(p₁ − p₃′)² = t′`, the old `t` becomes `s′`, and `u` is unchanged. So

    ¼Σ|M(e⁻μ⁺ → e⁻μ⁺)|² = 2e⁴(s² + u²)/t².

At tree level a single photon exchange gives the same `¼Σ|M|²` for either muon charge, so this is also the result for `e⁻μ⁻ → e⁻μ⁻`.

In the spin sums each fermion moved across contributes `−1`, because `Σuū = p̸ + m` becomes `−(p̸′ − m) = −Σvv̄` at `p = −p′`; two are moved here, and the signs cancel. A crossed process is a musical phrase played with the instruments swapped: same notes, new roles. In the variables of the annihilation, `e⁺e⁻ → μ⁺μ⁻` lives where `s > 0` and `t < 0`, and `e⁻μ⁺ → e⁻μ⁺` where `t > 0` and `s < 0`: two physical regions of one function, separated by a region no experiment can reach.

**Example 10.23** (Crossing: electron–muon scattering). A helper in the program computes `¼Σ|M|²` for `e⁻μ⁻ → e⁻μ⁻` directly from its single diagram, `M = (e²/t)[ū₃γ^μu₁][ū₄γ_μu₂]`, with explicit spinors for both masses, and compares it with `2(s² + u²)/t²` and with the crossed function `qft.ee_mumu_msq_massless(t, s, u)`:

```text
--- Example 10.23: Crossing: electron-muon scattering
e- mu- -> e- mu- at sqrt(s) = 20 GeV, (1/4) sum |M|^2 / e^4
  cos theta   spinors (masses kept)   2(s^2 + u^2)/t^2   e+e- -> mu+mu- formula with s <-> t
    -0.50            3.777877              3.778175           3.778175
     0.00           10.000447             10.000893          10.000893
     0.50           50.002679             50.003573          50.003573
```

The crossed formula is the `e⁻μ⁻` formula, and the spinor calculation agrees with both up to muon-mass corrections of order `10⁻⁴`. The Bhabha t-channel term of Example 10.21, 50, is `ee_mumu_msq_massless(−25, 100, −75)`.

#### Exercises

**Exercise 10.20.** Evaluate the Bhabha `¼Σ|M|²` at `θ = 90°` in the CM frame, and `dσ/dΩ` there at `√s = 10 GeV`.

<details><summary>Answer</summary>

`t = u = −s/2`: the terms are 5, −1 and ½, so `¼Σ|M|² = 2e⁴ · 4.5 = 9e⁴` and `dσ/dΩ = 9α²/(4s) = 0.46654 nb/sr` at 10 GeV, nine times the muon-pair value at that angle.

</details>

**Exercise 10.21.** Tree-level `e⁺e⁻ → μ⁺μ⁻` has no forward–backward asymmetry ([§9.3.2](09-qed-tree-level.md#932-why-1--cos²θ-helicity)). Does Bhabha scattering? Why?

<details><summary>Answer</summary>

Strongly. The t-channel term `∝ 1/(1 − cos θ)²` is not symmetric under `cos θ → −cos θ`: the outgoing electron prefers the incoming electron's direction, because small momentum transfers are far more likely than large ones. Example 10.22 has `¼Σ|M|²/e⁴ = 1452` at `cos θ = 0.9` against 4.1 at `cos θ = −0.8`. This is the kinematics of photon exchange, not parity violation.

</details>

### 10.4.3 Small Angles and Luminosity

The `1/t²` pole is the most useful feature of Bhabha scattering: it makes the small-angle rate enormous and its theory clean.

#### The 1/t² Pole

At small angles `t ≈ −sθ²/4` and `u ≈ −s`, so `¼Σ|M|² ≈ 2e⁴ · 2s²/t² = 64e⁴/θ⁴` and

    dσ/dΩ ≈ 16α²/(sθ⁴),

the Rutherford `1/θ⁴` of [Sub chapter 10.3](#103-mott-scattering), for the same reason: at small momentum transfer the exchanged photon is the Coulomb field between two charges. The muon-pair rate stays finite forward; Bhabha scattering grows without bound, the infinite range of the Coulomb force. No detector reaches `θ = 0`, where the beam travels, so the cross section between two angles is finite.

**Example 10.24** (Bhabha against muon pairs). The program compares `bhabha_dcs` with `ee_mumu_dcs` of [Chapter 9](09-qed-tree-level.md) at `√s = 10 GeV`, in nb/sr, and checks `bhabha_dcs` against `|M|²/(64π²s)` from `bhabha_msq_massless`:

```text
--- Example 10.24: Bhabha against muon pairs
sqrt(s) = 10 GeV;  dsigma/dOmega in nb/sr
  theta [deg]   Bhabha        e+e- -> mu+mu-    ratio
       5.0            57060        0.10328    5.5248e+05
      10.0           3539.5        0.10211         34663
      30.0           40.613       0.090716        447.69
      90.0          0.46654       0.051837             9
     150.0          0.20935       0.090716        2.3078
```

The ratio is 9 at 90°, 450 at 30° and half a million at 5°. Even at 150° Bhabha scattering is twice the muon rate, because its s-channel term *is* the muon rate and the t-channel term adds to it.

#### Counting Bhabhas to Measure Luminosity

A collider's *luminosity* `L` turns a cross section into a rate, `σL` events per second. Beam currents and bunch sizes give it only to a few per cent, so instead one counts a process of known cross section: `N` events of cross section `σ` mean `∫L dt = N/σ`. Small-angle Bhabha scattering is ideal. Its cross section is large, so statistics are excellent; it is pure photon exchange at small `|t|`, where QED is precise and the Z boson or unknown physics is suppressed by powers of `|t|/s`; and it depends on the detector only through its angles. The LEP luminometers were small calorimeters a few metres from the collision point covering a few tens of milliradians. Integrating the small-angle formula between `θ₁` and `θ₂`,

    σ ≈ ∫ 2πθ dθ · 16α²/(sθ⁴) = (16πα²/s)(1/θ₁² − 1/θ₂²).

**Example 10.25** (A small-angle luminometer). The program integrates the full tree-level `bhabha_dcs` over `30 < θ < 50 mrad` at `√s = 91.19 GeV`, the Z mass, and compares with the small-angle formula and with the pure-QED muon-pair cross section `4πα²/(3s)`:

```text
--- Example 10.25: A small-angle luminometer
sqrt(s) = 91.19 GeV, 30 < theta < 50 mrad (one side)
  sigma, full tree-level QED integral: 89.0645 nb
  sigma, (16 pi alpha^2/s)(1/theta_1^2 - 1/theta_2^2): 89.1285 nb
  for comparison, QED sigma(e+e- -> mu+mu-) over all angles: 0.01044 nb
```

The small-angle formula is 0.07% above the full integral: at these angles the t-channel pole is the whole story. One side of the luminometer sees about 89 nb, over eight thousand times the QED muon-pair cross section. On the Z peak the resonance raises the muon-pair rate far above its QED value, but still well below the luminometer's. Precision luminosity measurements start from this number and add radiative corrections, the Z contribution and the detector's exact acceptance.

#### Exercises

**Exercise 10.22.** How many Bhabha events per second and per hour does the luminometer of Example 10.25 record at `L = 10³¹ cm⁻²s⁻¹`?

<details><summary>Answer</summary>

`σ = 89.06 nb = 8.906 × 10⁻³² cm²`, so `σL = 0.89` per second, about 3200 per hour. A 0.1% statistical precision (10⁶ events) takes about 13 days, which is why luminometers sit where the cross section is largest.

</details>

**Exercise 10.23.** The luminosity depends on the inner angle through `1/θ₁²`. How precisely must `θ₁ = 30 mrad` be known for a 0.1% luminosity measurement with `θ₂ = 50 mrad`?

<details><summary>Answer</summary>

`δσ/σ = 2(δθ₁/θ₁)(1/θ₁²)/(1/θ₁² − 1/θ₂²) = 3.125 δθ₁/θ₁`, so 0.1% needs `δθ₁ = 9.6 μrad`: at 2.5 m from the collision point, an inner radius known to 24 μm. Luminometers are machined and surveyed accordingly.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- F. Mandl and G. Shaw, *Quantum Field Theory*, 2nd ed., Wiley, 2010.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- F. Halzen and A. D. Martin, *Quarks and Leptons: An Introductory Course in Modern Particle Physics*, Wiley, 1984.
- A. H. Compton, *A Quantum Theory of the Scattering of X-rays by Light Elements*, Physical Review, 1923.
- O. Klein and Y. Nishina, *Über die Streuung von Strahlung durch freie Elektronen nach der neuen relativistischen Quantendynamik von Dirac*, Zeitschrift für Physik, 1929.
- N. F. Mott, *The Scattering of Fast Electrons by Atomic Nuclei*, Proceedings of the Royal Society of London A, 1929.
- H. J. Bhabha, *The Scattering of Positrons by Electrons with Exchange on Dirac's Theory of the Positron*, Proceedings of the Royal Society of London A, 1936.
