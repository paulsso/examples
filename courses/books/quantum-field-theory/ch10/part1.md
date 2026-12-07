# Chapter 10 — More QED Processes: Compton, Mott and Bhabha

[Chapter 9](09-qed-tree-level.md) built the Feynman rules of quantum electrodynamics and applied them to `e⁺e⁻ → μ⁺μ⁻`: one diagram, two traces, and the answer `1 + cos²θ`. That process was chosen because nothing in it can go wrong. This chapter takes three processes in which something can, and in each the something is physics. In Compton scattering, `γe⁻ → γe⁻`, two diagrams are needed, and neither alone is gauge invariant. In Mott scattering, an electron off a nucleus, the electron's spin removes backscattering at high energy. In Bhabha scattering, `e⁺e⁻ → e⁺e⁻`, two diagrams interfere with a minus sign that only Fermi statistics can supply. Each is also a measurement that mattered: Compton's shift showed in 1923 that X-rays scatter as particles, the Klein–Nishina cross section underlies every gamma-ray shielding calculation, Mott's formula was the reference against which nuclear sizes were measured, and Bhabha scattering is how electron–positron colliders count their luminosity.

[Sub chapter 10.1](#101-compton-kinematics-and-the-classical-limit) treats Compton kinematics and the classical Thomson theory. [Sub chapter 10.2](#102-the-kleinnishina-formula) derives the Klein–Nishina formula, justifies the `−g_{μν}` polarization sum, and integrates the result. [Sub chapter 10.3](#103-mott-scattering) scatters an electron off a static charge, recovers Rutherford's formula and explains Mott's spin factor through helicity. [Sub chapter 10.4](#104-bhabha-scattering-and-crossing) adds annihilation to exchange in Bhabha scattering, derives the Fermi sign from the operator algebra, introduces crossing symmetry, and ends with the small-angle pole that makes Bhabha scattering a standard candle.

After the chapter you will be able to set up a tree-level amplitude with several diagrams, sum it over spins and polarizations in three independent ways, convert it into a laboratory cross section in barns, and say where the classical, the spinless and the "forget the sign" calculations go wrong, and by how much. The ingredients come from earlier chapters: the Dirac spinors and completeness relations of Chapter 7, the Ward identity of [Chapter 8](08-photons.md#832-the-ward-identity), the Feynman rules and traces of [Chapter 9](09-qed-tree-level.md) and the cross-section formulas of [Chapter 6](06-scattering.md#63-rates-phase-space-and-cross-sections). [Chapter 11](11-running-alpha.md) goes on to loops.

Conventions are those of the book: `ħ = c = 1`, with `ħc = 197.327 MeV·fm` and `1 GeV⁻² = 0.3894 mb`; metric `(+, −, −, −)`; gamma matrices in the Dirac representation, `γ⁰ = diag(1, 1, −1, −1)` and `γ^i = [[0, σ^i], [−σ^i, 0]]` in 2×2 blocks; spinors normalized to `ūu = 2m`, `v̄v = −2m`. No trace here contains `γ⁵`, so the sign of `ε^{0123}` never enters. As in [§9.1.1](09-qed-tree-level.md#911-minimal-coupling), `e` is the electron's charge, of either sign by convention, since only `e²` appears at tree level; `α = e²/4π`. Every number below is printed and checked by `book/examples/ch10.py`, which calls the course module `qft`; the notebook `notebooks/ch10-compton-mott-bhabha.ipynb` draws the figures described here in words.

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

@@OUT 10.1@@

The two agree to every digit. At `k = 1.296` one 90° scattering leaves the photon 44% of its energy, and the electron takes the other 374 keV.

#### A Shift Fixed by the Electron Mass

Invert the ratio and use `λ = 2π/ω`:

    1/ω′ − 1/ω = (1 − cos θ)/m,   so   λ′ − λ = (2π/m)(1 − cos θ) = λ_c(1 − cos θ),

with `λ_c = h/(m_e c) = 2.426 pm` the electron's *Compton wavelength*. The photon energy has dropped out: every photon scattered through a given angle is shifted by the same length. This is what Compton (1923) found with molybdenum X-rays on graphite, and why the quantum mechanics book, §1.2.2, used it as evidence for the photon's momentum. A classical wave scattered by a free charge comes out at its own frequency ([§10.1.2](#1012-thomson-scattering-and-the-classical-electron-radius)), so a shift of any size is the mark of a particle collision.

The collision has only one length to offer, and a fixed length is a very different fraction of different wavelengths: nothing to visible light, a few per cent of an X-ray, the whole story for a gamma ray.

**Example 10.2** (A shift fixed by the electron mass). The program scatters three photons through 90°: the 17.48 keV molybdenum Kα line of Compton's experiment, the caesium line and a 10 MeV gamma ray. It finds `ω′` by root finding on the mass shell, converts to wavelengths with `hc` from SI constants, and compares the shift with `qft.compton_shift(np.pi / 2)`:

@@OUT 10.2@@

The three shifts are identical while the fraction of energy kept falls from 97% to 5%. For the X-ray the shift is 3.42% of the wavelength, enough for Compton's crystal spectrometer. The 10 MeV photon comes out at 486 keV: at 90°, `ω′ = ω/(1 + k)` can never exceed `m`, however energetic the incoming photon.

#### The Recoil Electron and the Compton Edge

What the photon loses the electron gains, `T = ω − ω′`, which grows with `θ`. The largest energy a single scattering can give the electron is at `θ = π`:

    T_max = ω · 2k/(1 + 2k).

In a gamma-ray detector, photons that Compton-scatter once and escape deposit only `T`, which ranges from 0 to `T_max`. The spectrum shows a flat *Compton continuum* ending at a fairly sharp *Compton edge*, below the *photopeak* of fully absorbed photons. The gap `ω − T_max = ω/(1 + 2k)` is the energy of the backscattered photon, which approaches `m/2 = 255.5 keV` for energetic photons; photons backscattered from the shielding produce a small *backscatter peak* there.

**Example 10.3** (Compton edges of cobalt-60). ⁶⁰Co emits lines at 1173.2 and 1332.5 keV and is the standard calibration source in this range. The program computes the backscattered photon energy and the edge, checks the edge against `ω·2k/(1 + 2k)`, and checks that it is the maximum by maximizing `T(θ)` numerically:

@@OUT 10.3@@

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

@@OUT 10.4@@

From 2.8 fm through 386 fm to 52,918 fm, each step is a factor 137.036. Atoms are big because `α` is small, and `r_e` is small for the same reason.

#### The Thomson Cross Section

A plane wave `E₀ε̂ cos ωt` falls on a free charge `e` of mass `m`. If the charge moves slowly, Newton's law gives `a = (eE₀/m)ε̂ cos ωt`, and the Larmor formula in Heaviside–Lorentz units gives the radiated power per solid angle

    dP/dΩ = (e²/(16π²)) |a|² sin²ψ,

with `ψ` the angle between `ε̂` and the direction of observation. A cross section is radiated power divided by incident flux, here `⟨S⟩ = E₀²/2`; with `⟨cos²ωt⟩ = ½`,

    dσ/dΩ = (e²/(4πm))² sin²ψ = r_e² sin²ψ,   σ_T = (8π/3) r_e² = 0.6652 b,

since `sin²ψ` integrates to `8π/3`. This is the *Thomson cross section*. It is independent of frequency, it scales as `1/m²` so that electrons scatter light and nuclei hardly do, and the scattered wave has the incident frequency. The charge never recoils, because a classical wave carries no discrete momentum to give it.

The classical charge is a cork on a pond: a passing wave makes it bob at the wave's own frequency, and the bobbing cork sends out ripples at that frequency without drifting away. Compton's photon is a stone thrown at the cork. It knocks the cork away and bounces off with less energy. The classical limit is the limit of negligible recoil, `k → 0`; [Sub chapter 10.2](#102-the-kleinnishina-formula) shows how fast the truth departs from it.

**Example 10.5** (The Thomson cross section). In natural units `σ_T = 8πα²/(3m²)`, a number in GeV⁻². The program evaluates `qft.thomson_cross_section()` (CODATA's `r_e` in metres), the natural-unit route converted with `1 GeV⁻² = 0.3894 mb`, and a third route from `α`, `ħ`, `m_e` and `c` in SI:

@@OUT 10.5@@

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
