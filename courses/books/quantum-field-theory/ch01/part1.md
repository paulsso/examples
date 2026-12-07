# Chapter 1 — Why Fields: Relativity, Causality and Natural Units

Quantum mechanics and special relativity are each well tested and each easy to state. Quantum mechanics says that states are vectors, observables are Hermitian operators and time evolution is unitary. Relativity says that the laws of physics are the same in every inertial frame and that no signal outruns light. It seems that a relativistic quantum theory should only need a relativistic Hamiltonian in the Schrödinger equation. This chapter shows why that does not work, and why the repair is to make *fields*, not particles, the basic objects of the theory.

The argument has three steps. First come the tools: natural units, in which `ħ = c = 1`, and the Lorentz group, the set of transformations between inertial frames. Second, causality: two events at spacelike separation have no frame-independent time order, so in quantum theory observables at spacelike separation must commute. Third, the one-particle theory fails this test. A particle with the Hamiltonian `H = √(p² + m²)` has positive energy, but its amplitude to be found outside its own light cone is not zero. It is small, of order `e^{−m√(r² − t²)}`, but the light cone is supposed to be a sharp boundary. And confining a particle more tightly than its Compton wavelength `1/m` costs enough energy to create pairs. A field, an operator attached to every point of spacetime, solves both problems: its quanta are the particles, and its commutator vanishes outside the light cone.

After this chapter you will be able to convert any quantity between natural and laboratory units, cross sections included; build and test Lorentz transformations, compose boosts with rapidities and find the Thomas–Wigner rotation left by two boosts along different axes; explain why causality requires commuting observables; and compute, in closed form and by direct momentum integration, the amplitude of a relativistic particle outside its light cone. Chapter 2 then sets up classical fields, Chapter 3 quantizes the free scalar field, and Chapter 4 returns to the amplitude computed here and shows how the field's commutator cancels its tail.

The reader knows the Klein–Gordon and Dirac equations as single-particle wave equations, as in the advanced quantum mechanics book, Chapter 12, which ended with three places where the one-particle reading breaks (its §12.4). This chapter takes up where it stopped. The conventions are `ħ = c = 1` and the metric `g = diag(+1, −1, −1, −1)`, so that timelike intervals are positive. The course module is `qft.py`. The program `book/examples/ch01.py` prints and checks every number quoted below, and the notebook `notebooks/ch01-why-fields.ipynb` draws the figures this text describes in words.

## 1.1 Natural Units

Particle physics measures everything in one unit, an energy. This sub chapter shows how that works, how to get back to metres, seconds and barns, and what a particle's mass says about the length at which it matters.

### 1.1.1 Setting ħ = c = 1

Setting a constant to 1 does not change the physics. It removes a conversion factor that the equations would otherwise carry everywhere.

#### One Unit Left: Energy

Relativity says that space and time are parts of one spacetime, with `c` as the exchange rate between them. Quantum mechanics says that energy and frequency are the same thing, with `ħ` as the exchange rate: `E = ħω`. Once both rates are set to 1, one unit is left, and particle physicists choose the electronvolt and its multiples, MeV and GeV.

Every quantity is then a power of energy. Mass is measured by its rest energy and momentum by `pc`. A time is an inverse frequency, so an inverse energy; a length is a time multiplied by `c`, so also an inverse energy. The *mass dimension* of a quantity is the power of energy it carries: 1 for mass, energy and momentum, −1 for length and time, −2 for an area such as a cross section.

Think of countries that adopt a single currency: every price is then in one unit, and the old exchange rates are needed only to say what a price would have been in the old money. Natural units are the single currency, and the exchange rates back to the laboratory are

    ħc = 197.327 MeV fm,        (ħc)² = 0.3894 GeV² mb,

with `1 fm = 10⁻¹⁵ m` and `1 mb = 10⁻³¹ m²`. Since the 2019 revision of the SI fixed `h`, `c` and `e`, both are exact. To convert back, multiply or divide by `ħc` until the units come out right: a length of `1 GeV⁻¹` is `ħc/(1 GeV) = 0.1973 fm`, a time of `1 GeV⁻¹` is that length divided by `c`, and an area of `1 GeV⁻²` is `0.3894 mb`.

**Example 1.1** (The conversion constants). The module builds the constants from the CODATA 2022 values that `scipy.constants` carries:

```python
HBARC_MEV_FM = sc.hbar * sc.c / (1e6 * sc.eV) * 1e15          # ≈ 197.327 MeV fm
HBARC_GEV_FM = HBARC_MEV_FM * 1e-3            # ħc ≈ 0.1973 GeV fm
GEV_INV2_MB = HBARC_GEV_FM**2 * 10.0          # 1 GeV⁻² ≈ 0.3894 mb (1 fm² = 10 mb)
```

The program prints them, converts `1 GeV⁻¹` into a length and a time, and checks each against CODATA's own table entries:

@@EX 1.1@@

The time `6.58 × 10⁻²⁵ s` is how long light takes to cross 0.197 fm, about a quarter of a proton radius; a resonance of width 1 GeV lives about that long. In the other direction, 1 fm is `5.07 GeV⁻¹`.

#### Mass Dimension and Dimensional Analysis

In natural units dimensional analysis becomes counting powers of energy. Every term of an equation must have the same mass dimension, and the argument of an exponential, logarithm or sine must have dimension 0.

The fine-structure constant shows how a familiar constant looks. In SI, `α = e²/(4πε₀ħc)`. In the Heaviside–Lorentz units of this book, with `ε₀ = 1` as well as `ħ = c = 1`, it is `α = e²/4π ≈ 1/137`, and the charge `e = √(4πα) = 0.303` is a pure number. Dimensional analysis also works backwards: a natural-units formula has exactly one SI form. If a calculation gives the Bohr radius as `a₀ = 1/(αm_e)`, the right side is an inverse mass, so a length, and in SI it must be `ħ/(αm_e c) = ħc/(αm_e c²)`.

**Example 1.2** (Atomic scales in natural units). Hydrogen has three scales built from `α` and `m_e`: the Bohr radius `1/(αm_e)`, the Rydberg energy `α²m_e/2`, and the 1s speed `v = α`. The program computes them from `ALPHA` and `M_E_MEV` and checks them against CODATA, and the natural-units `α` against the SI formula:

@@EX 1.2@@

All agree with the tables to better than a part in 10⁹. The atom is a ladder in powers of `α`: the Bohr radius is 137 Compton wavelengths `1/m_e`, and the binding `α²m_e/2` is `2/α² ≈ 37,600` times smaller than the rest energy. That is why the advanced quantum mechanics book could expand the hydrogen levels in powers of `Zα` (its §9.1.1).

#### Exercises

**Exercise 1.1.** The action `S = ∫d⁴x ℒ` appears in the phase `e^{iS}` and must be dimensionless. Show that `ℒ` has mass dimension 4. For the free scalar field, `ℒ = ½∂_μφ∂^μφ − ½m²φ²`, find the dimension of `φ`, and then of the couplings `λ` in `−(λ/4!)φ⁴` and `g` in `−(g/3!)φ³`.

<details><summary>Answer</summary>

`d⁴x` has dimension −4, so `ℒ` has +4. Each derivative has dimension 1, so `2 + 2[φ] = 4` and `[φ] = 1`. Then `λ` is dimensionless and `g` has dimension 1, a mass. A second course in quantum field theory shows that these dimensions decide which theories are renormalizable.

</details>

**Exercise 1.2.** Gravity between two masses `m` has the energy `Gm²/r`. Show that `G` has mass dimension −2, so `M_Pl = √(ħc/G)` is a mass. Evaluate it in GeV and its Compton wavelength `1/M_Pl` in fm.

<details><summary>Answer</summary>

`m²/r` has dimension 3 and `Gm²/r` dimension 1, so `[G] = −2` and `G = 1/M_Pl²`. With CODATA, `M_Pl = 1.22089 × 10¹⁹ GeV` and `1/M_Pl = 1.61626 × 10⁻²⁰ fm`, the Planck length. Gravity between particles is weak because `(m/M_Pl)²` is tiny: about `6 × 10⁻³⁹` for two protons.

</details>

### 1.1.2 Compton Wavelengths and Cross Sections

A particle's mass sets a natural length. Cross sections, the quantities scattering experiments measure, are areas, and `(ħc)²` turns them into barns.

#### The Reduced Compton Wavelength

The length that belongs to a mass `m` is the *reduced Compton wavelength*

    ƛ = ħ/(mc) = ħc/(mc²) = 1/m.

"Reduced" means divided by `2π`. Compton's own wavelength `h/(mc)` is the wavelength shift of a photon scattered at 90° off the particle, and returns in Chapter 10.

The Compton wavelength is where a particle stops being a point that can be placed anywhere. Confining it to `Δx` needs a momentum spread `Δp ≳ 1/(2Δx)`. At `Δx = ƛ`, `Δp` reaches `m/2` and the energy spread is comparable with the rest energy; squeeze harder and there is enough energy to create a particle–antiparticle pair. Sub chapter 1.4 returns to this.

The Compton wavelength is also the range of a force. Exchanging a particle of mass `M` gives the Yukawa potential `−g²e^{−Mr}/(4πr)`, which Chapter 6 derives from a Feynman diagram. The rough reason for the exponential: the exchanged particle borrows an energy `M`, the uncertainty relation lends it for a time `1/M`, and in that time it travels at most `1/M`. Picture two skaters on a frozen lake throwing a ball back and forth. They push each other apart at any distance they can throw across, and a heavy ball cannot be thrown far. The photon is a massless ball, and the Coulomb force has infinite range. Yukawa (1935) reversed the argument and predicted the pion from the range of the nuclear force (Exercise 1.3). The advanced quantum mechanics book scattered off the Yukawa potential in Born approximation (its §6.2.2).

**Example 1.3** (Compton wavelengths of four particles). `qft.compton_wavelength_fm(mass_mev)` returns `ħc/(mc²)` in fm for a rest energy in MeV. The program evaluates it for four particles and checks three against CODATA's tabulated values; CODATA has no pion entry, so that one is checked by `ƛm = ħc`:

@@EX 1.3@@

The electron's 386 fm is 137 times smaller than the Bohr radius and 460 times the proton's charge radius. The proton's own Compton wavelength, 0.21 fm, is a quarter of its charge radius of 0.84 fm, so the proton's size is set by its quarks and gluons, not by its mass. The pion's 1.414 fm is the range of the nuclear force. The W boson, at 80.4 GeV, gives the weak force a range of `2.5 × 10⁻³ fm`, which is why it is weak at low energies even though its coupling is not small.

#### Barns and the Target a Dart Sees

A cross section `σ` measures how likely a collision is. Throw darts at random at a wall that holds one small target: the chance of a hit is the target's area over the wall's area. A beam is a shower of darts, and `σ` is the effective area one target particle presents to it. The event rate is `σ` times the incoming flux. Chapter 6 makes the definition precise.

In natural units every cross section a calculation produces is a number times `GeV⁻²`, and `(ħc)²` converts it to barns, `1 b = 10⁻²⁸ m²`, roughly the area of a uranium nucleus. The scale follows from dimensions: if a process involves only a dimensionless coupling `α` and one energy scale `Λ`, then `σ ∼ α²/Λ²`. The factor in front needs a calculation; the power of `Λ` does not.

**Example 1.4** (The Thomson cross section in barns). A low-energy photon scattering off a free electron has `σ_T = 8πα²/(3m_e²)`, with the electron mass as the only scale; Chapter 10 derives it as the low-energy limit of Compton scattering. The program converts it to barns and checks it against CODATA and against the module's `thomson_cross_section()`, which works in SI:

@@EX 1.4@@

This is `(8π/3)r_e²` with `r_e = α/m_e = 2.818 fm`, the classical electron radius. Two thirds of a barn is comparable with the cross-sectional area of a heavy nucleus, although the electron has no measurable size of its own.

**Example 1.5** (Muon pairs at 10 GeV). At high energy the masses stop mattering and the only scale is the total centre-of-mass energy `√s`. Chapter 9 finds `σ(e⁺e⁻ → μ⁺μ⁻) = 4πα²/(3s)`. At `√s = 10 GeV`, the energy of the B factories:

@@EX 1.5@@

Under a nanobarn, `10⁻⁹` of the Thomson value. Both are `α²` over a squared energy, so their ratio is just `(m_e/√s)²/2`. The rule `σ = 86.85 nb/s`, with `s` in GeV², is the yardstick for every other `e⁺e⁻` cross section.

#### Exercises

**Exercise 1.3.** The range of the Yukawa potential from one-pion exchange is the pion's reduced Compton wavelength. Compute it for `m_π± = 139.570 MeV`. How long does light take to cross it?

<details><summary>Answer</summary>

`ƛ_π = 197.327/139.570 fm = 1.4138 fm`, crossed by light in `4.72 × 10⁻²⁴ s`, the time scale of a strong interaction.

</details>

**Exercise 1.4.** A pointlike process has `σ ∼ 1/s` on dimensional grounds. Express this in microbarns at `√s = 10 GeV`.

<details><summary>Answer</summary>

`1/s = 0.01 GeV⁻² = 3.8938 μb`. The QED cross section of Example 1.5 carries an extra `4πα²/3 = 2.2 × 10⁻⁴`.

</details>

**Exercise 1.5.** A collider delivers a luminosity of `10³⁴ cm⁻² s⁻¹`, and the event rate is luminosity times `σ`. How many muon pairs per second and per day does it make at `√s = 10 GeV`?

<details><summary>Answer</summary>

With `1 nb = 10⁻³³ cm²`, the rate is `10³⁴ × 0.86855 × 10⁻³³ = 8.69` per second, or `7.5 × 10⁵` per day.

</details>

