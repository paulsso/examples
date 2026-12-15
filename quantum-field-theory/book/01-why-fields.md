# Chapter 1 — Why Fields: Relativity, Causality and Natural Units

Quantum mechanics and special relativity are each well tested and each easy to state. Quantum mechanics says that states are vectors, observables are Hermitian operators and time evolution is unitary. Relativity says that the laws of physics are the same in every inertial frame and that no signal outruns light. It seems that a relativistic quantum theory should only need a relativistic Hamiltonian in the Schrödinger equation. This chapter shows why that does not work, and why the repair is to make *fields*, not particles, the basic objects of the theory.

The argument has three steps. First come the tools: natural units, in which `ħ = c = 1`, and the Lorentz group, the set of transformations between inertial frames. Second, causality: two events at spacelike separation have no frame-independent time order, so in quantum theory observables at spacelike separation must commute. Third, the one-particle theory fails this test. A particle with the Hamiltonian `H = √(p² + m²)` has positive energy, but its amplitude to be found outside its own light cone is not zero. It is small, of order `e^{−m√(r² − t²)}`, but the light cone is supposed to be a sharp boundary. And confining a particle more tightly than its Compton wavelength `1/m` costs enough energy to create pairs. A field, an operator attached to every point of spacetime, solves both problems: its quanta are the particles, and its commutator vanishes outside the light cone.

After this chapter you will be able to convert any quantity between natural and laboratory units, cross sections included; build and test Lorentz transformations, compose boosts with rapidities and find the Thomas–Wigner rotation left by two boosts along different axes; explain why causality requires commuting observables; and compute, in closed form and by direct momentum integration, the amplitude of a relativistic particle outside its light cone. [Chapter 2](02-classical-fields.md) then sets up classical fields, [Chapter 3](03-canonical-quantization.md) quantizes the free scalar field, and [Chapter 4](04-propagators.md) returns to the amplitude computed here and shows how the field's commutator cancels its tail.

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

```text
--- Example 1.1: The conversion constants
hbar c = 197.32698046 MeV fm = 0.19732698 GeV fm
1 GeV^-1 = 0.19732698 fm (length) = 6.5821196e-25 s (time)
1 GeV^-2 = (hbar c)^2 = 0.38937937 mb;  1 fm = 5.0677307 GeV^-1
```

The time `6.58 × 10⁻²⁵ s` is how long light takes to cross 0.197 fm, about a quarter of a proton radius; a resonance of width 1 GeV lives about that long. In the other direction, 1 fm is `5.07 GeV⁻¹`.

#### Mass Dimension and Dimensional Analysis

In natural units dimensional analysis becomes counting powers of energy. Every term of an equation must have the same mass dimension, and the argument of an exponential, logarithm or sine must have dimension 0.

The fine-structure constant shows how a familiar constant looks. In SI, `α = e²/(4πε₀ħc)`. In the Heaviside–Lorentz units of this book, with `ε₀ = 1` as well as `ħ = c = 1`, it is `α = e²/4π ≈ 1/137`, and the charge `e = √(4πα) = 0.303` is a pure number. Dimensional analysis also works backwards: a natural-units formula has exactly one SI form. If a calculation gives the Bohr radius as `a₀ = 1/(αm_e)`, the right side is an inverse mass, so a length, and in SI it must be `ħ/(αm_e c) = ħc/(αm_e c²)`.

**Example 1.2** (Atomic scales in natural units). Hydrogen has three scales built from `α` and `m_e`: the Bohr radius `1/(αm_e)`, the Rydberg energy `α²m_e/2`, and the 1s speed `v = α`. The program computes them from `ALPHA` and `M_E_MEV` and checks them against CODATA, and the natural-units `α` against the SI formula:

```text
--- Example 1.2: Atomic scales in natural units
alpha = e^2/(4 pi) = 1/137.035999   m_e = 0.51099895 MeV
a0 = 1/(alpha m_e) = 268.172760 MeV^-1 = 52917.7 fm
Ry = alpha^2 m_e/2 = 13.6056931 eV;  v/c in the 1s orbit = alpha = 0.0072974
```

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

"Reduced" means divided by `2π`. Compton's own wavelength `h/(mc)` is the wavelength shift of a photon scattered at 90° off the particle, and returns in [Chapter 10](10-compton-mott-bhabha.md).

The Compton wavelength is where a particle stops being a point that can be placed anywhere. Confining it to `Δx` needs a momentum spread `Δp ≳ 1/(2Δx)`. At `Δx = ƛ`, `Δp` reaches `m/2` and the energy spread is comparable with the rest energy; squeeze harder and there is enough energy to create a particle–antiparticle pair. [Sub chapter 1.4](#14-why-one-relativistic-particle-is-not-enough) returns to this.

The Compton wavelength is also the range of a force. Exchanging a particle of mass `M` gives the Yukawa potential `−g²e^{−Mr}/(4πr)`, which [Chapter 6](06-scattering.md) derives from a Feynman diagram. The rough reason for the exponential: the exchanged particle borrows an energy `M`, the uncertainty relation lends it for a time `1/M`, and in that time it travels at most `1/M`. Picture two skaters on a frozen lake throwing a ball back and forth. They push each other apart at any distance they can throw across, and a heavy ball cannot be thrown far. The photon is a massless ball, and the Coulomb force has infinite range. The picture explains the range, not the sign: this Yukawa potential attracts, which no game of catch can mimic ([§6.4.1](06-scattering.md#641-mandelstam-invariants) derives the sign). Yukawa (1935) reversed the argument and predicted the pion from the range of the nuclear force (Exercise 1.3). The advanced quantum mechanics book scattered off the Yukawa potential in Born approximation (its §6.2.2).

**Example 1.3** (Compton wavelengths of four particles). `qft.compton_wavelength_fm(mass_mev)` returns `ħc/(mc²)` in fm for a rest energy in MeV. The program evaluates it for four particles and checks three against CODATA's tabulated values; CODATA has no pion entry, so that one is checked by `ƛm = ħc`:

```text
--- Example 1.3: Compton wavelengths of four particles
particle        mc^2 (MeV)     hbar/(mc) (fm)
electron           0.510999       386.159267
muon             105.658376         1.867594
charged pion     139.570390         1.413817
proton           938.272089         0.210309
```

The electron's 386 fm is 137 times smaller than the Bohr radius and 460 times the proton's charge radius. The proton's own Compton wavelength, 0.21 fm, is a quarter of its charge radius of 0.84 fm, so the proton's size is set by its quarks and gluons, not by its mass. The pion's 1.414 fm is the range of the nuclear force. The W boson, at 80.4 GeV, gives the weak force a range of `2.5 × 10⁻³ fm`, which is why it is weak at low energies even though its coupling is not small.

#### Barns and the Target a Dart Sees

A cross section `σ` measures how likely a collision is. Throw darts at random at a wall that holds one small target: the chance of a hit is the target's area over the wall's area. A beam is a shower of darts, and `σ` is the effective area one target particle presents to it. The event rate is `σ` times the incoming flux. [Chapter 6](06-scattering.md) makes the definition precise.

In natural units every cross section a calculation produces is a number times `GeV⁻²`, and `(ħc)²` converts it to barns, `1 b = 10⁻²⁸ m²`, roughly the area of a uranium nucleus. The scale follows from dimensions: if a process involves only a dimensionless coupling `α` and one energy scale `Λ`, then `σ ∼ α²/Λ²`. The factor in front needs a calculation; the power of `Λ` does not.

**Example 1.4** (The Thomson cross section in barns). A low-energy photon scattering off a free electron has `σ_T = 8πα²/(3m_e²)`, with the electron mass as the only scale; [Chapter 10](10-compton-mott-bhabha.md) derives it as the low-energy limit of Compton scattering. The program converts it to barns and checks it against CODATA and against the module's `thomson_cross_section()`, which works in SI:

```text
--- Example 1.4: The Thomson cross section in barns
sigma_T = 8 pi alpha^2/(3 m_e^2) = 1708.477434 GeV^-2 = 0.665246 b
classical electron radius r_e = alpha/m_e = 2.817940 fm
```

This is `(8π/3)r_e²` with `r_e = α/m_e = 2.818 fm`, the classical electron radius. Two thirds of a barn is comparable with the cross-sectional area of a heavy nucleus, although the electron has no measurable size of its own.

**Example 1.5** (Muon pairs at 10 GeV). At high energy the masses stop mattering and the only scale is the total centre-of-mass energy `√s`. [Chapter 9](09-qed-tree-level.md) finds `σ(e⁺e⁻ → μ⁺μ⁻) = 4πα²/(3s)`. At `√s = 10 GeV`, the energy of the B factories:

```text
--- Example 1.5: Muon pairs at 10 GeV
sigma(e+e- -> mu+mu-) = 4 pi alpha^2/(3 s), sqrt(s) = 10 GeV:
  2.230588e-06 GeV^-2 = 0.86854 nb   (= 86.8545 nb / s[GeV^2])
  area ratio to Thomson: 1.3056e-09 = 0.5 (m_e/sqrt s)^2
```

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

## 1.2 The Lorentz Group

A Lorentz transformation relates the coordinates two inertial observers give the same event. This sub chapter defines the group by one matrix equation, works through its boosts and rotations, and shows that two boosts along different axes leave a rotation behind.

### 1.2.1 Four-Vectors and the Metric

Relativity is easiest in a notation where the invariants are visible. Four-vectors and the metric provide it.

#### Upper and Lower Indices

An event has coordinates `x^μ = (x⁰, x¹, x², x³) = (t, x)`. The *metric* is `g_{μν} = diag(+1, −1, −1, −1)`, and the *Minkowski product* of two four-vectors is

    x·y = g_{μν} x^μ y^ν = x⁰y⁰ − x·y,

with an index that appears once up and once down summed over. The square `x·x = t² − |x|²` is the squared *interval* between the event and the origin. Unlike a Euclidean length it can be positive, negative or zero, and [Sub chapter 1.3](#13-causality-and-the-light-cone) is about what its sign means. Lowering an index multiplies by the metric, `x_μ = (t, −x)`, so `x·y = x_μ y^μ`; the inverse metric `g^{μν}` is the same matrix. The derivative `∂_μ = (∂_t, ∇)` carries a lower index because it transforms opposite to `x^μ`.

A particle's energy and momentum form `p^μ = (E, p)`, and its square is fixed by the mass, `p·p = E² − |p|² = m²`. A particle that obeys this is *on shell*: its four-momentum lies on the hyperboloid `p² = m²`. [Chapter 5](05-feynman-diagrams.md) meets off-shell momenta, on the internal lines of Feynman diagrams.

The minus signs look strange to Euclidean eyes. Read the metric as bookkeeping for a physical fact: light covers one unit of space per unit of time, so the light ray `(1, 1, 0, 0)` has zero "length" because time and space cancel exactly. The module stores four-vectors as arrays whose last axis is `(x⁰, x¹, x², x³)` and computes the product with `qft.minkowski_dot(a, b)`.

**Example 1.6** (Minkowski products and the mass shell). The program takes two lightlike vectors, and a proton with `p = (0.3, −0.4, 1.2) GeV` that it puts on shell and then boosts:

```text
--- Example 1.6: Minkowski products and the mass shell
x = [3.0, 1.0, 2.0, 2.0], y = [1.0, 0.0, 0.0, 1.0]: x.y = +1.0, x.x = +0.0, y.y = +0.0
proton p = [1.603232, 0.3, -0.4, 1.2] GeV: p.p = 0.880354 GeV^2 = m^2
after a boost (eta = 1.7): E' = 2.698320 GeV, p'.p' = 0.880354 GeV^2
```

Both `x` and `y` have zero square (`9 − 1 − 4 − 4 = 0`), yet their product is 1: two different light rays are not "orthogonal". The proton's energy changes from 1.60 to 2.70 GeV under the boost, but `p·p` stays `m² = 0.880354 GeV²`. Observers disagree about the energy and agree about the mass.

#### The Defining Condition

A *Lorentz transformation* is a linear map `x → Λx` that preserves every interval. Since `x′·x′ = xᵀ(ΛᵀgΛ)x` must equal `xᵀgx` for every `x`,

    Λᵀ g Λ = g.

This one condition defines the group. It preserves every product, not only squares, because `x·y = ¼[(x + y)² − (x − y)²]`, and it gives the inverse for free, `Λ⁻¹ = gΛᵀg`. Compare a rotation, defined by `RᵀR = 𝟙` with `R⁻¹ = Rᵀ`: the Lorentz condition is the same idea with the metric inserted, a "rotation" of spacetime that respects the minus signs. A real 4 × 4 matrix has 16 entries, and the symmetric equation `ΛᵀgΛ = g` imposes 10 conditions, leaving 6 parameters: three rotation angles and three boost rapidities. `qft.is_lorentz(lam, tol)` tests the condition directly.

The determinant of `ΛᵀgΛ = g` gives `det Λ = ±1`, and its 00 component, `(Λ⁰₀)² − Σᵢ(Λⁱ₀)² = 1`, gives `Λ⁰₀ ≥ 1` or `Λ⁰₀ ≤ −1`. The group therefore falls into four pieces that no continuous path connects. The piece containing the identity, with `det Λ = +1` and `Λ⁰₀ ≥ 1`, is called *proper orthochronous*. Rotations and boosts generate it, and it is what the principle of relativity requires. The other three pieces follow from it by parity `P = diag(1, −1, −1, −1)`, time reversal `T = diag(−1, 1, 1, 1)`, or both (`PT = −𝟙`). The weak interaction violates `P` and `T` separately, so a field theory is built to be invariant under the proper orthochronous group, and each interaction's behaviour under `P` and `T` is checked separately.

**Example 1.7** (Testing Λᵀ g Λ = g). The program applies the test to a boost, a rotation, and the Galilean boost `t′ = t`, `x′ = x − vt` of Newtonian mechanics:

```text
--- Example 1.7: Testing Lambda^T g Lambda = g
boost, v = 0.6 along x               max |L^T g L - g| = < 1e-15   is_lorentz: True
rotation by 40 deg about (1, 1, 0)   max |L^T g L - g| = < 1e-15   is_lorentz: True
Galilean boost x' = x - 0.6 t        max |L^T g L - g| = 6.00e-01   is_lorentz: False
Galilean defect: (L^T g L - g)_00 = -0.36, _01 = +0.60
```

The boost and the rotation pass to rounding. The Galilean boost fails with the defect matrix `[[−v², v], [v, 0]]` in the `(t, x)` block. Its 00 entry says that the Galilean boost changes the interval of an event at rest, `(t, 0)`, from `t²` to `t²(1 − v²)`. Galilean mechanics is what Lorentz invariance looks like at `v ≪ 1`.

#### Exercises

**Exercise 1.6.** Show from `ΛᵀgΛ = g` that `Λ⁻¹ = gΛᵀg`, and that products and inverses of Lorentz transformations are Lorentz transformations.

<details><summary>Answer</summary>

Multiply `ΛᵀgΛ = g` on the left by `g`, with `g² = 𝟙`: `(gΛᵀg)Λ = 𝟙`. For a product, `(Λ₁Λ₂)ᵀgΛ₁Λ₂ = Λ₂ᵀ(Λ₁ᵀgΛ₁)Λ₂ = g`. A left inverse of a square matrix is also a right inverse, so `ΛgΛᵀg = 𝟙`, which gives `ΛgΛᵀ = g`; then `(Λ⁻¹)ᵀgΛ⁻¹ = (gΛg)g(gΛᵀg) = g(ΛgΛᵀ)g = g`. Example 1.10 checks `Λ⁻¹ = gΛᵀg` for a random `Λ`.

</details>

**Exercise 1.7.** Show that a proper orthochronous `Λ` maps the forward light cone, `x·x ≥ 0` with `x⁰ > 0`, onto itself.

<details><summary>Answer</summary>

The interval is kept, so `x′·x′ ≥ 0`. For the sign of `x′⁰ = Λ⁰₀x⁰ + Σᵢ Λ⁰ᵢxⁱ`, the 00 component of `ΛgΛᵀ = g` gives `Σᵢ(Λ⁰ᵢ)² = (Λ⁰₀)² − 1`, and Cauchy–Schwarz gives `|Σᵢ Λ⁰ᵢxⁱ| ≤ √((Λ⁰₀)² − 1)|x| < Λ⁰₀x⁰`, since `|x| ≤ x⁰`. So `x′⁰ > 0`: "the future" is the same for every observer.

</details>

### 1.2.2 Boosts and Rapidity

A boost changes the velocity of the frame without rotating it. Its natural parameter is the rapidity, which adds.

#### The Boost Matrix

A boost along `x` with rapidity `η` is

    B(η) = [[cosh η, sinh η, 0, 0], [sinh η, cosh η, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],

with velocity `v = tanh η`, `γ = cosh η = 1/√(1 − v²)` and `sinh η = γv`. The identity `cosh² η − sinh² η = 1` is exactly `BᵀgB = g`. A rotation moves `(x, y)` along a circle by an angle; a boost moves `(t, x)` along a hyperbola `t² − x² = const` by a rapidity. `qft.boost_matrix(rapidity, direction)` builds the boost along any unit vector `n`, with the same `cosh` and `sinh` in the `(t, n·x)` plane. Its matrix is symmetric, a fingerprint that [§1.2.3](#123-rotations-and-the-thomaswigner-rotation) uses.

A word on signs. Applied to a particle at rest, `(1, 0, 0, 0)`, the matrix gives `γ(1, v n)`: it sets the particle moving with velocity `+v n`. That is the *active* reading. In the *passive* reading the same matrix gives the coordinates `t′ = γ(t + v n·x)` that an observer moving with velocity `−v n` assigns to an event. This book uses the active reading for momenta and names the observer's velocity whenever it uses the passive one.

**Example 1.8** (The boost matrix for v = 0.6). The program builds `B(atanh 0.6)` and applies it to the light rays along `±x`:

```text
--- Example 1.8: The boost matrix for v = 0.6
eta = atanh 0.6 = 0.69314718;  gamma = cosh eta = 1.250000, gamma v = sinh eta = 0.750000
forward light ray (1, 1, 0, 0): -> [2.0, 2.0, 0.0, 0.0] = 2.000000 x itself
backward light ray (1, -1, 0, 0): -> [0.5, -0.5, 0.0, 0.0] = 0.500000 x itself
e^eta = 2.000000 = sqrt((1 + v)/(1 - v)) = 2.000000
```

The entries are `γ = 5/4` and `γv = 3/4`. The two light rays are eigenvectors: the forward one is stretched by `e^η = 2`, the backward one squashed by `e^{−η} = ½`. These eigenvalues are the relativistic Doppler factor `√((1 + v)/(1 − v))`. A photon emitted forward by a source moving at `0.6c` has twice the frequency it has in the source's frame. Light rays stay light rays in every frame, so a boost can only rescale them.

#### Rapidities Add

Collinear boosts compose by adding rapidities,

    B(η₁) B(η₂) = B(η₁ + η₂),

by the addition formulas for `cosh` and `sinh`, exactly as rotations about one axis add angles. Taking `tanh` of the sum gives the velocity addition law,

    v = tanh(η₁ + η₂) = (v₁ + v₂)/(1 + v₁v₂),

which the module computes as `qft.velocity_addition(v1, v2)`. Rapidity is to velocity what angle is to slope: slopes do not add when lines are turned, angles do. For small velocities `η ≈ v`, and Galileo's addition returns.

Since `|tanh η| < 1`, no number of boosts reaches the speed of light. Ten boosts of `0.5c` each, which naively make `5c`, give `tanh(10 atanh 0.5) = (3¹⁰ − 1)/(3¹⁰ + 1) = 0.99997`: each boost adds the same rapidity, 0.549, but buys less velocity. For fast particles rapidity is the useful number. An LHC proton has `v = 0.99999999`, a number with almost no information in its leading digits, but a rapidity of 9.58 (Exercise 1.9).

**Example 1.9** (Rapidities add: 0.6 and 0.8). The velocities 0.6 and 0.8 have the rapidities `½ ln(1.6/0.4) = ln 2` and `½ ln(1.8/0.2) = ln 3`, so their composition has rapidity `ln 6` and velocity `tanh ln 6 = (36 − 1)/(36 + 1) = 35/37`:

```text
--- Example 1.9: Rapidities add: 0.6 and 0.8
atanh(0.6) = 0.69314718 = ln 2,  atanh(0.8) = 1.09861229 = ln 3
B(0.6) B(0.8): v = 0.94594595;  (0.6 + 0.8)/(1 + 0.48) = 0.94594595 = 35/37
velocity_addition(0.6, 0.8) = 0.94594595;  naive sum 1.4
```

The matrix product, the addition formula and the closed form agree to the last digit. The naive sum 1.4 would beat light; the true sum, 0.946, is below 1 but closer to it than either velocity alone.

#### Exercises

**Exercise 1.8.** Derive `(v₁ + v₂)/(1 + v₁v₂)` from the product `B(η₁)B(η₂)` without rapidities, and show that `|v₁|, |v₂| < 1` implies `|v| < 1`.

<details><summary>Answer</summary>

The product's 00 entry is `γ₁γ₂(1 + v₁v₂)` and its 01 entry `γ₁γ₂(v₁ + v₂)`; their ratio is the velocity. Then `1 − v = (1 − v₁)(1 − v₂)/(1 + v₁v₂) > 0` and `1 + v = (1 + v₁)(1 + v₂)/(1 + v₁v₂) > 0`.

</details>

**Exercise 1.9.** An LHC proton has `E = 6.8 TeV`. Find `γ`, the rapidity and `1 − v`, and show that for `γ ≫ 1`, `η ≈ ln 2γ` and `1 − v ≈ 1/(2γ²)`.

<details><summary>Answer</summary>

`γ = 6800/0.938272 = 7247.36`, `η = acosh γ = 9.5815` and `1 − v = 9.52 × 10⁻⁹`. For large `γ`, `cosh η ≈ e^η/2`, so `η ≈ ln 2γ` (also 9.5815), and `1 − tanh η ≈ 2e^{−2η} = 1/(2γ²)`.

</details>

### 1.2.3 Rotations and the Thomas–Wigner Rotation

Boosts along one axis form a tidy subgroup. Boosts along different axes do not: their product is a boost and a rotation, and that leftover rotation is measurable in atoms.

#### Rotations and General Lorentz Matrices

A spatial rotation leaves `t` alone, so it is a Lorentz transformation with `Λ⁰₀ = 1`. `qft.rotation_matrix(angle, axis)` builds it by Rodrigues' formula, `R = 𝟙 + sin θ K + (1 − cos θ)K²`, where `Kv = n × v`. A general proper orthochronous transformation is any product of rotations and boosts.

**Example 1.10** (A random Lorentz transformation). The program multiplies three rotations and three boosts with random axes, angles and rapidities from a seeded generator (`np.random.default_rng(1)`), and applies the product to the spacelike event `x = (1, 2, −0.5, 0.3)`:

```text
--- Example 1.10: A random Lorentz transformation
x = [1.0, 2.0, -0.5, 0.3]  ->  x' = [2.400131, 2.671753, 0.610682, -1.260726]
x.x = -3.34000000,  x'.x' = -3.34000000
Lambda^0_0 = 1.503513 >= 1, det Lambda = 1.000000
```

Every component changed, but `x·x = 1 − 4 − 0.25 − 0.09 = −3.34` survives to all printed digits, the product passes `is_lorentz` at `10⁻¹²`, and `gΛᵀg` is its inverse.

#### Boosts Do Not Commute

Rotations about different axes do not commute, as anyone who has turned a book about two of its edges knows. Neither do boosts.

**Example 1.11** (Boosts along x and y do not commute). The program forms `B_y(0.8)B_x(0.6)`, a boost along `x` with `v = 0.6` followed by one along `y` with `v = 0.8`, and compares it with the other order:

```text
--- Example 1.11: Boosts along x and y do not commute
B_y(0.8) B_x(0.6), spatial block:
[[1.25     0.       0.      ]
 [1.       1.666667 0.      ]
 [0.       0.       1.      ]]
max |B_y B_x - B_x B_y| = 1.000000
asymmetry of B_y B_x: entry (1,2) = 0.000000, entry (2,1) = 1.000000
same four-velocity column?  B_y B_x: [2.083333, 0.75, 1.666667, 0.0]
                            B_x B_y: [2.083333, 1.25, 1.333333, 0.0]
```

The orders differ by entries of size 1. Both have `Λ⁰₀ = γ₁γ₂ = 25/12`, but they send a particle at rest to different four-velocities, `(25/12, 0.75, 5/3, 0)` and `(25/12, 1.25, 4/3, 0)`. In the first, the second boost scales the time component by `γ₂` and adds `y` momentum, and leaves the `x` momentum `0.75` alone. The spatial block shows the more important fact: its `(y, x)` entry is `γ₁v₁γ₂v₂ = 1` and its `(x, y)` entry is 0. The matrix is not symmetric, so it is *not* a pure boost.

#### The Leftover Rotation

Every proper orthochronous `Λ` splits as `Λ = BR`, a pure boost times a rotation. The boost is fixed by where `Λ` sends the rest frame: its first column is the four-velocity `u`, and `B` is the pure boost to `u`. Then `R = B⁻¹Λ` leaves `(1, 0, 0, 0)` fixed, so it is a rotation. This is `qft.boost_rotation_decomposition(lam)`:

```python
u = lam[:, 0]                      # Λ maps the rest frame (1,0,0,0) to u = γ(1, v)
gamma, v = u[0], u[1:] / u[0]
b = boost_matrix(np.arctanh(np.linalg.norm(v)), v) if np.linalg.norm(v) > 0 else np.eye(4)
binv = METRIC @ b.T @ METRIC        # Λ⁻¹ = g Λᵀ g
r = binv @ lam
angle = np.arccos(np.clip((np.trace(r[1:, 1:]) - 1.0) / 2.0, -1.0, 1.0))
```

The angle comes from the trace `1 + 2 cos θ` of the rotation block. For a boost `v₁` along `x` followed by `v₂` along `y`, the rotation is about `z` with

    cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂).

This is the *Thomas–Wigner rotation*. Thomas (1926) found it in the electron's orbit, and Wigner (1939) built it into the theory of how particles with spin transform.

A picture: on a sphere, carry an arrow north, then east, then back to the start, never twisting it. It returns rotated, because the sphere is curved. The space of relativistic velocities is curved too, a hyperbolic space with rapidity as distance. Composing boosts is walking in it, and the Thomas–Wigner rotation is the twist curvature leaves on the arrow. Galilean velocities add as vectors in a flat space, and leave no twist.

**Example 1.12** (Thomas–Wigner angles). The program decomposes `B_y(v₂)B_x(v₁)` for four pairs of velocities and compares with the formula, then tries two slow boosts:

```text
--- Example 1.12: Thomas-Wigner angles
  v1     v2     angle (deg)   cos(angle)    (g1 + g2)/(1 + g1 g2)
 0.60   0.60    12.680383   0.97560976    0.97560976
 0.60   0.90    23.602063   0.91634832    0.91634832
 0.90   0.90    42.896199   0.73258806    0.73258806
 0.99   0.99    73.940838   0.27662979    0.27662979
slow boosts v1 = v2 = 0.01: angle = 5.000250e-05 rad;  v1 v2/2 = 5.000000e-05
(0.6, 0.6): leftover R = rotation_matrix(+12.6804 deg, z axis): True
```

The formula holds to every printed digit. The angle grows from 12.7° at `0.6c` to 74° at `0.99c` and approaches 90° as both `γ`s grow. The rotation turns `x` towards `y`. For slow boosts the angle is `v₁v₂/2` to leading order, `5.00 × 10⁻⁵` rad here (Exercise 1.12).

The slow limit has a famous consequence. An electron in an atom moves on a curved orbit, so its rest frame is boosted along a direction that keeps turning. Each small velocity change `dv` perpendicular to `v` adds a rotation `v dv/2`, so the rest frame rotates at the rate `ω_T = ½ a × v`, with `a` the acceleration (the exact factor is `γ²/(γ + 1)` in place of ½). This *Thomas precession* acts on the electron's spin and cancels half of the naive spin–orbit coupling. The advanced quantum mechanics book used that factor ½ (its §9.1.3), and the Dirac equation produces it automatically. [Chapter 7](07-dirac-field.md) returns to the Lorentz group acting on spinors.

#### Exercises

**Exercise 1.10.** Boost along `x` with `v = 0.6`, then along `y` with `v = 0.8`. Show that the product is not a pure boost, find the leftover rotation angle, and check `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)`.

<details><summary>Answer</summary>

`Λ = B_yB_x` is not symmetric (Example 1.11), so it is not a pure boost. It maps the rest frame to `u = (25/12, 3/4, 5/3, 0)`, and `R = B(u)⁻¹Λ` is a rotation about `z` by 18.92°. With `γ₁ = 5/4` and `γ₂ = 5/3`, `cos θ = (35/12)/(37/12) = 35/37`. The program confirms that `R` is orthogonal with determinant 1. The `35/37` of Example 1.9 is a coincidence of these two velocities.

</details>

**Exercise 1.11.** Show that every pure boost matrix is symmetric, and that a rotation matrix is symmetric only for `θ = 0` or `π`.

<details><summary>Answer</summary>

In the module's formula the 0i and i0 entries are both `sinh η nᵢ`, and the spatial block `𝟙 + (cosh η − 1)nnᵀ` is symmetric. A rotation has `Rᵀ = R⁻¹`, so a symmetric `R` has `R² = 𝟙`, which forces `θ = 0` or `π`.

</details>

**Exercise 1.12.** Expand `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)` for small velocities and show that `θ ≈ v₁v₂/2`.

<details><summary>Answer</summary>

With `γᵢ = 1 + aᵢ`, `aᵢ ≈ vᵢ²/2`, the ratio is `(2 + a₁ + a₂)/(2 + a₁ + a₂ + a₁a₂) ≈ 1 − a₁a₂/2 = 1 − v₁²v₂²/8`. Comparing with `1 − θ²/2` gives `θ = v₁v₂/2`; the program finds `5.00025 × 10⁻⁵` at `v₁ = v₂ = 0.01`.

</details>

## 1.3 Causality and the Light Cone

The sign of the interval `x·x` is the same in every frame. This sub chapter shows that it decides whether the time order of two events is absolute, and draws the consequence for quantum theory: observables at spacelike separation must commute.

### 1.3.1 Timelike, Lightlike, Spacelike

The light cone of an event divides spacetime into the events it can influence, the events that can influence it, and the rest.

#### The Light Cone

For an event at the origin and another at `x = (t, x)`, there are three cases.

- **Timelike**, `x·x > 0`: a signal slower than light connects them. In some frame both happen at the same place, and there the time between them is the *proper time* `τ = √(x·x)`, which a clock carried from one to the other shows.
- **Lightlike**, `x·x = 0`: only a light signal connects them.
- **Spacelike**, `x·x < 0`: no signal at or below light speed connects them. In some frame they are simultaneous, and there their distance is the *proper distance* `√(−x·x)`.

The lightlike events form the *light cone*. Events inside its forward half are the causal future of the origin, those inside the backward half its causal past, and those outside are "elsewhere". By Exercise 1.7, every observer agrees on the future and the past.

Think of a stone dropped in a still pond. The ripple spreads at a fixed speed, and a leaf cannot respond to the stone before the ripple arrives; in a `(t, x, y)` diagram the ripple's front is a cone. For light the cone is the same for every observer, because `c` is. For ripples it is not, because the water picks out a frame.

**Example 1.13** (Classifying intervals). The program evaluates `x·x` with `minkowski_dot` for five events, classifies each, and gives the proper time or distance:

```text
--- Example 1.13: Classifying intervals
event (t, x...)     x.x       kind        proper time or distance
(1, 0.4)            +0.8400   timelike    tau = 0.916515
(0.4, 1)            -0.8400   spacelike   d = 0.916515
(2, 1, 1, 1)        +1.0000   timelike    tau = 1.000000
(1, 0.6, 0.8, 0)    +0.0000   lightlike   0
(1, 1, 1, 1)        -2.0000   spacelike   d = 1.414214
```

The event `(1, 0.6, 0.8, 0)` lies exactly on the cone. The classification needs a tolerance (`10⁻¹²`), because the lightlike case is an equality that rounding can spoil.

#### Time Order Depends on the Frame

An observer moving with velocity `v` along `x` assigns the time `t′ = γ(t − vx)`. For a timelike pair, `|x| < |t|`, so `|vx| < |t|` and `t′` has the sign of `t` for every observer. For a spacelike pair, `|x| > |t|`, and some `|v| < 1` makes `t − vx` take either sign.

**Example 1.14** (One spacelike event, two time orders). The program follows the timelike event `(1, 0.4)` and the spacelike event `(0.4, 1)` through a family of boosts `boost_matrix(η)`. In the passive reading of [§1.2.2](#122-boosts-and-rapidity), the column `v = tanh η` belongs to an observer moving with velocity `−v`:

```text
--- Example 1.14: One spacelike event, two time orders
  eta      v       timelike (1, 0.4): t'    spacelike (0.4, 1): t'
-1.500  -0.905       +1.500698                 -1.188316
-0.500  -0.462       +0.919188                 -0.070045
-0.424  -0.400       +0.916515                 +0.000000
-0.200  -0.197       +0.939532                 +0.206691
+0.000  +0.000       +1.000000                 +0.400000
+0.500  +0.462       +1.336064                 +0.972146
+1.500  +0.905       +3.204121                 +3.070243
largest change of x.x over the boosts: < 1e-14
```

The timelike event stays in the future for every observer. Its smallest time, `0.916515 = √0.84`, is its proper time, reached in its rest frame at `η = −atanh 0.4`. The spacelike event comes after the origin for some observers, before it for others, and at the same time for the observer moving at `+0.4 = t/x`. Both intervals stay fixed to `4 × 10⁻¹⁶`: each event slides along its own hyperbola, which the notebook draws.

#### A Faster-Than-Light Signal Runs Backwards

Suppose some signal travelled at speed `u > 1`, from the origin to the event `(1, u)`. The two events are spacelike, so some observers see the signal arrive before it is sent.

**Example 1.15** (A signal at twice the speed of light). A signal leaves the origin at `t = 0` and reaches `x = 2` at `t = 1`. The program finds the times of emission and arrival for observers moving along `x`:

```text
--- Example 1.15: A signal at twice the speed of light
frame v     t'(emit)   t'(arrive)   order
 0.0       +0.0000    +1.000000    emit first
 0.3       +0.0000    +0.419314    emit first
 0.5       +0.0000    +0.000000    simultaneous
 0.6       +0.0000    -0.250000    ARRIVES FIRST
 0.9       +0.0000    -1.835326    ARRIVES FIRST
```

At `v = 0.5 = 1/u` the events are simultaneous; faster observers see the arrival first, at `t′ = 1.25(1 − 1.2) = −0.25` for `v = 0.6`. Relativity singles out no frame as right, so these observers may say the receiver signalled the transmitter. With two such signals a loop can return a reply before the question is sent (Exercise 1.14), the contradiction of every time-travel story. In a theory that respects relativity, nothing that carries information may leave the light cone.

#### Exercises

**Exercise 1.13.** For a spacelike event `(t, x)` with `0 < t < x`, find the velocity of the observer who sees it simultaneous with the origin, and the distance that observer measures. Check with `(0.4, 1)`.

<details><summary>Answer</summary>

`t′ = γ(t − vx) = 0` for `v = t/x`, and then `x′ = γ(x − vt) = γx(1 − t²/x²) = √(x² − t²)`, the proper distance. For `(0.4, 1)`: `v = 0.4` and `x′ = √0.84 = 0.916515`.

</details>

**Exercise 1.14.** Alice, at rest at `x = 0`, sends a signal at speed 2 to Bob at `x = 2`, which arrives at `t = 1`. Bob replies at once with a signal that travels back at speed 2 *in the frame of an observer moving with velocity* `v` along `x`. Find Alice's clock reading when the reply arrives, and show that for `v > 0.8` it arrives before she sent the first signal.

<details><summary>Answer</summary>

In the moving frame Bob receives at `t′_B = γ(1 − 2v)`, `x′_B = γ(2 − v)`, and Alice's world line is `x′ = −vt′`. The reply `x′ = x′_B − 2(t′ − t′_B)` meets her when `t′(2 − v) = x′_B + 2t′_B = γ(4 − 5v)`. On her world line `t′ = γt`, so `t = (4 − 5v)/(2 − v)`, negative for `v > 0.8`; at `v = 0.9`, `t = −5/11 = −0.4545`. Any speed above 1 allows such a loop, given a fast enough second frame.

</details>

### 1.3.2 Causality in Quantum Theory

In quantum theory, Alice influences Bob if something she does changes the probabilities of Bob's outcomes. Commuting observables rule this out, and interactions are what make operators stop commuting.

#### Commuting Observables Cannot Signal

Let Alice act with operators `A` and Bob with operators `B`. Alice applies a unitary `U_A = e^{iεA}`, and then Bob measures. His expectation value is

    Tr(U_A ρ U_A† B) = Tr(ρ U_A† B U_A),

which equals `Tr(ρB)` if `B` commutes with `U_A`. For a measurement whose result Alice forgets, with projectors `P_k`, the same steps give `Σ_k Tr(ρ P_k B P_k) = Tr(ρB Σ_k P_k) = Tr(ρB)`. If instead `[A, B] ≠ 0`, then

    Tr(ρ e^{−iεA} B e^{iεA}) = Tr(ρB) − iε Tr(ρ[A, B]) + O(ε²),

and Bob can read Alice's choice of `ε` from his average: a signal. In ordinary quantum mechanics Alice and Bob are separate tensor factors, so their operators commute automatically, `(A ⊗ 𝟙)(𝟙 ⊗ B) = (𝟙 ⊗ B)(A ⊗ 𝟙)`. This is the *no-signalling theorem* of the quantum mechanics book (its §12.4.3): entanglement correlates outcomes but carries no message.

**Example 1.16** (Local operations cannot signal). The program prepares the Bell state `(|↑↑⟩ + |↓↓⟩)/√2` and computes Bob's reduced density matrix with `partial_trace`, as in the quantum mechanics book's §12.3.3. Alice then rotates her qubit, or measures `σ_x` and forgets the result. Last, the program applies a *joint* gate, a CNOT that flips Bob's qubit if Alice's is down, to the product state `|+⟩|↑⟩`:

```text
--- Example 1.16: Local operations cannot signal
Bell pair: Bob's <sigma_z> = +0.000000, <sigma_x> = +0.000000
after Alice's local rotation: max |change in rho_B| = < 1e-15
after Alice's sigma_x measurement: max |change in rho_B| = < 1e-15
||[A (x) 1, 1 (x) B]|| for A = U_A, B = sigma_z: < 1e-15
a joint gate (CNOT) on |+>|up>: Bob's <sigma_z> +1.000000 -> +0.000000
```

Bob's state is `𝟙/2` before and after anything Alice does alone, and her rotation commutes with his `σ_z`. The joint gate changes his `⟨σ_z⟩` from +1 to 0. It is not an operation of Alice's alone: in spacetime terms it is an interaction, and that needs the two parties to meet.

A relativistic theory gives the question "which operators are Alice's?" a spacetime answer: those she can measure in a region around her. If her region and Bob's are spacelike to each other, Example 1.15 forbids influence, and the argument above says what that requires. Every observable `O₁(x)` at `x` must commute with every `O₂(y)` at `y`,

    [O₁(x), O₂(y)] = 0    whenever (x − y)² < 0.

This is *microcausality*. It says nothing about timelike separation, where the commutator can be nonzero because one event can influence the other. It is also a demand about operators at spacetime points, so it presupposes that such operators exist. The position and momentum of one particle do not supply them. A field `φ(x)` is, by construction, an operator at each point; [Chapter 3](03-canonical-quantization.md) builds it and [Chapter 4](04-propagators.md) proves that it commutes at spacelike separation.

#### Interactions Spread Commutators

Operators that commute at one time can fail to later. In the Heisenberg picture `A(t) = e^{iHt}A e^{−iHt}`, and if `H` couples Alice's system to Bob's, `A(t)` acquires parts that act on Bob's, so `[A(t), B]` grows. On a lattice of spins with nearest-neighbour couplings the growth proceeds at a finite speed, with only exponentially small tails ahead of a front (Lieb and Robinson 1972). Think of a line of people passing buckets: a bucket reaches the tenth person only after nine handovers. Relativistic field theory sharpens "exponentially small" to exactly zero, with the light cone as the front.

**Example 1.17** (A commutator that grows). Two qubits with the coupling `H = J σ_x ⊗ σ_x`; Alice has `A = σ_z ⊗ 𝟙`, Bob has `B = 𝟙 ⊗ σ_z`. Since `σ_x ⊗ σ_x` anticommutes with `A`, `A(t) = A(cos 2Jt − i sin 2Jt σ_x ⊗ σ_x)`, and the commutator with `B` has norm `2|sin 2Jt|` (Exercise 1.16). The program evolves `A` with the exact propagator and computes the norm with `qft.commutator`:

```text
--- Example 1.17: A commutator that grows
  t      ||[A(t), B]||    2|sin 2Jt|
0.000    0.00000000       0.00000000
0.100    0.39733866       0.39733866
0.300    1.12928495       1.12928495
0.785    2.00000000       2.00000000
1.200    1.35092636       1.35092636
```

The commutator is zero at `t = 0`, grows linearly, and peaks at 2 when `Jt = π/4`, where `A(t) = −i(σ_zσ_x) ⊗ σ_x` acts on Bob's qubit with full weight. Two qubits have no space between them, so there is no delay. In a field theory, `A` and `B` at a distance `r` would commute exactly until `t = r`.

#### Exercises

**Exercise 1.15.** Show that `Tr_A[(U_A ⊗ 𝟙)ρ(U_A ⊗ 𝟙)†] = Tr_A ρ` for any `ρ` on `H_A ⊗ H_B` and unitary `U_A`.

<details><summary>Answer</summary>

In a product basis `(Tr_A X)_{bb′} = Σ_a X_{ab,ab′}`, and here `X_{ab,ab′} = Σ_{a′a″} U_{aa′}ρ_{a′b,a″b′}U*_{aa″}`. Summing over `a` gives `(U†U)_{a″a′} = δ_{a″a′}`, so `(Tr_A X)_{bb′} = Σ_{a′}ρ_{a′b,a′b′}`.

</details>

**Exercise 1.16.** Derive `‖[A(t), B]‖ = 2|sin 2Jt|` for Example 1.17.

<details><summary>Answer</summary>

`H` anticommutes with `A`, so `A(t) = Ae^{−2iHt}`, and `(σ_x ⊗ σ_x)² = 𝟙` gives `e^{−2iHt} = cos 2Jt − i sin 2Jt σ_x ⊗ σ_x`. The cosine part commutes with `B`; the rest gives `−i sin 2Jt (σ_zσ_x) ⊗ [σ_x, σ_z] = −i sin 2Jt (iσ_y) ⊗ (−2iσ_y) = −2i sin 2Jt σ_y ⊗ σ_y`, and `σ_y ⊗ σ_y` is unitary.

</details>

**Exercise 1.17.** Observables at spacelike separation can commute and still be correlated, `⟨AB⟩ ≠ ⟨A⟩⟨B⟩`. Why is that no violation of causality? Use the Bell state of Example 1.16.

<details><summary>Answer</summary>

There `⟨σ_z ⊗ σ_z⟩ = 1` while `⟨σ_z ⊗ 𝟙⟩ = ⟨𝟙 ⊗ σ_z⟩ = 0`. The correlation shows only when the two records are compared, which needs a signal at most at light speed; Bob's own statistics do not depend on Alice. Causality forbids influence, not correlation. The vacuum of a field is correlated at spacelike separation too (Example 1.24), while its commutator vanishes.

</details>

## 1.4 Why One Relativistic Particle Is Not Enough

Now the tools meet the problem. This sub chapter tries the most direct relativistic quantum theory of one particle, shows that it is either not a probability theory or not causal, computes how acausal it is, and ends with the way out.

### 1.4.1 The Square Root and Its Price

A relativistic particle has `E² = p² + m²`. There are two ways to make a one-particle quantum theory of this, and each has a defect.

#### Two Signs of Energy

Replacing `E → i∂_t` and `p → −i∇` gives the Klein–Gordon equation, `(∂_t² − ∇² + m²)φ = 0`. The advanced quantum mechanics book studied it as a wave equation (its §12.1) and found two problems. Its plane waves `e^{−i(Et − p·x)}` come with both `E = ±√(p² + m²)`, and a second-order equation needs both to fit general initial data. And its conserved density,

    ρ = (i/2m)(φ*∂_tφ − φ∂_tφ*),

equals `(E/m)|φ|²` for a plane wave, negative for negative energy (its §12.1.2). A density that can be negative is not a probability. It is a *charge* density, positive-energy solutions carrying one sign and negative-energy solutions the other, and that is exactly what the field theory of [Chapter 3](03-canonical-quantization.md) delivers. For a single particle it makes no sense.

**Example 1.18** (Two signs of energy and of density). For `p = 0.75`, `m = 1`, the program evaluates `ρ` for the two plane waves with a central difference for `∂_t`:

```text
--- Example 1.18: Two signs of energy and of density
p = 0.75, m = 1.0: E = +-sqrt(p^2 + m^2) = +-1.250000
E = +1.25: rho = (i/2m)(phi* d_t phi - c.c.) = +1.250000 = E/m;  group velocity dE/dp = +0.60
E = -1.25: rho = (i/2m)(phi* d_t phi - c.c.) = -1.250000 = E/m;  group velocity dE/dp = -0.60
```

The densities are `±1.25` and the group velocities `dE/dp = ±0.6`. A negative density moving left is a current to the right: the first hint of an antiparticle. Exercise 1.19 shows that even positive energies alone do not give a positive density.

#### Keeping Only the Positive Root

The obvious repair keeps the positive root and writes a Schrödinger equation with the relativistic energy,

    i ∂_t ψ = √(−∇² + m²) ψ,    H = √(p² + m²).

It is first order in time, every energy is positive, and `|ψ|²` is a conserved probability. The trouble is in position space. An operator built from finitely many derivatives is *local*: `(∇²ψ)(x)` depends on `ψ` only near `x`. The square root is not. Its expansion `m + p²/2m − p⁴/8m³ + …` has derivatives of every order and converges only for `p < m`, so `(Hψ)(x)` depends on `ψ` everywhere, with a weight that falls off over the Compton wavelength `1/m`.

**Example 1.19** (The kernel of √(p² + m²)). Write `(Hψ)(x) = ∫d³y H(x − y)ψ(y)`. The kernel is the Fourier transform of `E_p`, which needs a regulator. [§1.4.2](#142-a-particle-outside-its-light-cone) gives the transform of `e^{−εE_p}` in closed form, and differentiating in `ε` gives, for `r > 0`,

    H(r) = −m² K₂(mr)/(2π² r²),

with `K₂` a modified Bessel function. The program computes the transform of `E_p e^{−εE_p}` with the module's `radial_fourier_3d`, extrapolates to `ε = 0`, and compares with the closed form and its massless limit `−1/(π²r⁴)`:

```text
--- Example 1.19: The kernel of sqrt(p^2 + m^2)
  r    numeric (eps -> 0)    closed form -m^2 K2(mr)/(2 pi^2 r^2)    massless -1/(pi^2 r^4)
 1.0   -8.231535e-02          -8.231530e-02                         -1.013212e-01
 2.0   -3.213905e-03          -3.213905e-03                         -6.332574e-03
 5.0   -1.075817e-05          -1.075817e-05                         -1.621139e-04
regulated at eps = 0.3, r = 2: numeric -2.6941265179e-03, closed form -2.6941265179e-03
```

The kernel is nonzero at every distance. Beyond a Compton wavelength it decays exponentially (at `r = 5` it is 15 times below the massless power law), but it never vanishes. At `ε = 0.3` the transform matches the closed form to ten digits, and the extrapolation to `ε = 0` to `6 × 10⁻⁷`.

| Operator | Kernel away from `x = y` | Local? |
|---|---|---|
| multiplication by `V(x)` | 0 | yes |
| `−∇²/2m` (Schrödinger) | 0 (derivatives of `δ³`) | yes |
| `√(−∇² + m²)` | `−m²K₂(mr)/(2π²r²)` | no, range `1/m` |
| `√(−∇²)` (massless) | `−1/(π²r⁴)` | no, power law |

A local Hamiltonian is a game of telephone, each point talking only to its neighbours, so news spreads at a finite speed. A nonlocal one is a public-address system: every point hears every other at once, however faintly.

#### Exercises

**Exercise 1.18.** Use `K₂(z) ≈ 2/z²` for small `z` to show that the kernel tends to `−1/(π²r⁴)` as `m → 0`. Why must the massless kernel be a constant times `r⁻⁴`?

<details><summary>Answer</summary>

`m²K₂(mr) → 2/r²`, so the kernel tends to `−1/(π²r⁴)`. With `m = 0` the only scale is `r`; `H` has mass dimension 1 and `d³y` has −3, so `H(r)` has dimension 4, which is `r⁻⁴`. The program checks the limit at `m = 10⁻⁶`, `r = 50`.

</details>

**Exercise 1.19.** Superpose two *positive*-energy waves, `φ = a₁e^{−i(E₁t − p₁x)} + a₂e^{−i(E₂t − p₂x)}` with real `a₁, a₂ > 0`, and show that `ρ = [E₁a₁² + E₂a₂² + (E₁ + E₂)a₁a₂ cos Δ]/m`, with `Δ` the relative phase. Find its minimum for `m = 1`, `E₁ = 1` (`p₁ = 0`), `E₂ = 2` (`p₂ = √3`), `a₁ = 1.5`, `a₂ = 1`.

<details><summary>Answer</summary>

With `i∂_tφ = E₁a₁e₁ + E₂a₂e₂`, `ρ = Re(φ* i∂_tφ)/m`, and the cross terms give `(E₁ + E₂)a₁a₂ cos Δ`. The minimum, at `cos Δ = −1`, is `(a₁ − a₂)(E₁a₁ − E₂a₂)/m = 0.5 × (−0.5) = −0.25`, which the program finds on a grid. The density is negative where the waves are out of phase, although every component has positive energy.

</details>

### 1.4.2 A Particle Outside Its Light Cone

Release a particle with `H = √(p² + m²)` at the origin at `t = 0`. Causality requires the amplitude to find it at distance `r` at time `t < r` to vanish. It does not.

#### The Amplitude as a Momentum Integral

Inserting momentum states, `∫d³p/(2π)³ |p⟩⟨p| = 𝟙` with `⟨x|p⟩ = e^{ip·x}`, so `⟨p|q⟩ = (2π)³δ³(p − q)` ([Chapter 3](03-canonical-quantization.md) switches to the invariant `2E_p(2π)³δ³(p − q)`), the amplitude is

    U(t, x) = ⟨x|e^{−iHt}|0⟩ = ∫ d³p/(2π)³ e^{ip·x − iE_p t},    E_p = √(p² + m²).

At `t = 0` it is `δ³(x)`: the particle starts exactly at the origin. Every localized state is a superposition of such states, so if `U` leaks out of the light cone, so does every state.

For a function of `|p|` alone the angular integral is done once and for all. With `p·x = pr cos θ`,

    ∫ d³p/(2π)³ e^{ip·x} f(|p|) = (1/(2π)²) ∫₀^∞ p² f(p) dp ∫₋₁¹ e^{ipru} du = (1/(2π²r)) ∫₀^∞ p sin(pr) f(p) dp.

The module's `radial_fourier_3d(f, r, pmax, panel, order)` does the last integral by Gauss–Legendre quadrature on panels:

```python
x, w = np.polynomial.legendre.leggauss(order)
edges = np.arange(0.0, pmax + panel, panel)
mid, half = 0.5 * (edges[1:] + edges[:-1]), 0.5 * np.diff(edges)
p = (mid[:, None] + half[:, None] * x[None, :]).ravel()
wt = (half[:, None] * w[None, :]).ravel()
return np.sum(wt * p * np.sin(p * r) * f(p)) / (2 * np.pi**2 * r)
```

Panels of width 0.25 with 20 nodes are generous here: at `r = 10` the phase `pr` changes by 2.5 across a panel, and a 20-point rule is exact for polynomials of degree 39. The computational-physics book compares Gauss–Legendre with other rules (its §5.3.2).

**Example 1.20** (Testing the radial Fourier integral). Before trusting the routine with an answer in question, test it on a known one. `f(p) = e^{−p²/2}` has the transform `(2π)^{−3/2}e^{−r²/2}`:

```text
--- Example 1.20: Testing the radial Fourier integral
f(p) = exp(-p^2/2):  (2 pi)^(-3/2) exp(-r^2/2)
  r = 0.5: numeric 5.6032937046e-02   exact 5.6032937046e-02
  r = 1.0: numeric 3.8510836891e-02   exact 3.8510836891e-02
  r = 3.0: numeric 7.0535058179e-04   exact 7.0535058179e-04
```

All ten printed digits agree.

#### The Closed Form

With `f = e^{−iE_pt}`, the integrand `p sin(pr)e^{−iE_pt}` grows with `p`, and the integral converges only as a limit. The module inserts `e^{−εE_p}`, and since `e^{−iE_pt}e^{−εE_p} = e^{−iE_p(t − iε)}`, the regulated integral is the amplitude at the complex time `t − iε`. This is the first appearance of the *iε prescription*. Think of `ε` as a small friction that damps the high-energy modes and is removed at the end. Because `E_p > 0`, the factor decays for `Im t < 0`, so the amplitude is analytic in the lower half of the complex `t` plane. [Chapter 4](04-propagators.md) builds the Feynman propagator on this choice of half-plane.

For the closed form, start from

    D(t, r) = ∫ d³p/((2π)³ 2E_p) e^{ip·x − iE_p t}.

The measure `d³p/(2E_p)` equals `d⁴p δ(p² − m²)θ(p⁰)`, so it is Lorentz invariant, and `D` depends only on `x·x` wherever `x` can be boosted to `t = 0`, that is, outside the light cone (Exercise 1.13). At `t = 0` a standard Bessel integral gives `D(0, r) = mK₁(mr)/(4π²r)`, and replacing `r` by the invariant `s = √(r² − t²)` gives, for `r > |t|`,

    D(t, r) = m K₁(ms)/(4π² s).

`K₁` and `K₂` decay as `K_ν(z) ≈ √(π/2z) e^{−z}` for large `z`. [Chapter 4](04-propagators.md) meets `D` as the vacuum correlator of the free field. Its time derivative brings down `−iE_p`, which cancels the `1/(2E_p)`:

    ∂_t D = −(i/2) U,    so    U = 2i ∂_t D.

With `∂s/∂t = −t/s` and `d(K₁(ms)/s)/ds = −mK₂(ms)/s`, which follows from `d(K₁(z)/z)/dz = −K₂(z)/z`,

    ∂_t D = m² t K₂(ms)/(4π² s²),    U(t, r) = i m² t K₂(ms)/(2π² s²),    r > t.

The module evaluates the closed form as `qft.sqrt_hamiltonian_amplitude(t, r, m)` and the regulated integral as `qft.sqrt_hamiltonian_amplitude_numeric(t, r, m, eps)`, with the cutoff `pmax = 45/ε`, where `e^{−εE}` is below `e^{−45}`.

**Example 1.21** (The closed form, at complex time and by differentiation). The closed form is analytic, so it can be evaluated at `t = 1 − 0.3i`, where the regulated integral converges fast. The program compares the two there, and then checks `U = 2i∂_tD` at the real point `(1, 2)` by a central difference of `wightman_function`, the module's `D`:

```text
--- Example 1.21: The closed form, at complex time and by differentiation
U(1 - 0.3i, 2): numeric +4.2541538265e-03 +4.4475106878e-03i
                closed  +4.2541538265e-03 +4.4475106878e-03i   |diff| < 1e-14
2i dD/dt at (1, 2) by central difference: 6.5903148e-03 i;  closed form U: 6.5903147e-03 i
```

At complex time the methods agree to better than `10⁻¹⁴`, which confirms the continuation `t → t − iε`. The finite difference agrees to its own accuracy, about `10⁻⁸`. At real spacelike points `U` is purely imaginary, since `K₂` of a real argument is real.

#### How Large Is the Leak

At real time the regulator must go. The program integrates at `ε = 0.02`, `0.01` and `0.005` and fits a quadratic in `ε`, which gives `U₀ = (U(0.02) − 6U(0.01) + 8U(0.005))/3` (Exercise 1.21).

**Example 1.22** (The leak outside the light cone). With `m = t = 1`, the program evaluates `U` at `r = 2, 5, 10`, outside the light cone `r = 1`, compares with the closed form, with `e^{−ms}` and with the leading asymptotic form `im²t√(π/2ms)e^{−ms}/(2π²s²)`, and takes `t → 0`:

```text
--- Example 1.22: The leak outside the light cone
U(t, r), m = 1, t = 1:
   r    numeric, eps -> 0    closed form        e^{-ms}       U/asymptotic
  2.0   6.5903e-03 i        6.5903e-03 i     1.7692e-01    2.3163
  5.0   1.2605e-05 i        1.2605e-05 i     7.4542e-03    1.4147
 10.0   1.1612e-08 i        1.1612e-08 i     4.7734e-05    1.1964
        next terms of K2's expansion at s = 9.9499: 1 + 15/(8s) + 105/(128s^2) = 1.1967
t -> 0 at r = 2: U(1e-6, 2) = 3.2139e-09 i  (vanishes linearly in t)
```

Extrapolation and closed form agree to `10⁻⁵`. The amplitude falls like `e^{−ms}` times `s^{−5/2}`; the ratio to the leading form approaches 1 slowly, and at `r = 10` the next terms of `K₂`'s expansion, `1 + 15/(8z) + 105/(128z²) = 1.1967`, account for the `1.1964`. Ten Compton wavelengths out the amplitude is `1.16 × 10⁻⁸` in units of `m³`. Tiny, but the light cone should be a sharp boundary, and this amplitude crosses it. As `t → 0` it vanishes linearly, as `U(0, x) = δ³(x)` requires: the leak starts at once.

The result is general. Newton and Wigner (1949) found the natural position operator of a relativistic particle; its eigenstates have tails of size `1/m`. Hegerfeldt (1974) proved that any positive-energy state strictly localized in a bounded region at `t = 0` can be found arbitrarily far away at any later time. The reason is the analyticity above: a positive-energy amplitude is the boundary value of a function analytic for `Im t < 0`, and an analytic function that vanishes on an interval vanishes everywhere. So the amplitude at a distant point cannot stay zero and switch on when the light cone arrives. Positive energy and strict causality cannot both hold for a one-particle position.

#### Exercises

**Exercise 1.20.** Derive `U = 2i∂D/∂t` and the closed form of `U` from that of `D`. Show that `U → 0` for `r > 0` as `t → 0`, as `U(0, x) = δ³(x)` requires.

<details><summary>Answer</summary>

`∂D/∂t` brings down `−iE_p`, cancelling the `1/(2E_p)`, so `U = 2i∂_tD`. The chain rule gives `∂_tD = (m/4π²)(−mK₂/s)(−t/s) = m²tK₂(ms)/(4π²s²)`, which vanishes at `t = 0` for `r > 0`. The slope of `U` there at `r = 2` is `iK₂(2)/(8π²) = 3.2139 × 10⁻³ i`, as Example 1.22 found.

</details>

**Exercise 1.21.** Show that the quadratic through `(2h, U₁)`, `(h, U₂)`, `(h/2, U₃)` has the value `(U₁ − 6U₂ + 8U₃)/3` at 0, and give the order of the error.

<details><summary>Answer</summary>

The Lagrange weights at 0 are `(h · h/2)/(h · 3h/2) = 1/3`, `(2h · h/2)/(−h · h/2) = −2` and `(2h · h)/((3h/2)(h/2)) = 8/3`; they sum to 1 and cancel `ε` and `ε²`. Since `U(t − iε)` is analytic in `ε`, the error is of order `h³`.

</details>

**Exercise 1.22.** Compare `U(0.5, 2)` with `U(1, 2)`. Does the leak grow as the light cone approaches, and what happens as `t → r`?

<details><summary>Answer</summary>

`U(0.5, 2) = 1.8930 × 10⁻³ i` and `U(1, 2) = 6.5903 × 10⁻³ i`: it grows, through the factor `t` and because `s` shrinks. As `t → r`, `K₂(ms)/s² ≈ 2/(m²s⁴)` and `U ≈ it/(π²s⁴)` diverges on the cone.

</details>

### 1.4.3 Localization and the Way Out

A relativistic particle cannot be localized more sharply than its Compton wavelength without creating others. This section makes that estimate and shows what the field does instead.

#### Confining a Particle Below Its Compton Wavelength

Nonrelativistic intuition says a particle can be confined as tightly as we like, at the price of a large momentum spread. Relativity adds a threshold. Confining to `Δx` needs `Δp ≳ 1/(2Δx)`; at `Δx = 1/m` that is already `m/2`, and below `Δx = 1/(2m)` the momentum spread, and with it the energy spread, exceeds `m`. That is enough to create a particle–antiparticle pair, and a state localized this well is no longer a one-particle state.

Picture a ball bouncing in a room whose walls close in. The ball moves faster, and ordinarily it just bounces harder. In this room, once it is fast enough, each bounce can knock new balls loose. Squeeze far enough and "where is *the* ball?" has no answer, because there is no longer one ball.

**Example 1.23** (The energy cost of localization). The program gives the minimum `Δp = ħc/(2Δx)` for an electron confined to a Bohr radius, to its Compton wavelength and to 10 fm, with the kinetic energy `√(Δp² + m²) − m` at that momentum:

```text
--- Example 1.23: The energy cost of localization
electron confined to dx      dp >= hbar c/(2 dx)   dp/(m_e c)   E - m_e c^2 at p = dp
Bohr radius           52917.72 fm       0.001864 MeV     0.003649       0.000003 MeV
Compton wavelength      386.16 fm       0.255499 MeV     0.500000       0.060315 MeV
10 fm                    10.00 fm       9.866349 MeV    19.307963       9.368574 MeV
```

In an atom, `Δp = αm_e/2` and the kinetic energy is a few eV. At the Compton wavelength `Δp = m/2` exactly, and the kinetic energy is 60 keV, an eighth of `m_e`. At 10 fm it is 9.4 MeV, nine times the pair threshold `2m_e = 1.022 MeV`: a box that small cannot hold "one electron". The advanced quantum mechanics book met the same scale in the Klein paradox, where a step higher than `2m` creates pairs (its §12.4.1).

A theory of relativistic quantum particles must therefore let particles be created and destroyed, and it must be local, so that microcausality can hold. A single-particle Hilbert space allows neither.

#### Correlations Without Influence

The way out is to make the field basic. A field operator `φ(x)` sits at each spacetime point, built so that

    [φ(x), φ(y)] = 0    for (x − y)² < 0,

and particles are its quanta ([Chapter 3](03-canonical-quantization.md)). The amplitude of [§1.4.2](#142-a-particle-outside-its-light-cone) does not disappear. It survives as the vacuum correlator `D(x − y) = ⟨0|φ(x)φ(y)|0⟩`, the same `D`, which is the amplitude for a quantum created at `y` to be found at `x`, and it is nonzero at spacelike separation. But the commutator is

    ⟨0|[φ(x), φ(y)]|0⟩ = D(x − y) − D(y − x),

and at spacelike separation `D` depends only on `(x − y)²`, which is the same for `y − x` (Exercise 1.25). The two terms cancel. For a charged field the second term is an antiparticle propagating the other way, so the cancellation is between a particle going one way and an antiparticle going the other; [Chapter 4](04-propagators.md) works it out.

This is the distinction of Example 1.16 again. In the Bell state Alice's and Bob's results are correlated, but Alice cannot change Bob's statistics. In the field's vacuum, `φ(x)` and `φ(y)` are correlated at spacelike separation, but they commute.

**Example 1.24** (Correlator against commutator at spacelike separation). The program evaluates `D` at the spacelike point `(t, r) = (0.5, 2)` with `wightman_function`. It then computes the regulated commutator by momentum integration with `pauli_jordan_numeric`, which integrates `−2i∫d³p/((2π)³2E_p) e^{ip·x} sin(E_pt)e^{−εE_p} = D(t − iε, r) − D(−t − iε, r)`, for four values of `ε`. Last, it evaluates the commutator inside the light cone with `pauli_jordan`:

```text
--- Example 1.24: Correlator against commutator at spacelike separation
(t, r) = (0.5, 2), m = 1:  D = <0|phi(x) phi(0)|0> = m K1(ms)/(4 pi^2 s) = 1.98951817e-03
  eps     <[phi(x), phi(0)]> regulated (numeric)    D(t - i eps) - D(-t - i eps)
 0.30     -5.301923e-04 i                          -5.301923e-04 i
 0.10     -1.878405e-04 i                          -1.878405e-04 i
 0.03     -5.674995e-05 i                          -5.674995e-05 i
 0.01     -1.892837e-05 i                          -1.892837e-05 i
commutator/eps at eps = 0.01: -0.001893 i (finite), so the commutator -> 0 with eps; D stays 1.9895e-03
inside the cone, (t, r) = (2, 0.5): <[phi, phi]> = +2.383465e-02 i (not zero)
```

The correlator is `2.0 × 10⁻³`. The regulated commutator matches the closed-form difference at every `ε` and shrinks in proportion to `ε`, because `D` depends on `t` only through `t²`, and `(t − iε)²` and `(−t − iε)²` differ only by `−4itε`. As the regulator goes, the commutator vanishes exactly. Inside the light cone it does not, and need not: there one point can influence the other.

#### Particles as Quanta of a Mattress of Springs

What is a field, physically? The course's picture, developed in [Chapter 2](02-classical-fields.md) and [Chapter 3](03-canonical-quantization.md), is a mattress: a lattice of masses, each tied to its neighbours by springs and to the floor by a spring of its own. Its normal modes are plane waves of wavenumber `k`. On a one-dimensional lattice of spacing `a`, the neighbour springs give `(2/a)² sin²(ka/2)`, which tends to `k²` for long waves, and the floor springs give `m²`:

    ω_k² = m² + (2/a)² sin²(ka/2).

This is `qft.lattice_kg_dispersion(k, a, m)`; the computational-physics book diagonalizes such rings (its §4.3.1). Each mode is a harmonic oscillator with levels spaced by `ω_k` (the quantum mechanics book, §5.1.2). A mode in its `n`th level holds `n` quanta, each with momentum `k` and energy `ω_k ≈ √(k² + m²)`: the energy–momentum relation of a relativistic particle of mass `m`. That is what a particle is in field theory. Creating one raises a mode by one step, and nothing limits their number or stops it changing. The mattress is local, since each mass feels only its neighbours, and its quanta are relativistic particles.

**Example 1.25** (Quanta of a lattice of springs). The program compares the lattice dispersion at `a = 0.1` with `√(k² + m²)` from long waves to the zone edge `k = π/a`:

```text
--- Example 1.25: Quanta of a lattice of springs
lattice Klein-Gordon dispersion, a = 0.1, m = 1:
  k      omega_lattice    sqrt(k^2 + m^2)   relative difference
 0.500     1.11801070       1.11803399      -2.083e-05
 2.000     2.23308854       2.23606798      -1.332e-03
 5.000     5.04811724       5.09901951      -9.983e-03
10.000     9.64051549      10.04987562      -4.073e-02
31.416    20.02498439      31.43183800      -3.629e-01
```

For wavelengths much longer than the spacing the lattice quanta are relativistic particles to `2 × 10⁻⁵`. The error grows as `k⁴a²`, and at the zone edge, where neighbours move in opposite directions, the lattice gives `√(m² + 4/a²) = 20.02` against the continuum `31.43`. The limit `a → 0` pushes the edge to infinity. [Chapter 2](02-classical-fields.md) writes down the field equation this lattice discretizes, and [Chapter 3](03-canonical-quantization.md) quantizes it.

#### Exercises

**Exercise 1.23.** How large is the momentum spread of an electron confined to 1 fm, in MeV and in units of `m_e c`? What does it imply for the number of particles in the box? Repeat for a muon.

<details><summary>Answer</summary>

`Δp ≥ ħc/(2Δx) = 98.66 MeV/c ≈ 193 m_e c`, with kinetic energy 98.15 MeV, far above the pair threshold `2m_e`: the box holds an indefinite number of `e⁺e⁻` pairs. For the muon `Δp/(m_μc) = 0.934`; 1 fm is about half its Compton wavelength of 1.87 fm, so it is near its own threshold.

</details>

**Exercise 1.24.** Expand the lattice dispersion for `ka ≪ 1` and show that the relative error is `−k⁴a²/(24ω_k²)`. Evaluate it at `k = 0.5`, `a = 0.1`, `m = 1`.

<details><summary>Answer</summary>

`(2/a)² sin²(ka/2) = k² − k⁴a²/12 + …`, so `ω_lat ≈ ω(1 − k⁴a²/(24ω²))`. At `k = 0.5`: `0.0625 × 0.01/(24 × 1.25) = 2.083 × 10⁻⁵`, as Example 1.25 found.

</details>

**Exercise 1.25.** Show that for every spacelike `x` some proper orthochronous `Λ` gives `Λx = −x`, and that none does for timelike `x`. Why does this make `D(x) = D(−x)` at spacelike separation only?

<details><summary>Answer</summary>

Boost `x` to `(0, x′)` (Exercise 1.13), rotate by `π` about an axis perpendicular to `x′`, and undo the boost: the composite maps `x` to `−x`. For timelike `x` with `x⁰ > 0`, `−x` lies in the backward cone, which proper orthochronous maps never reach from the forward one (Exercise 1.7). `D` is invariant under these maps, so `D(x) = D(−x)` at spacelike `x`. Inside the cone `D(−x)` is the complex conjugate of `D(x)`, and the difference is the nonzero commutator of Example 1.24.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- T. D. Newton and E. P. Wigner, *Localized States for Elementary Systems*, Reviews of Modern Physics, 1949.
- G. C. Hegerfeldt, *Remark on causality and particle localization*, Physical Review D, 1974.
- E. P. Wigner, *On Unitary Representations of the Inhomogeneous Lorentz Group*, Annals of Mathematics, 1939.
- L. H. Thomas, *The Motion of the Spinning Electron*, Nature, 1926.
- H. Yukawa, *On the Interaction of Elementary Particles. I*, Proceedings of the Physico-Mathematical Society of Japan, 1935.
- E. H. Lieb and D. W. Robinson, *The finite group velocity of quantum spin systems*, Communications in Mathematical Physics, 1972.
