# Chapter 1 — Why Quantum: Planck, Photons and de Broglie Waves

By 1900 classical physics looked nearly finished: Newton's mechanics, Maxwell's electromagnetic waves and the statistical mechanics of heat had each been tested many times over. Yet when they were combined to answer an ordinary question, how much light a hot object gives off at each colour, they produced an answer that was not just inaccurate but infinite. Over the next twenty-five years three further puzzles appeared: light that knocks electrons out of a metal in a way no wave could, electrons that bounce off a crystal in the pattern of a wave, and single particles that build up an interference pattern one dot at a time. Quantum mechanics grew out of these four facts.

This chapter works through them in historical order, with the numbers: the classical prediction, the measurement that contradicts it, and the quantum rule that fixes it. The rules are Planck's quantization of oscillator energy, `E = nhν`; Einstein's photon, which carries energy `hν`; de Broglie's matter wave, with wavelength `λ = h/p`; and the statement that what interferes is an *amplitude*, whose square gives a probability. One constant, Planck's constant `h = 6.62607015 × 10⁻³⁴ J s`, appears in every rule, and the last sub chapter shows how it decides whether a system behaves classically or not.

After this chapter you will be able to derive Planck's radiation law and its classical limit, compute Wien's constant and the Stefan–Boltzmann constant from it, predict the stopping voltage of a photocell, compute the de Broglie wavelength of any particle (with the relativistic correction when it matters), and predict and compute a two-slit interference pattern. More important, you will be able to say *why* each classical prediction fails. The chapter uses no quantum formalism; [Chapter 2](02-schrodinger-equation.md) begins where it ends: with a plane wave `e^{i(kx − ωt)}` whose frequency and wavenumber are fixed by `E = ħω` and `p = ħk`.

The units are SI throughout, with photon and particle energies in electronvolts (1 eV = 1.602176634 × 10⁻¹⁹ J, the energy an electron gains across one volt). Since 2019 the constants `h`, `c`, `k_B` and `e` are exact by definition, so every derived constant in this chapter carries no uncertainty. The course module `qm.py` supplies one function for each formula, from `planck_radiance_nu` to `double_slit_intensity`. The chapter's program `book/examples/ch01.py` calls them, prints every number quoted below and checks each against an independent value. The notebook `notebooks/ch01-planck-and-photons.ipynb` draws the curves that this text describes in words.

## 1.1 Blackbody Radiation and the Ultraviolet Catastrophe

Every object glows. A stove ring at 900 K glows dull red, a lamp filament at 2800 K yellow-white, and your skin, at about 306 K, in the infrared where thermal cameras see it. The colour depends on the temperature, and much less on the material. A *blackbody* is an ideal object that absorbs all light falling on it; by Kirchhoff's law it then also emits the most light any body can at each frequency, and its spectrum depends on the temperature alone. The best laboratory blackbody is a small hole in the wall of a closed oven: light that enters the hole bounces around inside until it is absorbed, so the hole looks perfectly black when cold, and when hot it shows exactly the radiation in equilibrium with the walls.

The classical calculation of that spectrum ([§1.1.1](#111-cavity-modes-and-equipartition)) fails catastrophically. Planck's ([§1.1.2](#112-plancks-quantum-hypothesis)) changes one assumption and agrees with experiment. [§1.1.3](#113-wiens-law-and-the-stefanboltzmann-law) extracts Wien's law for the peak and the Stefan–Boltzmann law for the total.

### 1.1.1 Cavity Modes and Equipartition

The classical calculation has two ingredients: the number of ways the field in a box can vibrate, and the energy each vibration holds at temperature `T`. Each is correct as classical physics; the trouble arises when they are multiplied.

#### Radiation in a Box

A guitar string clamped at both ends can vibrate only at frequencies whose standing waves fit a whole number of half-wavelengths between the clamps: the fundamental and its harmonics. A closed box is a three-dimensional string for the electromagnetic field. Each allowed standing wave is a *mode*, oscillating at its own frequency independently of the others.

To count the modes, it is simplest to use a cube of side `L` with *periodic* walls, where a wave leaving one face re-enters through the opposite one. A plane wave `e^{ik·r}` fits only if each component of the wave vector `k` is a multiple of `2π/L`:

    k = (2π/L) (n_x, n_y, n_z),    n_x, n_y, n_z = 0, ±1, ±2, …

The allowed wave vectors form a cubic lattice in "k-space" with `V/(2π)³` points per unit volume, `V = L³`. For a box much larger than the wavelength, the shape of the box and the kind of wall do not matter (Exercise 1.1).

The number of lattice points with `|k| < K` is the volume of a sphere of radius `K` divided by the volume per point, `(4π/3)K³ · V/(2π)³`. Light is a transverse wave, so each wave vector carries two independent polarizations, and the frequency of a mode is `ν = ck/(2π)`. The number of modes with frequency below `ν` is therefore

    N(ν) = 2 · (4π/3) (2πν/c)³ · V/(2π)³ = (8π/3) V ν³/c³.

Differentiate with respect to `ν` and divide by `V` to get the *mode density*, the number of modes per unit volume per unit frequency:

    g(ν) = 8πν²/c³.

The factor `ν²` is the whole story of what follows. It comes from the surface of the sphere in k-space: doubling the frequency doubles the radius, and a shell of fixed thickness then holds four times as many lattice points.

**Example 1.1** (Counting the modes of a cavity). The program counts the integer points `n` with `|n| ≤ R` directly, summing over `(n_x, n_y)` the number of allowed `n_z`, and compares the count with the sphere volume `(4π/3)R³`. It then counts the modes of a 1 mm cube between 500 and 501 THz (visible light) and compares with `g(ν) V Δν`:

```text
--- Example 1.1: Counting the modes of a cavity
  lattice points |n| <= R in Z^3 against the sphere volume (4 pi/3) R^3
  R =  10: count     4169   (4 pi/3) R^3 =     4188.8   ratio 0.99528
  R =  20: count    33401   (4 pi/3) R^3 =    33510.3   ratio 0.99674
  R =  40: count   267761   (4 pi/3) R^3 =   268082.6   ratio 0.99880
  R =  80: count  2143641   (4 pi/3) R^3 =  2144660.6   ratio 0.99952
  1 mm cube, 500-501 THz: counted 233654048 modes; 8 pi nu^2 V dnu/c^3 = 233660830
  g(500 THz) = 8 pi nu^2/c^3 = 2.3319e+05 modes per m^3 per Hz
```

The ratio approaches 1 with an error that shrinks roughly like `1/R`, because the discrepancy lives on the sphere's surface. Visible light in a millimetre box has `R ≈ 1700`, and the counted shell agrees with `8πν²VΔν/c³` to three parts in 10⁵. A tiny cube holds a quarter of a billion modes in one terahertz of visible light, and there is no upper limit to the frequency.

#### Equipartition of Energy

Each mode is a harmonic oscillator: its energy sloshes between the electric and magnetic fields as a mass on a spring trades potential for kinetic energy. The probability of a state with energy `E` is proportional to the *Boltzmann factor* `e^{−E/k_B T}`, where `k_B = 1.380649 × 10⁻²³ J/K` is Boltzmann's constant. For an oscillator `E = p²/(2m) + mω²q²/2`, the sum of two squares. The *equipartition theorem* states that every quadratic term in the energy contributes `k_B T/2` on average, so the oscillator has mean energy `⟨E⟩ = k_B T`, independent of its mass and its frequency.

Directly: the states with energy below `E` fill an ellipse in the `(q, p)` plane of area `2πE/ω`, linear in `E`, so the number of states between `E` and `E + dE` does not depend on `E`, and

    ⟨E⟩ = ∫₀^∞ E e^{−E/k_B T} dE / ∫₀^∞ e^{−E/k_B T} dE = k_B T.

Think of `k_B T` as the thermal "allowance" the surroundings hand to every degree of freedom: about 1/40 eV at room temperature.

**Example 1.2** (Equipartition for a classical oscillator). In units `m = ω = k_B T = 1` the Boltzmann weight is `e^{−(p² + q²)/2}`, a product of two standard normal distributions. The program draws a million oscillators from it with a seeded generator and averages their energies. The fraction with `E > 3k_B T` tests the exponential distribution itself:

```text
--- Example 1.2: Equipartition for a classical oscillator
  1000000 oscillators sampled from the Boltzmann weight (k_B T = 1)
  mean energy 1.0020 (equipartition: 1)   fraction with E > 3 k_B T: 0.0500 (e^-3 = 0.0498)
  quadrature: int E e^-E dE / int e^-E dE = 1.0000000000
  k_B T at 300 K = 25.852 meV; at 5772 K = 0.4974 eV
```

The sample mean differs from 1 by two standard errors of `1/√10⁶ = 0.001`, as random sampling should. Most oscillators have less than the mean and 5% hold more than three times `k_B T`. At the Sun's surface `k_B T` is half an electronvolt, comparable to a visible photon, a coincidence [§1.1.3](#113-wiens-law-and-the-stefanboltzmann-law) explains.

#### The Rayleigh–Jeans Law

Multiply the number of modes per unit volume and frequency by the energy per mode, and you have the spectral energy density of cavity radiation:

    u_ν = g(ν) k_B T = 8πν² k_B T / c³    (J m⁻³ Hz⁻¹).

A detector outside the hole measures the *spectral radiance* `B_ν`, the power per unit area, solid angle and frequency. For isotropic radiation `B_ν = c u_ν/(4π)`: the energy streams at speed `c`, spread over `4π` steradians. This gives the Rayleigh–Jeans law (Rayleigh 1900, with the factor corrected by Jeans in 1905):

    B_ν^RJ = 2ν² k_B T / c².

The module implements it in one line:

```python
def rayleigh_jeans_radiance_nu(nu, temperature):
    nu = np.asarray(nu, dtype=float)
    return 2 * nu**2 * K_B * temperature / C_LIGHT**2
```

At low frequencies this law agrees with measurement. At high frequencies it is absurd: the energy below `ν_c` grows like `ν_c³` without bound, so an oven in equilibrium would hold infinite energy, almost all of it in the ultraviolet and beyond. Ehrenfest later named this the *ultraviolet catastrophe*. Every mode demands its `k_B T`, there are infinitely many, and the field would drain the walls of heat without ever reaching equilibrium.

**Example 1.3** (Rayleigh–Jeans in a room-temperature cavity). The program integrates `4π B_ν^RJ/c` from the module numerically up to a cutoff `ν_c` and checks it against the closed form `8πk_BTν_c³/(3c³)`. It compares the result with the measured total energy density of cavity radiation at 300 K, `aT⁴ = 4σT⁴/c` ([§1.1.3](#113-wiens-law-and-the-stefanboltzmann-law) derives `σ`):

```text
--- Example 1.3: Rayleigh-Jeans in a room-temperature cavity
  T = 300 K; Planck's total energy density a T^4 = 6.1282e-06 J/m^3
  RJ energy below      1 THz: 1.2878e-09 J/m^3 =  0.0002101 x Planck total
  RJ energy below     10 THz: 1.2878e-06 J/m^3 =     0.2101 x Planck total
  RJ energy below    100 THz: 1.2878e-03 J/m^3 =      210.1 x Planck total
  RJ energy below   1000 THz: 1.2878e+00 J/m^3 =  2.101e+05 x Planck total
```

Each decade of frequency multiplies the classical energy by a thousand. Below 10 THz the classical count is a fifth of the true total; by 100 THz, in the near infrared, it is 210 times too large, and the visible and ultraviolet would add incomparably more. Nothing in the derivation is careless: the mode count is exact, and equipartition is a theorem. One of them must stop applying at high frequency.

#### Exercises

**Exercise 1.1.** Count the modes again with hard (conducting) walls, where the standing waves are `sin(n_x πx/L) sin(n_y πy/L) sin(n_z πz/L)` with `n_x, n_y, n_z ≥ 1`. Show that `g(ν)` is unchanged.

<details><summary>Answer</summary>

Now `k = (π/L)(n_x, n_y, n_z)` with positive integers only. The points fill one octant with one point per volume `(π/L)³`, so the number with `|k| < K` is `(1/8)(4π/3)K³ · L³/π³ = (4π/3)K³V/(2π)³`, the same as before. Two polarizations and `k = 2πν/c` give `N = (8π/3)Vν³/c³` and `g = 8πν²/c³` again. The walls change only the few modes with wavelengths comparable to `L`.

</details>

**Exercise 1.2.** How many electromagnetic modes does a 1-litre box hold between 400 nm and 700 nm? If each held `k_B T` at 300 K, what energy would that be?

<details><summary>Answer</summary>

`N = (8π/3)V(ν₂³ − ν₁³)/c³ = (8π/3)V(1/λ₂³ − 1/λ₁³) = 1.065 × 10¹⁷` modes. At `k_B T = 4.14 × 10⁻²¹ J` each they would hold 4.4 × 10⁻⁴ J, an energy density of 0.44 J/m³ in visible light alone: 72,000 times the true energy density of 300 K radiation at all frequencies (Example 1.3). A room-temperature box is dark, so the classical assignment must fail long before the visible.

</details>

**Exercise 1.3.** Equipartition works very well for the translational motion of gas molecules: the heat capacity of helium at constant volume is `(3/2)k_B` per atom to high accuracy. Why can the same theorem give a sensible answer for a gas and nonsense for a cavity?

<details><summary>Answer</summary>

A gas of `N` atoms has a finite number, `3N`, of quadratic terms, so equipartition gives a finite `(3/2)Nk_B T`. A cavity has infinitely many modes, and the sum diverges. Equipartition fails only for modes with `hν ≳ k_B T`, which a gas does not have.

</details>

### 1.1.2 Planck's Quantum Hypothesis

Planck found the correct radiation law in 1900 by fitting the measurements, then looked for a derivation. The one he found (Planck 1901) keeps the mode count and changes only the energy per mode.

#### Energy in Steps of hν

Planck assumed that an oscillator of frequency `ν` cannot hold an arbitrary energy, but only the values

    E_n = n h ν,    n = 0, 1, 2, …,

with `h` a new constant of nature. Think of a vending machine that only accepts coins of value `hν`: you can pay nothing, one coin or two, but never half a coin. The Boltzmann factor still weights each allowed energy, but the average is now a sum. Write `β = 1/(k_B T)` and `x = βhν = hν/(k_B T)`, the ratio of the coin to the thermal allowance. The denominator is a geometric series,

    Z = Σ_{n=0}^∞ e^{−nx} = 1/(1 − e^{−x}),

called the *partition function*. The numerator is `Σ nhν e^{−nx} = −hν dZ/dx`, so

    ⟨E⟩ = −hν (d/dx) ln Z = hν e^{−x}/(1 − e^{−x}) = hν / (e^{hν/k_B T} − 1).

The mean number of quanta in the mode is `⟨n⟩ = ⟨E⟩/(hν) = 1/(eˣ − 1)`. Statistical mechanics calls it the Bose–Einstein occupation of a mode; here it is simply the average number of coins.

If the coin `hν` is small compared with `k_B T`, the steps are too fine to notice and the oscillator behaves classically. If it is much larger, the factor `e^{−x}` makes even one step unlikely, and the oscillator stays in its ground state with zero energy. High-frequency modes are *frozen out*: they exist, but the surroundings cannot afford to excite them.

**Example 1.4** (Planck's mean energy by direct summation). The program sums the Boltzmann series term by term, without the closed form, for `x = 0.01, 1, 10`, and compares `⟨E⟩/(k_B T) = x⟨n⟩` with `x/(eˣ − 1)`:

```text
--- Example 1.4: Planck's mean energy by direct summation
     x    sum_n n x e^{-nx}/sum_n e^{-nx}   x/(e^x - 1)    <n> = 1/(e^x - 1)
   0.01   0.99500833                      0.99500833     99.5008
      1   0.58197671                      0.58197671     0.581977
     10   0.00045402                      0.00045402     4.5402e-05
```

At `x = 0.01` the mode holds about a hundred quanta and its energy is within half a percent of `k_B T`. At `x = 1` it holds 0.58 quanta. At `x = 10` it is excited one time in 22,000, and its energy is 2200 times below the classical value. The classical result is the limit of many small quanta.

#### Planck's Law and Its Two Limits

Replace `k_B T` in the Rayleigh–Jeans derivation by Planck's `⟨E⟩`:

    B_ν = (2ν²/c²) ⟨E⟩ = (2hν³/c²) · 1/(e^{hν/k_B T} − 1).

This is Planck's law. Its ratio to the classical law is exactly

    B_ν^RJ / B_ν = k_B T/⟨E⟩ = (eˣ − 1)/x,

which depends on frequency and temperature only through `x`. Two limits show how it works.

- *Low frequency*, `x ≪ 1`: `eˣ − 1 ≈ x + x²/2`, so `⟨E⟩ ≈ k_B T(1 − x/2)` and Rayleigh–Jeans is recovered. A quantum theory must reproduce the classical one where that was tested: the *correspondence principle*.
- *High frequency*, `x ≫ 1`: `⟨E⟩ ≈ hν e^{−x}` and `B_ν ≈ (2hν³/c²) e^{−hν/k_B T}`. The exponential beats the `ν³`. This tail is Wien's 1896 law, fitted to short-wavelength data before Planck.

The module uses `np.expm1`, which computes `eˣ − 1` without the cancellation that ruins `np.exp(x) − 1` at small `x`:

```python
def planck_radiance_nu(nu, temperature):
    nu = np.asarray(nu, dtype=float)
    x = H_PLANCK * nu / (K_B * temperature)
    return 2 * H_PLANCK * nu**3 / C_LIGHT**2 / np.expm1(x)
```

**Example 1.5** (Planck against Rayleigh–Jeans at the Sun's temperature). The program evaluates both module functions at `T = 5772 K` where `x = 0.01, 1, 10`, checks their ratio against `(eˣ − 1)/x`, and tests Wien's tail at `x = 10`:

```text
--- Example 1.5: Planck against Rayleigh-Jeans at the Sun's temperature
  Rayleigh-Jeans/Planck at h nu/kT = 0.01, 1, 10: 1.00502, 1.71828, 2202.5
  x = 10: Wien tail x e^-x over x/(e^x - 1) = 0.9999546 (1 - e^-10 = 0.9999546)
```

The classical law is right to 0.5% at `x = 0.01`, too high by `e − 1 = 1.72` at `x = 1`, and by 2202 at `x = 10` (249 nm at this temperature). There Wien's exponential is accurate to `e^{−10} = 4.5 × 10⁻⁵`. The classical and Wien laws cover the two ends of the spectrum, and Planck's law joins them.

#### Freezing Out the High-Frequency Modes

It is tempting to conclude that the classical law is fine near the peak and wrong only in the far tail. It is not. The total Planck energy is proportional to

    ∫₀^∞ x³/(eˣ − 1) dx = π⁴/15 = 6.4939…

([§1.1.3](#113-wiens-law-and-the-stefanboltzmann-law) evaluates the integral), while the classical energy below `x = X` is proportional to `∫₀^X x² dx = X³/3`, in the same units. The classical cavity has already stored as much energy as the true cavity holds in total once `X³/3 = π⁴/15`, at

    X = (3π⁴/15)^{1/3} = 2.6908.

**Example 1.6** (Where the classical energy overshoots). The program finds the crossing by root-finding, compares it with the peak of `B_ν` at `x = 2.821439` (Exercise 1.7), and computes the share of Planck's energy below the crossing, checked against an independent series:

```text
--- Example 1.6: Where the classical energy overshoots
  RJ energy up to h nu/kT = X exceeds Planck's total once X > 2.6908
  peak of B_nu at x = 2.821439; Planck's own share below X = 2.6908: 0.3254
  RJ energy below x = 10: 333.3, Planck's total: 6.4939 (ratio 51.3)
```

The classical law has stored the *entire* true energy before reaching the peak of the true spectrum, where the true spectrum has accumulated only a third of its energy; by `x = 10` it holds 51 times the true total. Quantization does not correct the classical law at the margins; it removes almost all of its energy.

A budget is a good picture. Equipartition shares the heat of the walls equally among infinitely many shareholders, and so cannot pay anyone. Quantization sets a minimum share `hν` that rises with frequency, and only the modes up to a few times `k_B T/h` get anything. Their number grows like `T³` and each holds about `k_B T`, which is the origin of the `T⁴` law of [§1.1.3](#113-wiens-law-and-the-stefanboltzmann-law). The same freezing out explains why the heat capacities of solids fall at low temperature.

#### Exercises

**Exercise 1.4.** Show that `⟨E⟩ = −∂ ln Z/∂β` for any system with partition function `Z = Σ e^{−βE_n}`, and use it to rederive Planck's mean energy.

<details><summary>Answer</summary>

`−∂ ln Z/∂β = −(1/Z) Σ (−E_n) e^{−βE_n} = Σ E_n e^{−βE_n}/Z = ⟨E⟩`. With `E_n = nhν`, `ln Z = −ln(1 − e^{−βhν})`, and `−∂/∂β` of it gives `hν e^{−βhν}/(1 − e^{−βhν}) = hν/(e^{βhν} − 1)`.

</details>

**Exercise 1.5.** Expand `⟨E⟩/(k_B T) = x/(eˣ − 1)` to second order in `x` and test the result at `x = 0.1`. What is the first quantum correction to equipartition?

<details><summary>Answer</summary>

`x/(eˣ − 1) = 1 − x/2 + x²/12 − x⁴/720 + …` (the Bernoulli numbers). At `x = 0.1` the exact value is 0.95083319 and the three-term series gives 0.95083333; the difference is the `x⁴/720` term. The first correction, `−hν/2`, lowers every mode's energy by half a quantum. [Chapter 5](05-harmonic-oscillator.md) meets the same half quantum from the other side, as the zero-point energy `hν/2` of the oscillator's ground state, which Planck's `E_n = nhν` leaves out.

</details>

**Exercise 1.6.** The cosmic microwave background is a blackbody at 2.725 K. Up to what frequency is the Rayleigh–Jeans law within 10% of Planck's law?

<details><summary>Answer</summary>

Solve `(eˣ − 1)/x = 1.1`: `x = 0.1877` and `ν = xk_B T/h = 10.66 GHz`. Below about 10 GHz radio astronomers may use the Rayleigh–Jeans law; above it, Planck's.

</details>

### 1.1.3 Wien's Law and the Stefan–Boltzmann Law

Planck's law contains two earlier laws, each with a constant that classical physics could not compute, and computes both from `h`, `c` and `k_B`.

#### Per Unit Frequency or Per Unit Wavelength

Spectrometers often measure per unit *wavelength*. `B_ν dν` is the power in a frequency band, and the same power per wavelength band is `B_λ |dλ|`. With `ν = c/λ`, `|dν/dλ| = c/λ²`, so

    B_λ = B_ν |dν/dλ| = (2hc²/λ⁵) · 1/(eˣ − 1),    x = hc/(λ k_B T).

The two curves describe the same light but have different shapes, because a fixed interval of wavelength is a wide frequency band at short wavelengths and a narrow one at long wavelengths. Likewise, people per kilometre of road and people per minute of driving differ wherever the speed limit changes, though they count the same people.

**Example 1.7** (Two densities, one spectrum). At `T = 5772 K` and `λ = 500 nm` the program compares `planck_radiance_lambda` with `planck_radiance_nu` times `c/λ²`, then integrates both over 400–700 nm and computes the visible share of the total:

```text
--- Example 1.7: Two densities, one spectrum
  T = 5772 K, lambda = 500 nm: B_lambda = 2.62385e+13 W m^-2 sr^-1 m^-1
  B_nu(c/lambda) = 2.18806e-08 W m^-2 sr^-1 Hz^-1; B_nu c/lambda^2 = 2.62385e+13
  400-700 nm: int B_lambda d lambda = 7.34011e+06, int B_nu d nu = 7.34011e+06 W m^-2 sr^-1
  share of the total flux sigma T^4 in 400-700 nm: 0.3664
```

The densities differ by 21 orders of magnitude in their units, yet the band power is identical. Only 37% of a 5772 K blackbody's output is visible.

#### Wien's Displacement Law

Where does `B_λ` peak? With `x = hc/(λk_B T)`, `B_λ ∝ x⁵/(eˣ − 1)` at fixed `T`. Setting the derivative with respect to `x` to zero gives `5x⁴(eˣ − 1) = x⁵eˣ`, which simplifies to

    x = 5(1 − e^{−x}).

This transcendental equation has one positive root, which the module brackets with Brent's method:

```python
def wien_peak_x(power=5):
    return optimize.brentq(lambda x: x - power * (1 - np.exp(-x)), 0.5, 20.0, xtol=1e-15)
```

The root also has a closed form. Write `x = 5 + w`; then `w e^{w} = −5e^{−5}`, so `w = W₀(−5e^{−5})`, where `W₀` is the principal branch of the Lambert W function, the inverse of `w ↦ w e^w`. Since `x` is a fixed number, the peak wavelength is inversely proportional to the temperature:

    λ_max T = b = hc/(x k_B).

This is Wien's displacement law: double the temperature and the peak moves to half the wavelength, which is why a heated poker glows first red, then yellow-white.

**Example 1.8** (Wien's root and the displacement law). The program checks the root against the Lambert W form and `b` against CODATA, then finds the maximum of `B_λ` numerically at four temperatures:

```text
--- Example 1.8: Wien's root and the displacement law
  peak of B_lambda: x = 5(1 - e^-x)  ->  x = 4.9651142317
  Wien constant b = hc/(x k_B) = 2.8977720 mm K
  cosmic background T =  2.725 K: lambda_max = b/T =  1063.4026 um
  human skin        T =    306 K: lambda_max = b/T =     9.4698 um
  lamp filament     T =   2800 K: lambda_max = b/T =     1.0349 um
  Sun               T =   5772 K: lambda_max = b/T =     0.5020 um
```

The cosmic background peaks near a millimetre; skin at 9.5 μm, which is why thermal cameras work at 8–14 μm; a filament lamp near 1 μm, so most of its power is heat; and the Sun at 502 nm. This is the coincidence noted in Example 1.2: at the Sun's surface `k_B T = 0.50 eV`, and the peak photon energy `4.965 k_B T = 2.47 eV` is visible. Our eyes evolved to use the light the Sun emits most.

#### The Stefan–Boltzmann Law

The power radiated per unit area of a black surface is `M = π∫₀^∞ B_ν dν`; the `π` comes from integrating the radiance over the outward hemisphere with the `cos θ` projection factor. Substitute `ν = x k_B T/h`:

    M = (2πk_B⁴T⁴/(h³c²)) ∫₀^∞ x³/(eˣ − 1) dx = σT⁴.

All the temperature dependence has come out as `T⁴`. To evaluate the pure number, expand `1/(eˣ − 1) = Σ_{n≥1} e^{−nx}` and integrate term by term, using `∫₀^∞ x³ e^{−nx} dx = 3!/n⁴`:

    ∫₀^∞ x³/(eˣ − 1) dx = 6 Σ_{n≥1} 1/n⁴ = Γ(4) ζ(4) = 6 · π⁴/90 = π⁴/15.

Here `Γ(4) = 3! = 6` and `ζ(4) = Σ 1/n⁴ = π⁴/90` is a value of the Riemann zeta function. Therefore

    σ = 2π⁵ k_B⁴ / (15 h³ c²).

The module computes the integral by adaptive quadrature, so that the program can check the analytic result.

**Example 1.9** (The Stefan–Boltzmann constant and the Sun). The program checks `planck_integral` and `stefan_boltzmann_from_planck`, then computes the Sun's luminosity from its nominal radius `R = 6.957 × 10⁸ m`:

```text
--- Example 1.9: The Stefan-Boltzmann constant and the Sun
  integral x^3/(e^x - 1) = 6.493939402267   (pi^4/15 = 6.493939402267)
  sigma = 2 pi k^4 I/(h^3 c^2) = 5.670374e-08 W m^-2 K^-4
  Sun: sigma T^4 = 6.2939e+07 W/m^2; 4 pi R^2 sigma T^4 with R = 6.957e8 m: 3.8280e+26 W
```

The quadrature reproduces `π⁴/15` to twelve digits and `σ` matches CODATA to 10⁻¹¹. Before Planck, `σ` was a measured number; now it is a combination of the exact constants `h`, `c` and `k_B`, so `σ` and `b` are exact too. The luminosity, 3.828 × 10²⁶ W, is the International Astronomical Union's nominal value: each square metre of the Sun emits 63 MW.

#### Exercises

**Exercise 1.7.** The Sun's effective temperature is 5772 K. Find the wavelength at which `B_λ` peaks. Then find the frequency at which `B_ν` peaks (solve `x = 3(1 − e^{−x})`, for instance with `qm.wien_peak_x(3)`) and convert it to `c/ν`. Why do the two "peak wavelengths" differ?

<details><summary>Answer</summary>

`λ_max = b/T = 502.0 nm`. The `B_ν` peak is at `x = 2.821439`, i.e. `ν = 339.3 THz`, and `c/ν = 883 nm`. `B_λ` and `B_ν` are densities per unit `λ` and per unit `ν`, related by the Jacobian `c/λ²`, which moves the maximum. Neither peak is "the" colour of the Sun; a density's maximum depends on the variable it is a density in.

</details>

**Exercise 1.8.** Show that `∫₀^∞ x³/(eˣ − 1) dx = Γ(4)ζ(4)` by expanding `1/(eˣ − 1) = Σ e^{−nx}`, and hence derive `σ = 2π⁵k_B⁴/(15h³c²)`.

<details><summary>Answer</summary>

`∫₀^∞ x³e^{−nx}dx = 6/n⁴` (substitute `u = nx`), and `Σ 6/n⁴ = 6ζ(4) = 6π⁴/90 = π⁴/15`. Summing the series numerically to 10⁵ terms gives 6.4939394023, equal to `π⁴/15`. Multiply by `2πk_B⁴/(h³c²)` to get `σ = 2π⁵k_B⁴/(15h³c²)`.

</details>

**Exercise 1.9.** For a body at 300 K, find the peak of `B_λ`, the peak of `B_ν`, and the factor by which the Rayleigh–Jeans law overestimates the spectrum at the `B_ν` peak.

<details><summary>Answer</summary>

`b/T = 9.659 μm`. The `B_ν` peak is at `x = 2.821439`, `ν = 17.64 THz`, `c/ν = 17.0 μm`. There the classical law is too high by `(eˣ − 1)/x = 5.60`: the classical theory fails by a factor of five at the very peak of room-temperature radiation, not only in the ultraviolet.

</details>

## 1.2 Light Comes in Quanta: Photons

Planck regarded the steps `nhν` as a property of the oscillators in the walls; the radiation, he thought, was still Maxwell's continuous wave. Einstein (1905) proposed that light itself consists of quanta of energy `hν`, emitted and absorbed whole. [§1.2.1](#121-the-photoelectric-effect) follows the evidence, the photoelectric effect. [§1.2.2](#122-energy-number-and-momentum-of-photons) computes the energy, number and momentum of photons in practical cases.

### 1.2.1 The Photoelectric Effect

Light falling on a clean metal can knock electrons out of it. Hertz noticed this in 1887, and by 1902 Lenard had measured its main features. They contradict the wave picture on every count.

#### The Experiment and Its Puzzles

In a vacuum tube, light falls on one electrode, the *cathode*, and freed electrons travel to the *anode*, where they register as a current. A retarding voltage pushes back against them; at the *stopping voltage* `V_s` the current falls to zero, because the fastest electrons just fail to climb the potential hill. Their kinetic energy on leaving the metal is therefore `K_max = eV_s`.

The minimum energy needed to pull an electron out through the surface is the *work function* `φ`, a few eV for common metals. The wave theory predicts that a brighter light, with a stronger field, shakes the electrons harder; that any frequency works if the light is bright enough; and that dim light needs time to deliver enough energy. The measurements:

| Observation | Wave prediction | What is measured |
|---|---|---|
| `K_max` against intensity | grows with intensity | independent of intensity |
| `K_max` against frequency | no particular dependence | grows linearly with `ν` |
| threshold | none: any `ν` works if bright enough | no emission below a threshold `ν₀` |
| delay in dim light | seconds to hours | none measurable (nanoseconds) |
| current against intensity | grows | proportional to intensity |

Only the last line agrees with the wave picture.

**Example 1.10** (How long would a wave take to free an electron?). Light of 1 mW/m² (dim room light) falls on sodium, `φ ≈ 2.28 eV`. In the wave picture an electron collects energy from a small area, generously one atom's, about `10⁻¹⁹ m²`:

```text
--- Example 1.10: How long would a wave take to free an electron?
  work function 2.28 eV = 3.6530e-19 J; intensity 1 mW/m^2 on an area 1e-19 m^2
  power collected 1.0e-22 W; time to gather 2.28 eV: 3653 s = 61 min
```

An hour. In the experiment the first electrons appear within nanoseconds, however dim the light. A dim light produces fewer electrons, not slower ones.

#### Einstein's Equation

Einstein's proposal is that light of frequency `ν` delivers its energy in indivisible quanta of `hν`, later called *photons*, and that each emitted electron absorbs exactly one. Energy conservation for that one electron reads

    K_max = hν − φ,    or    eV_s = hν − φ.

The electrons that leave with `K_max` are those that needed only `φ` to escape. Every observation follows: a brighter light means more photons, not bigger ones; `V_s` is linear in `ν` with slope `h/e` for every metal; there is no delay, since the energy arrives in one piece; and below the threshold frequency `ν₀ = φ/h` (above `λ_th = hc/φ`) no photon can free an electron, and no number of them helps, because each electron absorbs one at a time.

The threshold is the heart of it. A hailstone breaks a window that a shower of raindrops of the same total mass cannot, because the damage is done one impact at a time.

In practical units, `E = hν = hc/λ`, and the combination

    hc = 1239.842 eV nm

turns nanometres into electronvolts: a 1240 nm photon has 1 eV, a 620 nm photon 2 eV. The module's functions are direct transcriptions:

```python
def photon_energy_ev(wavelength):
    return H_PLANCK * C_LIGHT / (np.asarray(wavelength, dtype=float) * EV)

def stopping_voltage(wavelength, work_function_ev):
    return np.maximum(photon_energy_ev(wavelength) - work_function_ev, 0.0)
```

In these units the stopping voltage in volts is numerically the kinetic energy in eV.

**Example 1.11** (Stopping voltages for a work function of 2.28 eV). The program evaluates `stopping_voltage` at three wavelengths for `φ = 2.28 eV` and finds the threshold `hc/φ`:

```text
--- Example 1.11: Stopping voltages for a work function of 2.28 eV
  hc = 1239.84198 eV nm; 400 nm photon: 3.0996 eV
  work function 2.28 eV: V_s(400 nm) = 0.8196 V, V_s(250 nm) = 2.6794 V, V_s(550 nm) = 0.0 V (threshold 543.8 nm)
```

Violet light at 400 nm carries 3.10 eV, and a reverse voltage of 0.82 V stops its electrons. Ultraviolet at 250 nm needs 2.68 V. Light at 550 nm carries 2.25 eV, just under the work function, and frees no electrons however bright: the threshold is at 543.8 nm. Most metals have larger work functions and respond only to ultraviolet, which is why photocathodes for visible light use alkali metals.

#### Millikan's Line and the Measurement of h

Einstein's equation predicts that the slope of `V_s` against `ν` is `h/e` for every metal, with the same `h` that Planck fitted to blackbody spectra. Millikan (1916) spent years testing this, cutting fresh alkali-metal surfaces in vacuum, and found the predicted lines, with `h` within about 1% of its modern value. He stayed sceptical of photons, but his data settled the matter.

Fit `V_s = aν + c`: the slope gives `h = ea` and the intercept gives `φ = −ec`.

**Example 1.12** (Millikan's line: h from the stopping voltages). The program simulates two metals at seven wavelengths from 200 to 500 nm with 5 mV of seeded noise, drops the points below threshold, and fits a line:

```text
--- Example 1.12: Millikan's line: h from the stopping voltages
  7 wavelengths 200-500 nm, stopping voltages with 5 mV rms noise; straight-line fit V_s = a nu + c
  phi (eV)   points   fitted h = e a (J s)   h/e (V s)      phi = -e c (eV)
      2.28        7   6.6308e-34             4.1386e-15     2.279
      3.00        5   6.6135e-34             4.1278e-15     2.988
  exact: h = 6.6261e-34 J s, h/e = 4.1357e-15 V s; standard error of the last slope 0.2%
```

Both metals give the same slope within the noise, and `h` agrees with the exact value within 0.2%, consistent with the standard error. The intercepts recover the work functions within about 10 mV. The second metal has only five points because its threshold is 413 nm. Plotted (the notebook does so), the lines are parallel.

#### Exercises

**Exercise 1.10.** A metal has `φ = 4.5 eV`, roughly that of tungsten. Find its threshold wavelength and the stopping voltage at 200 nm. Can visible light ever free electrons from it?

<details><summary>Answer</summary>

`λ_th = 1239.842/4.5 = 275.5 nm`, in the ultraviolet. At 200 nm, `V_s = 6.199 − 4.5 = 1.699 V`. No visible photon (at most 3.1 eV, at 400 nm) can free an electron, whatever the intensity.

</details>

**Exercise 1.11.** You double the intensity of the 400 nm light in Example 1.11. Predict what happens to the stopping voltage and to the photocurrent. Then predict what the wave theory would say.

<details><summary>Answer</summary>

The stopping voltage stays at 0.8196 V, because each photon still carries 3.0996 eV. The photocurrent doubles, because twice as many photons arrive per second, each freeing at most one electron. The wave theory predicts a larger stopping voltage, since the field amplitude grows by `√2`, and is contradicted by experiment.

</details>

**Exercise 1.12.** Show that the line `V_s(ν)` crosses zero at `ν₀ = φ/h` and compute `ν₀` for `φ = 2.28 eV`. Why must the slope be the same for every metal, while the intercept is not?

<details><summary>Answer</summary>

`eV_s = hν − φ = 0` at `ν₀ = φ/h = 551.3 THz`, which is `c/ν₀ = 543.8 nm`, the threshold of Example 1.11. The slope is `h/e`, a property of light (the energy per photon per unit frequency) and of the electron's charge, neither of which depends on the metal. The intercept is `−φ/e`, a property of the surface.

</details>

### 1.2.2 Energy, Number and Momentum of Photons

Three numbers describe a beam of photons: the energy of each, how many arrive per second, and the momentum each carries.

#### Photon Energies Across the Spectrum

Whether a photon can free an electron, break a chemical bond or ionize an atom depends on comparing `hν` with the energy the process needs: a few eV for a bond, 4–25 eV to ionize an atom, against 0.026 eV for `k_B T` at room temperature.

**Example 1.13** (Photon energies across the spectrum). The program evaluates `photon_energy_ev` for sources from radio to X-rays and gives the ratio `hν/(k_B T)` at 300 K:

```text
--- Example 1.13: Photon energies across the spectrum
  source                     wavelength       E = hc/lambda      h nu/(k_B T), 300 K
  FM radio, 100 MHz          2.9979e+00 m     4.1357e-07 eV      1.600e-05
  microwave oven, 2.45 GHz   1.2236e-01 m     1.0132e-05 eV      3.919e-04
  CO2 laser                  1.0600e-05 m     1.1697e-01 eV      4.524e+00
  HeNe laser                 6.3280e-07 m     1.9593e+00 eV      7.579e+01
  violet                     4.0000e-07 m     3.0996e+00 eV      1.199e+02
  UV lamp                    2.5000e-07 m     4.9594e+00 eV      1.918e+02
  Cu K-alpha X-ray           1.5406e-10 m     8.0478e+03 eV      3.113e+05
```

Radio and microwave photons carry a hundred-thousandth of an electronvolt or less, far below any bond energy and below `k_B T`, so for radio engineers light is a classical wave. Microwave ovens heat food by making water molecules rotate, which needs no threshold; they cannot break bonds. Visible photons, at 2–3 eV, just drive the chemistry of vision and photosynthesis, while ultraviolet photons of 4–5 eV break bonds in DNA, which is why ultraviolet light causes sunburn and visible light does not, however bright. The last column is the `x` of [§1.1.2](#112-plancks-quantum-hypothesis): a room-temperature oven emits essentially no visible light, since its visible modes, at `x` from 69 to 120, are frozen out by factors below `e^{−68}`.

#### Counting Photons

A beam of power `P` carries `Ṅ = P/(hν)` photons per second. Ordinary beams contain so many that the graininess of light is invisible, as the graininess of water is in a river. Reduce the power enough, though, and the photons arrive one at a time.

**Example 1.14** (Counting photons in a beam). For a helium–neon (HeNe) laser at 632.8 nm the program computes the photon rate at 1 mW and at 1 fW (`10⁻¹⁵ W`, after heavy attenuation), and the mean distance `c/Ṅ` between photons along the beam:

```text
--- Example 1.14: Counting photons in a beam
  HeNe 632.8 nm, P = 1e-03 W: 3.1856e+15 photons/s; mean spacing c/rate = 9.411e-08 m
  HeNe 632.8 nm, P = 1e-15 W: 3.1856e+03 photons/s; mean spacing c/rate = 9.411e+04 m
```

At 1 mW photons are 94 nm apart, closer than a wavelength. At 1 fW there are about 3200 per second, 94 km apart, and a metre-long apparatus almost never holds two at once. Light this faint still makes interference fringes once enough photons are recorded, so the fringes cannot come from photons interfering with each other ([§1.4.2](#142-one-particle-at-a-time)).

#### Photon Momentum

Maxwell's theory already gives a pulse of light of energy `E` a momentum `E/c`. Relativity agrees: `E² = (pc)² + (mc²)²`, and a photon has no rest mass, so `E = pc`. With `E = hc/λ`,

    p = E/c = h/λ.

This formula, linking a particle property to a wave property through `h`, is the hinge of [§1.3](#13-matter-waves).

Compton (1923) confirmed it for single photons: X-rays scattered by nearly free electrons come out with a longer wavelength,

    Δλ = (h/(m_e c)) (1 − cos θ),

at scattering angle `θ`, exactly as energy and momentum conservation predict for a billiard-ball collision between a photon of momentum `h/λ` and an electron at rest. `λ_C = h/(m_e c)` is the electron's *Compton wavelength*. A classical wave would scatter at its own wavelength.

**Example 1.15** (Photon momentum, radiation pressure and the Compton wavelength). The program compares `h/λ` with `E/c`, computes the force of a 1 W beam on an absorber (`P/c`) and on a mirror (`2P/c`), and the Compton shift of a copper X-ray line at 90°:

```text
--- Example 1.15: Photon momentum, radiation pressure and the Compton wavelength
  632.8 nm photon: p = h/lambda = 1.0471e-27 kg m/s;  E/c = 1.0471e-27
  1 W beam: force when absorbed P/c = 3.3356e-09 N, when reflected 2P/c = 6.6713e-09 N
  electron Compton wavelength h/(m_e c) = 2.4263102 pm
  Compton shift at 90 deg on Cu K-alpha (0.15406 nm): 2.4263 pm = 1.57%
```

A watt of light pushes with a few nanonewtons, which is why radiation pressure is noticed only where nothing else pushes, as on a solar sail. The Compton shift is a fixed length, 2.4 pm at 90°: five parts in a million of visible light and unobservable, but 1.6% of an X-ray wavelength. Short wavelengths reveal the photon's particle nature, and long ones hide it.

#### Exercises

**Exercise 1.13.** A microwave oven emits 800 W at 2.45 GHz. How many photons per second is that, and how much energy does each carry? Why do microwaves not cause the chemical damage that ultraviolet light does?

<details><summary>Answer</summary>

`Ṅ = P/(hν) = 4.928 × 10²⁶` photons per second, each with 10.13 μeV. Breaking a chemical bond needs a few eV, about 300,000 times more than one photon has, and each molecule absorbs photons one at a time. Microwaves heat by driving molecular rotation, which needs no threshold; the damage done by ultraviolet light comes from single photons with energies above bond energies.

</details>

**Exercise 1.14.** Starting from `E² = (pc)² + (mc²)²`, show that a massless particle has `E = pc`, and that the same relation together with `E = hν` gives `p = h/λ`. What is the momentum of an 8.05 keV X-ray photon?

<details><summary>Answer</summary>

With `m = 0`, `E = |p|c`. Then `p = hν/c = h/λ` since `λν = c`. For 8.05 keV, `p = E/c = 8.05 × 10³ × 1.602 × 10⁻¹⁹/(3.00 × 10⁸) ≈ 4.3 × 10⁻²⁴ kg m/s`, equal to `h/λ` with `λ = 0.154 nm`.

</details>

**Exercise 1.15.** At the Earth's distance the Sun delivers about 1361 W/m². What force does it exert on a perfectly reflecting solar sail of 100 m² facing the Sun?

<details><summary>Answer</summary>

`F = 2IA/c = 2 × 1361 × 100/(2.998 × 10⁸) = 0.908 mN`, less than a millinewton: the weight of a tenth of a gram. Small, but it acts continuously and without fuel.

</details>

## 1.3 Matter Waves

By 1923 light was known to behave as a wave in interference experiments and as a stream of particles in the photoelectric and Compton effects. Louis de Broglie asked the converse question: if waves can behave like particles, can particles behave like waves? His answer, in his thesis (de Broglie 1925), was a formula for the wavelength of any particle. [§1.3.1](#131-the-de-broglie-hypothesis) develops it and computes the wavelengths that matter. [§1.3.2](#132-diffraction-and-the-matter-wave) describes the experiment that confirmed it and the properties of the wave that [Chapter 2](02-schrodinger-equation.md) builds on.

### 1.3.1 The de Broglie Hypothesis

The photon relations `E = hν` and `p = h/λ` tie particle properties (energy, momentum) to wave properties (frequency, wavelength). De Broglie proposed that they hold for every particle.

#### A Wavelength for Every Particle

For a particle of momentum `p`, the *de Broglie wavelength* is

    λ = h/p = h/√(2mK)    (non-relativistic, kinetic energy K = p²/2m).

The argument was one of unity, not of data: if nature uses the same `h` for the graininess of light and for the steps of atomic energies, both descriptions should apply to both. De Broglie also noticed that Bohr's rule for hydrogen's orbits, angular momentum `nħ`, becomes "a whole number of wavelengths around the orbit", the condition for a standing wave on a closed loop. The idea that bound states are standing waves runs through [Chapter 4](04-square-wells.md), [Chapter 5](05-harmonic-oscillator.md) and [Chapter 10](10-hydrogen.md).

Why do baseballs not diffract? Waves reveal themselves only at obstacles comparable to their wavelength: sound bends around doorways because its wavelength is a metre, while light, at half a micrometre, casts sharp shadows. Because `h` is tiny, the wavelength of anything we can hold is far smaller than any structure that could diffract it.

**Example 1.16** (A baseball, a dust grain and an electron). The program computes `h/(mv)` for a pitched baseball and for a slowly drifting dust grain, and `de_broglie_wavelength(100.0)` for a 100 eV electron:

```text
--- Example 1.16: A baseball, a dust grain and an electron
  baseball 0.145 kg at 40 m/s:      lambda = 1.142e-34 m
  dust grain 1e-15 kg at 1 mm/s:    lambda = 6.626e-16 m
  electron at 100 eV:               lambda = 1.2264e-10 m = 0.1226426 nm
```

The baseball's wavelength is 10⁻¹⁹ times the size of a proton, and even the dust grain's is smaller than a nucleus. The electron's 0.12 nm, however, is the spacing between atoms in a solid: a crystal is a diffraction grating of the right size.

#### The Electron in Practical Units

For an electron accelerated from rest through a potential difference `V`, the kinetic energy is `K = eV`, and the wavelength becomes

    λ = h/√(2m_e eV) = 1.2264 nm / √(K/eV).

The module implements the general formula, with an option for the relativistic momentum of the next topic:

```python
def de_broglie_wavelength(kinetic_energy_ev, mass=M_E, relativistic=False):
    k = np.asarray(kinetic_energy_ev, dtype=float) * EV
    if relativistic:
        p = np.sqrt(k**2 + 2 * k * mass * C_LIGHT**2) / C_LIGHT
    else:
        p = np.sqrt(2 * mass * k)
    return H_PLANCK / p
```

A useful way to check the constant by hand is through energies: `λ = hc/√(2mc²K)`, with `hc = 1239.842 eV nm` and the electron's rest energy `m_e c² = 510,999 eV`.

**Example 1.17** (The electron's wavelength in practical units). The program computes the constant and a table of wavelengths:

```text
--- Example 1.17: The electron's wavelength in practical units
  lambda = h/sqrt(2 m e V) = 1.2264260 nm / sqrt(K/eV)
  K =      1 eV: lambda = 1.2264 nm
  K =     10 eV: lambda = 0.3878 nm
  K =     54 eV: lambda = 0.1669 nm
  K =    100 eV: lambda = 0.1226 nm
  K =   1000 eV: lambda = 0.0388 nm
```

A hundredfold increase in energy shortens the wavelength tenfold. From 10 eV to 1000 eV the wavelength spans the interatomic spacings of solids, which is why low-energy electron diffraction works in that range.

#### Fast Electrons: the Relativistic Momentum

The formula `p = √(2mK)` assumes `K ≪ mc²`. In general the relativistic energy–momentum relation gives

    (pc)² = (K + mc²)² − (mc²)² = K² + 2Kmc²,

so `pc = √(K² + 2Kmc²)`. Factor out the non-relativistic part: `pc = √(2Kmc²) · √(1 + K/(2mc²))`. The relativistic wavelength is therefore shorter by the factor `(1 + K/(2mc²))^{−1/2} ≈ 1 − K/(4mc²)` for small `K/(mc²)`. The fractional shortening is about `K/(4mc²)`.

**Example 1.18** (When the electron is fast). The program compares both forms at 100 eV, and at 100 keV and 1 MeV, typical of transmission electron microscopes:

```text
--- Example 1.18: When the electron is fast
  electron, 100 eV: lambda = 0.1226426 nm (relativistic 0.1226366 nm)
  fractional shortening 4.892019e-05; K/(4 mc^2) = 4.892378e-05
  K =    100 keV: non-relativistic 3.8783 pm, relativistic 3.7014 pm
  K =   1000 keV: non-relativistic 1.2264 pm, relativistic 0.8719 pm
```

At 100 eV the correction is 5 × 10⁻⁵, and the first-order estimate matches it to 0.01%. At 100 keV it is 4.6%, and at 1 MeV the non-relativistic formula is wrong by 40%. Electron microscopes resolve far below the wavelength of light because their electrons have picometre wavelengths, and their designers must use the relativistic formula.

#### Exercises

**Exercise 1.16.** Thermal neutrons have `K ≈ 0.0253 eV`. Compute their de Broglie wavelength (use `qm.de_broglie_wavelength` with `mass=scipy.constants.m_n`) and explain why neutron diffraction is a tool of crystal structure analysis.

<details><summary>Answer</summary>

`λ = h/√(2m_n K) = 0.1798 nm`, comparable to interatomic spacings. Having no charge, neutrons penetrate deep into a sample and scatter from the nuclei and (through their magnetic moment) from unpaired electron spins, not from the electron cloud as X-rays do. They locate light atoms such as hydrogen, and they map magnetic order.

</details>

**Exercise 1.17.** A photon and an electron both have energy 100 eV. Compare their wavelengths and show that the ratio is `√(2mc²/K)` for `K ≪ mc²`.

<details><summary>Answer</summary>

Photon: `λ = hc/E = 12.40 nm`. Electron: 0.1226 nm. The ratio is `(hc/K)/(hc/√(2mc²K)) = √(2mc²/K) = 101.1`. At the same energy a massive particle has much more momentum than a photon, hence a much shorter wavelength.

</details>

**Exercise 1.18.** At what kinetic energy is the relativistic wavelength of an electron 1% shorter than the non-relativistic one? Compare with the first-order estimate `K/(4mc²) = 0.01`.

<details><summary>Answer</summary>

The exact ratio is `λ_r/λ_nr = (1 + K/(2mc²))^{−1/2} = 0.99`, so `K = 2mc²(1/0.99² − 1) = 20.75 keV`. The first-order estimate gives `K = 0.04 mc² = 20.44 keV`, 1.5% low. Above about 20 keV, use the relativistic formula.

</details>

### 1.3.2 Diffraction and the Matter Wave

A wavelength is a hypothesis until something diffracts. This section describes the experiment that showed electrons do, extends the result to atoms and molecules, and asks what kind of wave the de Broglie wave is.

#### A Crystal Surface as a Grating

A diffraction grating is a row of scatterers with spacing `d`. Waves scattered by neighbouring scatterers toward an angle `θ` travel paths that differ by `d sin θ`, and they reinforce each other when that difference is a whole number of wavelengths:

    d sin θ = nλ,    n = 0, ±1, ±2, …

A crystal surface is such a grating, with rows of atoms as scatterers. Davisson and Germer (1927) fired electrons at a nickel crystal and found, at 54 eV, a strong peak of scattered electrons at 50°, which no picture of bouncing particles explains. The atomic rows of their nickel surface are `d = 0.215 nm` apart.

**Example 1.19** (Davisson and Germer's 54 eV electrons). The program computes the wavelength at 54 eV, the first-order angle `sin θ = λ/d`, and the lowest energy at which a first-order maximum exists:

```text
--- Example 1.19: Davisson and Germer's 54 eV electrons
  Davisson-Germer, 54 eV: lambda = 0.1669 nm; first maximum at sin(theta) = lambda/d, d = 0.215 nm: theta = 50.9 deg
  no first-order maximum unless lambda < d: K > (h/d)^2/(2m) = 32.54 eV
```

The predicted 50.9° agrees with the measured 50° within the resolution of the 1927 apparatus. Below 32.5 eV the wavelength exceeds the row spacing and the first-order beam cannot exist; Davisson and Germer saw the peak grow and fade as they varied the energy around 54 eV, as a grating should.

#### Atoms and Molecules

Nothing in de Broglie's formula is specific to electrons. Neutrons diffract from crystals (Exercise 1.16). Helium atoms diffract from crystal surfaces, as shown in 1930. In 1999 Arndt and colleagues sent C₆₀ molecules, footballs of 60 carbon atoms, through a grating with a 100 nm period and saw interference.

**Example 1.20** (Atoms and molecules are waves too). The program computes the wavelength of a helium atom at its root-mean-square speed `√(3k_BT/m)` at 300 K, and of a C₆₀ molecule (720 u) at 220 m/s, a speed in the range of the 1999 experiment:

```text
--- Example 1.20: Atoms and molecules are waves too
  helium-4 at its rms speed at 300 K (1367 m/s): lambda = 0.0729 nm
  C60 (720 u) at 220 m/s: lambda = 2.52 pm, about 1/400 of its 1 nm diameter
```

The helium wavelength is again on the scale of crystal spacings. The C₆₀ wavelength is 400 times smaller than the molecule: what diffracts is the wave of the centre-of-mass motion, whose wavelength is set by the total momentum, not by the size or internal structure.

#### Phase and Group Velocity

What kind of wave is it? De Broglie's relations, written with `ħ = h/(2π)`, the angular frequency `ω = 2πν` and the wavenumber `k = 2π/λ`, are

    E = ħω,    p = ħk.

For a free non-relativistic particle `E = p²/(2m)`, so the wave obeys the *dispersion relation* `ω(k) = ħk²/(2m)`. The simplest wave with these properties is the plane wave `ψ(x, t) = e^{i(kx − ωt)}`. A wave crest moves at the *phase velocity* `ω/k = ħk/(2m) = v/2`, half the particle's speed. That sounds wrong, but crests are not what carries a particle. A localized lump made of waves with nearby wavenumbers, a *wave packet*, moves at the *group velocity* `dω/dk = ħk/m = p/m = v`, the particle's velocity. Water waves show that the two speeds can differ: in deep water the crests travel twice as fast as the group, appearing at its back and vanishing at its front. A matter wave does the opposite, and its crests drift backward through a group that moves twice as fast as they do.

**Example 1.21** (Phase and group velocity of a matter wave). For a 100 eV electron the program computes `k`, `ω`, the phase velocity and, by a finite difference, the group velocity. It then checks by finite differences that the plane wave satisfies `iħ ∂ψ/∂t = −(ħ²/2m) ∂²ψ/∂x²`:

```text
--- Example 1.21: Phase and group velocity of a matter wave
  electron at 100 eV: v = 5.9310e+06 m/s, k = p/hbar = 5.1232e+10 1/m, omega = E/hbar = 1.5193e+17 1/s
  phase velocity omega/k = 2.9655e+06 m/s = 0.5000 v; group velocity d omega/dk = 5.9310e+06 m/s = 1.0000 v
  plane wave: (i hbar dpsi/dt) / (-(hbar^2/2m) d2psi/dx2) = 1.000000 -0.000000i
```

The group velocity equals the particle's velocity, as it must if the wave is to describe the particle's motion. The last line is a preview: the equation follows from `E = ħω`, `p = ħk` and `E = p²/2m` alone, since each `∂/∂t` brings down `−iω` and each `∂/∂x` brings down `ik`. Adding a potential energy `V(x)` gives the Schrödinger equation of [§2.2.1](02-schrodinger-equation.md#221-from-plane-waves-to-a-wave-equation). The complex exponential is not a convenience, as in circuit theory: a real wave `cos(kx − ωt)` does not satisfy this equation.

#### Exercises

**Exercise 1.19.** Davisson and Germer varied the energy. Where is the first-order maximum at 65 eV?

<details><summary>Answer</summary>

`λ = 1.2264/√65 = 0.1521 nm`, `sin θ = 0.1521/0.215`, `θ = 45.0°`. Higher energy, shorter wavelength, smaller angle.

</details>

**Exercise 1.20.** What photon energy has the same wavelength as a 54 eV electron? Use the answer to explain why electron diffraction at these energies probes only the top few atomic layers, while X-ray diffraction probes the bulk.

<details><summary>Answer</summary>

`E = hc/λ = 1239.842/0.1669 = 7.43 keV`, an X-ray. A charged 54 eV electron interacts strongly with the electrons of the solid and loses energy within about a nanometre, so it diffracts from the surface. An X-ray photon of the same wavelength has 140 times the energy, interacts weakly, and travels micrometres or more into the crystal.

</details>

**Exercise 1.21.** For a relativistic particle `E² = (pc)² + (mc²)²`. Show that `v_g = dE/dp = pc²/E` is the particle's velocity and that `v_p v_g = c²`, so the phase velocity exceeds `c`. Evaluate both for a 100 keV electron. Why does `v_p > c` not violate relativity?

<details><summary>Answer</summary>

`dE/dp = pc²/E = γmvc²/(γmc²) = v`, and `v_p = ω/k = E/p`, so `v_p v_g = c²`. For 100 keV, `v_g = 0.5482c` and `v_p = 1.8241c`. No energy or information travels with the crests; signals travel at the group velocity, below `c`.

</details>

## 1.4 Interference and the Meaning of the Wave

Diffraction shows that electrons have a wavelength, but not what is waving. The two-slit experiment, which Feynman called the only mystery of quantum mechanics, forces the question. [§1.4.1](#141-the-two-slit-pattern) computes the pattern; [§1.4.2](#142-one-particle-at-a-time) runs the experiment one particle at a time.

### 1.4.1 The Two-Slit Pattern

Young's two-slit experiment of 1801 established that light is a wave. The same formulas apply to photons, electrons and molecules.

#### Path Difference and Bright Fringes

Two narrow slits a distance `d` apart are lit by the same wave. On a screen at distance `L`, the point at angle `θ` from the axis is reached by two paths that differ by `d sin θ`. Where the difference is a whole number of wavelengths the two waves arrive in step and reinforce; where it is a half-odd number they cancel. The bright fringes sit at

    d sin θ_m = mλ,    m = 0, ±1, ±2, …,

at screen positions `y_m = L tan θ_m`. For small angles `sin θ ≈ tan θ ≈ θ`, the fringes are equally spaced, and

    Δy = λL/d.

Water waves through two gaps in a harbour wall make the same pattern of calm and rough lines. The formula assumes the *Fraunhofer* (far-field) regime, `L ≫ d²/λ`, in which the rays from the two slits to a point are nearly parallel.

**Example 1.22** (Fringe spacing for a HeNe laser). For 632.8 nm light, slits 0.25 mm apart and a screen 1 m away, the program evaluates `fringe_spacing` and the Fraunhofer distance:

```text
--- Example 1.22: Fringe spacing for a HeNe laser
  lambda = 632.8 nm, d = 0.25 mm, L = 1 m: fringe spacing lambda L/d = 2.5312 mm
  angle between fringes lambda/d = 2.5312 mrad; Fraunhofer distance d^2/lambda = 0.0988 m
```

The fringes are 2.5 mm apart, and the screen is ten times the Fraunhofer distance.

#### The Computed Pattern

The module computes the intensity on the screen without the small-angle approximation, using the exact `sin θ = y/√(y² + L²)`:

```python
def double_slit_intensity(y, wavelength, slit_separation, screen_distance, slit_width=0.0):
    y = np.asarray(y, dtype=float)
    s = y / np.hypot(y, screen_distance)
    envelope = np.sinc(slit_width * s / wavelength) ** 2   # np.sinc(u) = sin(πu)/(πu)
    return np.cos(np.pi * slit_separation * s / wavelength) ** 2 * envelope
```

For point slits (`slit_width = 0`) the pattern is `cos²(πd sin θ/λ)`, normalized to 1 on the axis. It comes from adding two waves of equal amplitude whose phases differ by `2πd sin θ/λ` (Exercise 1.24).

**Example 1.23** (The computed pattern: sin θ against tan θ). The program evaluates the pattern on 240,001 points across ±12 mm, locates its maxima, and compares them with `y_m = L tan(arcsin(mλ/d))` and with the small-angle `mλL/d`:

```text
--- Example 1.23: The computed pattern: sin theta against tan theta
  maxima found in +-12 mm: 9 (m = -4 ... 4)
  m = 1: L tan(asin(m lambda/d)) = 2.53121 mm   found 2.53120 mm   m lambda L/d = 2.53120 mm
  m = 4: L tan(asin(m lambda/d)) = 10.12532 mm   found 10.12530 mm   m lambda L/d = 10.12480 mm
  fringe spacing from the computed pattern: 2.5313 mm; lambda L/d = 2.5312 mm
  excess of the mean spacing over lambda L/d: 0.13 um
```

The maxima sit at `L tan θ_m` to within the 0.1 μm grid step. The window holds `m = −4 … 4`, so their mean spacing is exactly `y₄/4`, which exceeds `λL/d` by 0.13 μm per fringe: the difference between `tan θ` and `sin θ` at the outer fringes, where `θ ≈ 10 mrad`.

#### Slits of Finite Width

Real slits have a width `w`. Each slit then diffracts on its own, spreading its light over angles of order `λ/w`, and the two-slit fringes are modulated by the single-slit pattern `sinc²(πw sin θ/λ)`, with `sinc u = sin u/u`. The envelope is zero where `w sin θ = λ`. If that angle coincides with a bright fringe, the fringe is missing.

**Example 1.24** (Slits of finite width: the envelope). With `w = 0.05 mm = d/5`, the program evaluates the pattern at the bright fringes:

```text
--- Example 1.24: Slits of finite width: the envelope
  slit width w = 0.05 mm = d/5: height of bright fringe m (sinc^2(m w/d))
  m = 0: y =  0.0000 mm   height 1.0000
  m = 1: y =  2.5312 mm   height 0.8751
  m = 2: y =  5.0625 mm   height 0.5728
  m = 3: y =  7.5938 mm   height 0.2546
  m = 4: y = 10.1253 mm   height 0.0547
  m = 5: y = 12.6570 mm   height 0.0000
```

The heights follow `sinc²(πm/5)`, and the fifth fringe vanishes because the envelope's first zero falls on it.

#### Exercises

**Exercise 1.22.** Electrons of 54 eV pass through two slits 1 μm apart onto a screen 1 m away. What is the fringe spacing? What does this tell you about electron two-slit experiments?

<details><summary>Answer</summary>

`Δy = λL/d = 0.1669 nm × 1 m/1 μm = 166.9 μm`. Even with micrometre slits the fringes are a sixth of a millimetre apart. Real electron experiments use an electron biprism (a charged wire that deflects the two halves of the beam toward each other) and magnify the pattern with electron lenses.

</details>

**Exercise 1.23.** In the notebook, let the slit width `w` grow toward `d`. Which bright fringes vanish first, and what remains when `w = d`?

<details><summary>Answer</summary>

Fringe `m` vanishes when the envelope zero `w sin θ = λ` meets it, i.e. at `w = d/m`. As `w` grows from small values, the zero moves inward, so the outer fringes are suppressed first: the fourth at `w = d/4`, the third at `d/3`, the second at `d/2`. At `w = d` the zero sits on the first fringe, and every zero of the envelope (`w sin θ = nλ`) sits on a bright fringe, so only the central maximum survives: two slits that touch form a single slit of width `2w`.

</details>

**Exercise 1.24.** Add two waves of equal amplitude `A` with phases `±πd sin θ/λ` and show that the intensity is `4A² cos²(πd sin θ/λ)`.

<details><summary>Answer</summary>

`A e^{iφ/2} + A e^{−iφ/2} = 2A cos(φ/2)` with `φ = 2πd sin θ/λ`; its squared magnitude is `4A² cos²(πd sin θ/λ)`. Normalizing to 1 on the axis gives the module's pattern.

</details>

### 1.4.2 One Particle at a Time

With waves the pattern is no surprise. The surprise comes when the source is so weak that particles pass through one at a time, as Example 1.14 showed is possible.

#### Dots That Build a Pattern

A detector at the screen registers each particle as a single dot, never as a faint spread-out wave. Tonomura and colleagues (1989) did the experiment with electrons, using an electron biprism, the electron version of two slits. At first the dots look random; as thousands accumulate, the fringes appear. Each particle lands at a random spot, but the *probability* of landing near `y` follows the interference pattern.

**Example 1.25** (Building the pattern one particle at a time). The program uses the pattern of Example 1.24 as a probability distribution and draws 50, 500 and 20,000 seeded positions from it, as the notebook does for its histograms. A simple test of whether fringes are present is the share of dots in the "bright halves" of the fringes, where `cos²(πd sin θ/λ) > ½`. Without interference that share would be the share of the screen they cover:

```text
--- Example 1.25: Building the pattern one particle at a time
  share of the screen that is 'bright half': 0.475; exact share of hits there: 0.8183
     N    hits in bright halves    share
     50            43               0.8600
    500           404               0.8080
  20000         16337               0.8168
```

The bright halves cover 47.5% of the window, but they collect 82% of the dots, close to the `½ + 1/π = 0.818` of a pure `cos²` pattern. With 50 dots the share is 0.86 ± 0.05; with 20,000 it is within 0.002 of the exact value. Each dot is a random event; the pattern is a statement about many.

#### Amplitudes Add, Probabilities Do Not

Now close one slit. The dots spread under the single-slit envelope, with no fringes. If each particle went through one slit or the other, the two-slit distribution would be the sum of the two single-slit ones. It is not: at a dark fringe, opening the second slit *reduces* the count to zero.

The rule that works is this: each route contributes a complex number, an *amplitude*; the amplitudes of indistinguishable routes add; and the probability is the squared magnitude of the sum. Two loudspeakers playing the same pure tone illustrate it: at some places in the room the sound is four times as loud as from one speaker, at others it nearly vanishes. Only unrelated sounds simply add their loudnesses.

**Example 1.26** (Amplitudes add, probabilities do not). For point slits the program assigns amplitude `½e^{±iπd sin θ/λ}` to each slit, so that each alone gives probability density ¼. At a bright fringe, a quarter-fringe and a dark fringe it compares the sum of the separate probabilities with the squared sum of the amplitudes, and checks the latter against `double_slit_intensity`:

```text
--- Example 1.26: Amplitudes add, probabilities do not
  point slits, amplitudes psi_1,2 = (1/2) exp(+-i pi d s/lambda), s = sin(theta)
     s d/lambda   |psi_1|^2   |psi_2|^2   sum of separate   |psi_1 + psi_2|^2
         0.00      0.2500      0.2500      0.5000            1.0000
         0.25      0.2500      0.2500      0.5000            0.5000
         0.50      0.2500      0.2500      0.5000            0.0000
  average of |psi_1 + psi_2|^2 over one fringe: 0.500000 (sum of separate: 0.5)
```

The interference term doubles the probability at the bright fringe and removes it at the dark one, and averaged over a fringe it is zero. Interference creates no particles; it moves them from the dark fringes to the bright ones. The amplitude rule is Born's interpretation (Born 1926), and [§2.1.1](02-schrodinger-equation.md#211-probability-from-the-wave-function) makes it precise: the wave function `ψ(x)` is the amplitude, and `|ψ(x)|²` is the probability density of finding the particle at `x`.

#### Electrons One at a Time

Could the dots be due to particles interfering with each other? Not when only one is in the apparatus at a time.

**Example 1.27** (Electrons one at a time). Tonomura's electrons were accelerated through 50 kV. The program computes their relativistic wavelength and speed, and the mean distance between successive electrons at a rate of 1000 per second:

```text
--- Example 1.27: Electrons one at a time
  50 keV electron: lambda = 5.3553 pm, v = 0.4127 c = 1.2372e+08 m/s
  at 1000 electrons/s the mean distance between electrons is 124 km
```

Successive electrons are over a hundred kilometres apart, in an instrument a metre or two long. Each crosses alone, yet the fringes build up: each electron's amplitude passes on both sides of the biprism and interferes with itself. If a detector at the slits records which one each electron used, the fringes disappear (Exercise 1.25).

#### Planck's Constant Sets the Scale

When does all this matter? Two dimensionless ratios answer it. For radiation, compare the quantum `hν` with the thermal energy `k_B T` (Example 1.13): classical when `hν ≪ k_B T`, quantum when `hν ≳ k_B T`. For matter, compare the *thermal de Broglie wavelength* `λ_th = h/√(2πmk_BT)`, the typical wavelength of a particle at temperature `T`, with the distance between particles. If the waves of neighbouring particles overlap, the particles cannot be treated as classical points.

**Example 1.28** (Two tests for quantum behaviour). At 300 K the program compares `λ_th` with the particle spacing for the conduction electrons of copper (density about 8.5 × 10²⁸ m⁻³) and for nitrogen molecules in air at atmospheric pressure, spacing `(k_BT/P)^{1/3}`:

```text
--- Example 1.28: Two tests for quantum behaviour
  thermal wavelength h/sqrt(2 pi m k_B T) at 300 K:
  electrons in copper: 4.30 nm vs spacing 0.227 nm  (ratio 18.9)
  nitrogen in air:     0.0190 nm vs spacing 3.44 nm  (ratio 0.0055)
```

The electron waves in a metal overlap nineteen spacings deep: electrons in metals are thoroughly quantum, as the Pauli principle of [Chapter 12](12-entanglement-and-bell.md) makes concrete. The nitrogen waves are 180 times smaller than the spacing, and air is a classical gas. Planck's constant is small, but not for light particles, short distances, high frequencies or low temperatures. The remaining chapters build the theory for that regime, starting with the equation for the wave.

#### Exercises

**Exercise 1.25.** A detector placed behind one slit registers every particle that passes through it, without stopping it. What pattern builds up on the screen, and why?

<details><summary>Answer</summary>

The sum of the two single-slit patterns, with no fringes. The two routes are now distinguishable, because the detector's record tells them apart, so their probabilities add instead of their amplitudes. Any interaction that records "which slit" removes the interference, whether or not anyone reads the record.

</details>

**Exercise 1.26.** Using the shares in Example 1.25, how many dots are needed before the bright-half share differs from ½ by five standard deviations?

<details><summary>Answer</summary>

With true share `f = 0.818`, the standard deviation of the sample share is `√(f(1 − f)/N)`. Require `(f − ½)√N/√(f(1 − f)) ≥ 5`: `N ≥ 25f(1 − f)/(f − ½)² = 37`. Fringes become statistically certain after a few dozen dots, long before the eye sees them in a scatter of points.

</details>

**Exercise 1.27.** The 1 fW HeNe beam of Example 1.14 passes through a 1 m apparatus. What is the mean number of photons inside it at any instant?

<details><summary>Answer</summary>

The rate times the transit time: `3186 s⁻¹ × (1 m/c) = 1.06 × 10⁻⁵`. The apparatus is empty almost all the time, so each photon interferes with itself, exactly as the electrons do.

</details>

## Further reading

- M. Planck, *Ueber das Gesetz der Energieverteilung im Normalspectrum*, Annalen der Physik, 1901.
- Lord Rayleigh, *Remarks upon the law of complete radiation*, Philosophical Magazine, 1900.
- A. Einstein, *Über einen die Erzeugung und Verwandlung des Lichtes betreffenden heuristischen Gesichtspunkt*, Annalen der Physik, 1905.
- R. A. Millikan, *A direct photoelectric determination of Planck's "h"*, Physical Review, 1916.
- A. H. Compton, *A quantum theory of the scattering of X-rays by light elements*, Physical Review, 1923.
- L. de Broglie, *Recherches sur la théorie des quanta*, Annales de Physique, 1925.
- C. Davisson and L. H. Germer, *Diffraction of electrons by a crystal of nickel*, Physical Review, 1927.
- A. Tonomura, J. Endo, T. Matsuda, T. Kawasaki and H. Ezawa, *Demonstration of single-electron buildup of an interference pattern*, American Journal of Physics, 1989.
- M. Arndt, O. Nairz, J. Vos-Andreae, C. Keller, G. van der Zouw and A. Zeilinger, *Wave–particle duality of C60 molecules*, Nature, 1999.
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
