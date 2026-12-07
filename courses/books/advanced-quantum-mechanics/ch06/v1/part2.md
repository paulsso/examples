
## 6.2 The Born Approximation

If the potential is weak, the wave inside it is nearly the incident plane wave. Replacing `ψ⁺` by `φ_k` in the exact amplitude gives the first Born approximation (Born 1926). It turns scattering into Fourier analysis, it reproduces Rutherford's formula, and its failures teach as much as its successes.

### 6.2.1 Scattering as a Fourier Transform

The first Born amplitude is a single integral. This section derives it, evaluates it for three potentials, and shows how the angular distribution measures the size of the target.

#### The First Born Amplitude

Put `ψ⁺ ≈ e^{ik·r′}` into the exact formula of Section 6.1.2:

    f_B(k′, k) = −(m/2πħ²) ∫ e^{i(k−k′)·r′} V(r′) d³r′ = −(m/2πħ²) Ṽ(q),      q = k′ − k.

`Ṽ(q) = ∫e^{−iq·r}V(r)d³r` is the Fourier transform of the potential, evaluated at the **momentum transfer** `ħq`. Because `|k′| = |k| = k` (elastic scattering), the triangle formed by `k`, `k′` and `q` is isosceles with apex angle `θ`, and

    |q| = 2k sin(θ/2).

The amplitude depends on energy and angle only through `q`. Small angles or low energies probe small `q`, that is, long-wavelength features of the potential. Large angles at high energy probe short distances. This is the uncertainty principle at work: to resolve structure of size `d`, the beam must transfer momentum of order `ħ/d`.

For a central potential the angular part of the Fourier integral can be done once and for all. Take `q` along the polar axis of `r`, so `q·r = qr cos ϑ`:

    ∫₀^π e^{−iqr cos ϑ} sin ϑ dϑ · 2π = 4π sin(qr)/(qr),

and therefore

    f_B(q) = −(2m/ħ²q) ∫₀^∞ r V(r) sin(qr) dr.

The course function `born_amplitude(potential, q)` evaluates exactly this integral by Simpson's rule, vectorized over `q`:

```python
r = np.linspace(0.0, r_max, n_points + 1)
rv = np.nan_to_num(r * np.asarray(potential(r)), nan=0.0, posinf=0.0, neginf=0.0)
rv[0] = 0.0                                   # r V(r) r sin(qr)/(qr) -> 0 at r = 0
integrand = rv * r * np.sinc(np.outer(q, r) / np.pi)
return -2 * mass / hbar**2 * simpson(integrand, x=r, axis=-1)
```

Writing `sin(qr)/q = r sinc(qr/π)`, NumPy's normalized sinc, keeps `q = 0` finite: there `f_B(0) = −(2m/ħ²)∫r²V dr`, the volume integral of the potential.

The Born amplitude is the scattering version of the golden rule of Chapter 4. Treat the potential as a perturbation that causes transitions from the plane wave `|k⟩` into the continuum of plane waves `|k′⟩`. The golden-rule rate into the solid angle `dΩ` is `(2π/ħ)|⟨k′|V|k⟩|²` times the density of final states, and dividing it by the incident flux gives exactly `|f_B|²dΩ`. The leaky-bucket picture of Chapter 4 applies: the beam leaks probability into every direction at a rate set by one matrix element, with no feedback from the leaked waves onto the incident one.

**Example 6.7** (Born amplitudes by quadrature). Two potentials have simple transforms. For the Yukawa potential `V = g e^{−μr}/r`, the radial integral is `g∫e^{−μr}sin(qr)dr = gq/(μ² + q²)`, so `f_B = −2mg/(ħ²(μ² + q²))`. For a Gaussian `V = V₀e^{−r²/b²}`, the three-dimensional transform is `V₀π^{3/2}b³e^{−q²b²/4}`, so `f_B = −(m/2πħ²)V₀π^{3/2}b³e^{−q²b²/4}`. The program compares `born_amplitude` with both closed forms (the course's `yukawa_born_amplitude` for the first):

```text
--- Example 6.7: Born amplitudes by quadrature
f_B(q) = -(2m/hbar^2 q) int r V sin(qr) dr  (Simpson) against closed forms, hbar = m = 1:
     q      Yukawa g = -0.1, mu = 1: quad / 2|g|/(1+q^2)      Gaussian V0 = -0.5, b = 1: quad / closed
  0.0000      0.20000000  0.20000000              0.44311346  0.44311346
  1.4142      0.06666667  0.06666667              0.26876190  0.26876190
  2.0000      0.04000000  0.04000000              0.16301233  0.16301233
  4.0000      0.01176471  0.01176471              0.00811591  0.00811591
```

Agreement is to all printed digits. The two shapes differ in an instructive way. The Yukawa amplitude falls like `1/q²` at large `q`, a power law, because the potential has a `1/r` singularity at the origin: sharp features in space mean slowly decaying Fourier transforms. The smooth Gaussian has a Gaussian transform that collapses to `0.008` by `q = 4`. An attractive potential (`g`, `V₀ < 0`) gives a positive Born amplitude.

#### Momentum Transfer and the Size of the Target

A Fourier transform is wide when its function is narrow. In scattering this means that the angular width of the cross section measures the size of the target. The cleanest case is a uniform sphere: a square well `V = −V₀` for `r < R`, with `V₀ = ħ²K₀²/(2m)`. The radial integral gives

    f_B(q) = (2mV₀/ħ²) (sin qR − qR cos qR)/q³ = K₀²R³ · (sin x − x cos x)/x³,   x = qR.

At `q = 0` this is `K₀²R³/3`. The amplitude first vanishes where `tan x = x`, at `x = 4.4934`. A uniform sphere thus produces diffraction minima in its angular distribution, just as light passing a circular hole produces dark rings, and their positions give `R`.

**Example 6.8** (The form factor of a uniform sphere). The program evaluates `born_amplitude` for the square well (with the potential set to half its value exactly at `r = R`, so that Simpson's rule treats the step fairly), compares it with the closed form, and finds the first zero by Brent's method applied to the quadrature itself:

```text
--- Example 6.8: The form factor of a uniform sphere
square well K0 R = 1: f_B = K0^2 (sin qR - qR cos qR)/q^3, R = 1:
  q:          0.5000    1.0000    2.0000    3.0000
  quad:     0.325074  0.301169  0.217699  0.115226
  closed:   0.325074  0.301169  0.217699  0.115226
  f_B(0) = K0^2 R^3/3 = 0.333333; first zero of the quadrature at qR = 4.493409
  root of tan x = x: 4.493409; on a nucleus of R = 7 fm the minimum sits at q = 0.6419 fm^-1
```

Electron scattering from nuclei shows such minima. Hofstadter's experiments in the 1950s used them to measure nuclear charge radii, which grow as `1.2 A^{1/3}` fm with the mass number `A`. A gold nucleus of radius 7 fm puts the first minimum at `q = 0.64` fm⁻¹, reachable with electrons of a few hundred MeV. The number 4.4934 returns in Section 6.3.3 in a quite different role, as the depth at which an attractive well becomes transparent to slow particles.

#### Exercises

**Exercise 6.7.** Derive the Born amplitude of the Gaussian potential `V₀e^{−r²/b²}`, and evaluate `f_B(0)` for `V₀ = −0.5`, `b = 1` (`ħ = m = 1`).

<details><summary>Answer</summary>

The transform factorizes in Cartesian coordinates: `∫e^{−iq_x x − x²/b²}dx = √π b e^{−q_x²b²/4}`, and the product of three such factors is `π^{3/2}b³e^{−q²b²/4}`. Hence `f_B = −(m/2πħ²)V₀π^{3/2}b³e^{−q²b²/4} = −(√π/2)(mV₀b³/ħ²)e^{−q²b²/4}`. With `V₀ = −0.5` and `b = 1`, `f_B(0) = (√π/2)(0.5) = 0.443113`, the first entry of the Gaussian column of Example 6.7.

</details>

**Exercise 6.8.** Derive the square-well Born amplitude from the radial formula.

<details><summary>Answer</summary>

`f_B = −(2m/ħ²q)∫₀^R r(−V₀) sin(qr) dr = (2mV₀/ħ²q)∫₀^R r sin(qr) dr`. Integrating by parts, `∫₀^R r sin(qr)dr = [−r cos(qr)/q]₀^R + ∫₀^R cos(qr)dr/q = (sin qR − qR cos qR)/q²`. So `f_B = (2mV₀/ħ²)(sin qR − qR cos qR)/q³`. For small `x = qR`, `sin x − x cos x = x³/3 − x⁵/30 + ⋯`, which gives `f_B(0) = 2mV₀R³/(3ħ²) = K₀²R³/3`.

</details>

**Exercise 6.9.** Show that at zero energy the Born amplitude is `−a_B`, with `a_B = (2m/ħ²)∫₀^∞ V r² dr`. Evaluate `a_B` for the square well and for the Yukawa potential.

<details><summary>Answer</summary>

At `k = 0`, `q = 0` at every angle and `f_B = −(2m/ħ²)∫r²V dr ≡ −a_B`. Section 6.3.3 shows that the exact amplitude tends to `−a`, with `a` the scattering length, so `a_B` is the Born scattering length. For the square well `a_B = −(2mV₀/ħ²)R³/3 = −K₀²R³/3`. For the Yukawa potential `∫g e^{−μr} r dr = g/μ²`, so `a_B = 2mg/(ħ²μ²)`, which is `−0.2` for `g = −0.1`, `μ = 1`. Both are negative for attraction: in this sign convention an attractive weak potential has a negative scattering length.

</details>

### 6.2.2 Yukawa and Rutherford

The Yukawa potential is the most important example of the Born approximation. It describes a force carried by a massive particle, it models a screened Coulomb field, and as its range goes to infinity it becomes the Coulomb potential itself.

#### The Yukawa Amplitude

Yukawa proposed in 1935 that the nuclear force comes from the exchange of a massive particle, the pion. The exchange of a particle of mass `M_x` produces a potential `g e^{−μr}/r` with range `1/μ = ħ/(M_x c)`. The same form describes the potential of a nucleus surrounded by its electrons, which screen its charge beyond a distance `1/μ`. With `q² = 2k²(1 − cos θ)`, the Born cross section is

    dσ/dΩ = (2mg/ħ²)² / (μ² + 4k² sin²(θ/2))².

It is forward-peaked, more strongly the higher the energy, and its forward-to-backward ratio is `(1 + 4k²/μ²)²`.

**Example 6.9** (Yukawa: the Born angular distribution). For `g = −0.1` at `k = μ = 1` (`ħ = m = 1`), `dσ/dΩ = 4g²/(1 + q²)²`:

```text
--- Example 6.9: Yukawa: the Born angular distribution
V = g e^{-r}/r, g = -0.1, k = mu = 1: q = 2 sin(theta/2), dsigma/dOmega = 4g^2/(1 + q^2)^2
  theta =   0:  q^2 = 0.0000   dsigma/dOmega = 0.040000
  theta =  90:  q^2 = 2.0000   dsigma/dOmega = 0.004444
  theta = 180:  q^2 = 4.0000   dsigma/dOmega = 0.001600
```

The forward value is 25 times the backward value, `(1 + 4)²`. Section 6.2.3 sets these numbers against the exact ones.

#### Rutherford's Formula

Let the screening disappear, `μ → 0`, with `g = Z₁Z₂e²` (Gaussian units, `e² = αħc = 1.44` MeV fm). The amplitude becomes `f_B = −2mZ₁Z₂e²/(ħ²q²)`, and with `ħ²k² = 2mE`,

    dσ/dΩ = (2mZ₁Z₂e²)²/(ħ⁴ 16k⁴ sin⁴(θ/2)) = (Z₁Z₂e²/(4E))² / sin⁴(θ/2).

This is **Rutherford's formula** (Rutherford 1911), the formula Exercise 6.2 derived from classical hyperbolic orbits. Three different theories (classical mechanics, the first Born approximation, and the exact quantum solution of the Coulomb problem) give the same cross section. This coincidence is special to `1/r`. The exact Coulomb amplitude differs from `f_B` only by a phase that depends logarithmically on angle, and the phase drops out of `|f|²`. Planck's constant cancels too: `(Z₁Z₂e²/4E)` is a classical length. Rutherford was lucky. Had the force law been anything else, his classical analysis of 1911 would have given the wrong answer, and the nucleus would have been found more slowly. The coincidence ends when two identical particles scatter (Mott scattering), where the exchange amplitude interferes with the direct one, and the phase matters.

**Example 6.10** (Rutherford from Yukawa: 5 MeV alphas on gold). This is the experiment of Geiger and Marsden in modern numbers. The program uses `rutherford_cross_section` and checks it against `yukawa_born_amplitude` with ever smaller `μ`, using the alpha mass and `ħc = 197.33` MeV fm:

```text
--- Example 6.10: Rutherford from Yukawa: 5 MeV alphas on gold
e^2 = alpha hbar c = 1.439965 MeV fm; Z1 Z2 e^2 = 227.514 MeV fm; Z1 Z2 e^2/(4E) = 11.3757 fm
k = sqrt(2 m_alpha E)/hbar c = 0.9784 fm^-1 (lambda = 6.42 fm)
Rutherford at 90 deg: 517.6 fm^2/sr = 5.176 b/sr
  Yukawa Born, mu = 1e-03 fm^-1: 517.6275 fm^2/sr  (ratio to Rutherford 0.99999896)
  Yukawa Born, mu = 1e-04 fm^-1: 517.6280 fm^2/sr  (ratio to Rutherford 0.99999999)
  Yukawa Born, mu = 1e-06 fm^-1: 517.6280 fm^2/sr  (ratio to Rutherford 1.00000000)
head-on distance of closest approach d = Z1 Z2 e^2/E = 45.5 fm; gold radius 1.2 A^(1/3) = 7.0 fm
```

At 90° the cross section is `(11.38 fm)²/sin⁴45° = 517.6 fm²/sr = 5.176 b/sr`. The screened amplitude converges to Rutherford's as `(1 + μ²/q²)⁻²`: at 90°, `q = 1.38` fm⁻¹ and even `μ = 10⁻³` fm⁻¹ changes the cross section by only `10⁻⁶`. In a head-on collision all the kinetic energy turns into Coulomb energy at `d = Z₁Z₂e²/E = 45.5` fm, more than six times the radius of the gold nucleus. The alphas never touch the nuclear surface, which is why the pure Coulomb formula worked so well for Rutherford. (The example treats gold as fixed. With the reduced mass and centre-of-mass energy of Example 6.3, `E` becomes 4.90 MeV and the angles shift slightly; the corrections are about 2%.)

#### Screening and the Counting Rate

Rutherford's cross section diverges as `θ → 0`, and its integral over angles is infinite: the Coulomb force has infinite range, so even particles passing a kilometre away are deflected a little. In a real target the atomic electrons screen the nuclear charge beyond roughly the Thomas–Fermi radius `a_TF = 0.8853 a₀ Z^{−1/3}`, and a Yukawa potential with `μ = 1/a_TF` is a fair model. In the Born picture screening matters only where `q ≲ μ`, that is for `θ ≲ μ/k`, and integrating the screened cross section gives a finite total (Exercise 6.10):

    σ_B = 16πm²g²/(ħ⁴μ²(μ² + 4k²)).

Here the Born approximation must be checked rather than trusted. Its validity parameter is `2m|g|/(ħ²μ)`, and for a heavy nucleus this is enormous. The natural measure of the Coulomb strength is the **Sommerfeld parameter** `η = mg/(ħ²k) = Z₁Z₂e²/(ħv)`, the ratio of the distance of closest approach to the wavelength (up to a factor 2). When `η ≫ 1` the alpha is a well-localized classical particle on a hyperbolic orbit, and its small-angle deflections are classical. A particle passing at the screening radius is deflected by about `d/a_TF = 2η μ/k`, much more than the Born estimate `μ/k`. Why then is Rutherford's formula right at large angles? Because there the potential the alpha samples is pure Coulomb, for which classical mechanics, Born and the exact solution coincide. The coincidence does not extend to the screened region, so the Born total cross section of a screened heavy nucleus is not a physical prediction.

The differential cross section converts into a counting rate. A beam of `I` particles per second, crossing a foil with `n` atoms per unit volume and thickness `t`, sends `I n t (dσ/dΩ) ΔΩ` particles per second into a detector of solid angle `ΔΩ`, as long as the foil is thin enough that each particle scatters at most once through a large angle.

**Example 6.11** (Screening and a counting rate). For 5 MeV alphas on gold the program computes the Thomas–Fermi radius, the Born screening angle, the validity parameter, `η`, and the classical deflection at the screening radius. It then estimates the rate in a detector of 1 msr at 90° for a 1 nA beam of He²⁺ ions on a 1 μm gold foil (density 19.32 g/cm³):

```text
--- Example 6.11: Screening and a counting rate
Thomas-Fermi screening length 0.8853 a0 Z^(-1/3) = 10918 fm, mu = 9.159e-05 fm^-1
Born: screening acts below theta ~ mu/k = 9.36e-05 rad
validity: 2m|g|/(hbar^2 mu) = 4.76e+05;  eta = m g/(hbar^2 k) = 22.3
classical: deflection at b = a_TF is d/a_TF = 4.17e-03 rad = 0.24 deg = 2 eta mu/k x 1.0000
1 nA of alphas = 3.121e+09 /s on 1 um of gold (n t = 5.907e+22 m^-2),
  1 msr detector at 90 deg: rate = I n t (dsigma/dOmega) dOmega = 95 counts/s
```

The validity parameter is half a million, so the Born approximation says nothing reliable about the screened region. Classically, screening acts below about a quarter of a degree, 45 times the Born estimate (`2η = 44.6`). Either way it acts only at angles hidden inside the unscattered beam. The detector at 90° counts about 95 alphas per second. Geiger and Marsden, with a radioactive source and a zinc-sulphide screen watched through a microscope, counted a few per minute.

#### Exercises

**Exercise 6.10.** Integrate the Yukawa Born cross section over angles to obtain `σ_B`. Evaluate it for `g = −0.1` and `μ = k = 1` (`ħ = m = 1`).

<details><summary>Answer</summary>

Use `q² = 2k²(1 − cos θ)`. Then `d(q²) = −2k² d(cos θ)`, so `dΩ = 2π d(cos θ)` becomes `(π/k²)d(q²)`, with `q²` running from 0 to `4k²`. Hence

    σ_B = (π/k²)(2mg/ħ²)² ∫₀^{4k²} dq²/(μ² + q²)² = (π/k²)(2mg/ħ²)² [1/μ² − 1/(μ² + 4k²)] = 16πm²g²/(ħ⁴μ²(μ² + 4k²)).

For `g = −0.1`, `μ = k = 1`: `σ_B = 16π × 0.01/5 = 0.10053`. Gauss–Legendre quadrature of `|f_B|²` with `integrated_cross_section` gives the same value (Example 6.18). As `μ → 0` the result diverges like `1/μ²`, the infinite Coulomb cross section. The formula is a good approximation only where Born is, `2m|g|/(ħ²μ) ≪ 1`; for screened heavy nuclei it is not (Example 6.11).

</details>

**Exercise 6.11.** Geiger and Marsden compared counting rates at different angles. By what factor does Rutherford's formula predict the rate at 15° to exceed the rate at 150°, for equal detector solid angles?

<details><summary>Answer</summary>

The ratio is `sin⁴(75°)/sin⁴(7.5°) = 2999`. The steep `sin⁻⁴(θ/2)` dependence, spanning more than three orders of magnitude, was the decisive test: a diffuse positive charge (Thomson's model) could never send one alpha in a few thousand back past 90°.

</details>

**Exercise 6.12.** Find the head-on distance of closest approach for 7.7 MeV alphas (the energy of the polonium-214 alphas used in the early experiments) on gold and on aluminium (`Z = 13`). Compare with the sum of the nuclear radii, `1.2(A₁^{1/3} + A₂^{1/3})` fm. What would you expect to see?

<details><summary>Answer</summary>

`d = Z₁Z₂e²/E`. Gold: `158 × 1.44/7.7 = 29.5` fm, still far outside the 7 fm nucleus plus the 1.9 fm alpha, so the scattering is pure Rutherford. Aluminium: `26 × 1.44/7.7 = 4.86` fm, less than `1.2(27^{1/3} + 4^{1/3}) = 5.50` fm. Backward-scattered alphas touch the aluminium nucleus, and the strong force makes the large-angle cross section deviate from Rutherford's. Such deviations from light nuclei gave the first estimates of nuclear sizes.

</details>

### 6.2.3 When Born Works

The Born approximation replaces the wave inside the potential by the undistorted plane wave. It works when that replacement is nearly right, and the condition can be made quantitative.

#### The Validity Condition

The scattered wave inside the potential must be small compared with the incident wave. The scattered wave at the centre, to first order, is

    ψ_sc(0) = ∫G₀⁺(0, r′)V(r′)e^{ik·r′}d³r′ = −(m/2πħ²)∫(e^{ikr′}/r′)V(r′)e^{ik·r′}d³r′.

At low energy (`kR ≪ 1`) both exponentials are close to 1, and the angular integral leaves `|ψ_sc(0)| ≈ (2m/ħ²)|∫₀^∞ rV(r) dr|`. The condition `|ψ_sc(0)| ≪ 1` is therefore

    (2m/ħ²) |∫₀^∞ r V(r) dr| ≪ 1,

which for the Yukawa potential reads `2m|g|/(ħ²μ) ≪ 1`. The quantity on the left compares the depth of the potential with the kinetic energy a particle confined to its range would have, `ħ²μ²/(2m)`. Born works when the potential is too shallow to bend a wave much over its own range. At high energy the condition relaxes. The two exponentials oscillate against each other and cancel most of the integral; for the Yukawa potential the condition becomes `(m|g|/ħ²k) ln(2k/μ) ≪ 1` (Sakurai and Napolitano 2020). A fast particle crosses the potential before it has time to be disturbed much. For the Coulomb limit this parameter is the Sommerfeld `η` of Section 6.2.2, apart from the logarithm.

**Example 6.12** (Born against the exact Yukawa cross section). The program computes the exact cross section from phase shifts, with `radial_phase_shifts` for `l ≤ 25` and `partial_wave_amplitude` (Sub chapter 6.3 explains both), and compares it with the Born cross section at `k = μ = 1`:

```text
--- Example 6.12: Born against the exact Yukawa cross section
Yukawa V = g e^{-r}/r (hbar = m = mu = 1), k = 1, l <= 25:
     g     theta   dsigma/dOmega exact   Born     ratio  |  2m|g|/(hbar^2 mu)
   -0.1      0      0.041556          0.040000   1.039  |  0.2
   -0.1     90      0.004827          0.004444   1.086
   -0.1    180      0.001783          0.001600   1.114
   -1.0      0      3.889862          4.000000   0.972  |  2.0
   -1.0     90      0.671810          0.444444   1.512
   -1.0    180      0.405995          0.160000   2.537
```

At `g = −0.1`, with the validity parameter 0.2, Born is within 15% at every angle. Its errors are positive: the attractive potential pulls the wave in and makes it stronger inside the potential than the plane wave Born assumes. At `g = −1` the parameter is 2, and while Born gets the forward direction to 3%, it misses the backward cross section by a factor of 2.5. Backward scattering needs a large momentum transfer, which the Yukawa transform supplies only weakly (`f_B ∝ 1/q²`). The exact amplitude reaches large angles by scattering twice through moderate angles, the second Born term, and that route dominates.

#### A Bound State the Born Approximation Cannot See

An attractive potential binds a particle once it is deep and wide enough. In three dimensions, unlike one, a minimum strength is needed (the s-wave problem is the odd-parity half of a one-dimensional well, which binds only above a threshold, the quantum mechanics book, §4.2.2). For the Yukawa potential the threshold is `2m|g|/(ħ²μ) = 1.6798`. The validity condition of Born is the same number, measured against 1. So Born's domain of validity and the domain without bound states are essentially the same, and any potential that binds is beyond Born's reach. Example 6.6 showed the mechanism: a bound state is a solution of `ψ = G₀Vψ`, which makes the Born series diverge near threshold.

**Example 6.13** (A bound state the Born approximation cannot see). The program finds the critical strength by integrating the zero-energy radial equation `u″ = 2Vu` and requiring `u′ → 0` at large `r`: a bound state at zero energy has a flat tail. It then computes the bound state of `g = −1` by finite differences, the scattering length from the zero-energy solution (outside the potential `u = c(r − a)`, Section 6.3.3), and the same length from the phase shift at `k = 0.001`:

```text
--- Example 6.13: A bound state the Born approximation cannot see
zero-energy bound state of g e^(-mu r)/r appears at 2m|g|/(hbar^2 mu) = 1.67981
g = -1: lowest l = 0 level, finite differences on (0, 80): n = 4000: -0.0102708, n = 8000: -0.0102820, n = 16000: -0.0102849
  Richardson: E_b = -0.010286, kappa = sqrt(-2E) = 0.1434
scattering length a = r - u/u' at zero energy: g = -1: 7.9114, g = -0.1: -0.2226
  Born a_B = 2m g/(hbar^2 mu^2): -2.0 and -0.2;  -tan(delta_0)/k at k = 0.001: 7.9114
  1/a = 0.1264 against kappa = 0.1434
```

At `g = −1` the potential holds one shallow bound state with `E_b = −0.0103` and a large positive scattering length, `a = 7.91` in units of the range. Born predicts `−2.0`: the wrong sign and the wrong size. At `g = −0.1`, with no bound state nearby, Born's `−0.2` is within 10% of the exact `−0.2226`. The finite-difference levels converge at second order (differences 1.1 × 10⁻⁵ then 2.9 × 10⁻⁶), so one Richardson step gives `E_b` to six digits. The relation between `1/a = 0.126` and `κ = 0.143` is the subject of Section 6.3.3.

#### Exercises

**Exercise 6.13.** Derive the low-energy validity condition for the Yukawa potential from `(2m/ħ²)|∫rV dr| ≪ 1`, and express it as a statement about the depth of the potential at its range compared with the confinement energy `ħ²μ²/(2m)`.

<details><summary>Answer</summary>

`∫₀^∞ r g e^{−μr}/r dr = g/μ`, so the condition is `2m|g|/(ħ²μ) ≪ 1`. The potential at `r = 1/μ` is `|g|μ/e`. Its ratio to `ħ²μ²/(2m)` is `2m|g|/(eħ²μ)`, the same parameter up to the factor `e`. Born holds when the potential is much weaker than the kinetic energy of a particle squeezed into the potential's range. For the parameter values 0.2 and 2 of Example 6.12, the first is safely small and the second exceeds the binding threshold 1.68.

</details>

**Exercise 6.14.** The high-energy argument says that Born improves as `k` grows at fixed coupling. Test it for `g = −1` at `k = 5`. (Use `radial_phase_shifts` with `l ≤ 40`.)

<details><summary>Answer</summary>

The program finds exact/Born ratios of 0.997 at 0° and 1.092 at 180°, against 0.972 and 2.537 at `k = 1`. The same potential that defeated Born at `k = 1` is described within 10% at every angle at `k = 5`. The relevant parameter is now about `(m|g|/ħ²k) ln(2k/μ)`, roughly 0.5 here and falling as `k` grows.

</details>
