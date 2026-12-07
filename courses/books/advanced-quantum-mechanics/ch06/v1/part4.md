
## 6.4 The Hard Sphere and the Classical Limit

The impenetrable sphere is the simplest target there is, and its phase shifts are known in closed form at every energy. Classically its cross section is `πa²` at all energies. Quantum mechanics gives `4πa²` at low energy and `2πa²` at high energy, and the second result is the chapter's lesson about the classical limit.

### 6.4.1 Low Energy: Four Times the Geometric Area

A slow particle has a wavelength much longer than the sphere. It cannot resolve the sphere's shape, and it scatters only in the s wave.

#### Hard-Sphere Phase Shifts

The wave function must vanish on the surface, `R_l(a) = 0`. With `R_l ∝ cos δ_l j_l(kr) − sin δ_l y_l(kr)` outside, this gives

    tan δ_l = j_l(ka)/y_l(ka),

the course function `hard_sphere_phase_shifts(ka, l_max)`. For `l = 0`, `j₀ = sin x/x` and `y₀ = −cos x/x`, so `tan δ₀ = −tan(ka)` and `δ₀ = −ka` exactly, at every energy: the s wave is simply pushed out by the radius of the sphere, `sin(kr) → sin(k(r − a))`. For `ka ≪ 1` the small-argument forms of `j_l` and `y_l` give `tan δ_l ≈ −(ka)^{2l+1}/[(2l+1)!!(2l−1)!!]` (Exercise 6.24), the threshold law of Section 6.3.3 with the scattering length `a` equal to the radius. All the phase shifts are negative, as for any repulsion.

**Example 6.24** (Hard-sphere phase shifts). At `ka = 1` the program compares the exact phase shifts with the small-`ka` law:

```text
--- Example 6.24: Hard-sphere phase shifts
tan delta_l = j_l(ka)/y_l(ka) at ka = 1, and the small-ka law -(ka)^(2l+1)/((2l+1)!!(2l-1)!!)
  l = 0:  delta_l = -1.000000e+00   leading term -1.000000e+00
  l = 1:  delta_l = -2.146018e-01   leading term -3.333333e-01
  l = 2:  delta_l = -1.720628e-02   leading term -2.222222e-02
  l = 3:  delta_l = -5.411530e-04   leading term -6.349206e-04
  l = 4:  delta_l = -8.955111e-06   leading term -1.007811e-05
```

`δ₀ = −1` exactly. At `ka = 1` the leading term overestimates the others by 12–55%, yet the steep fall with `l`, a factor of 5 to 60 per step, is already there: even when the wavelength equals the circumference, the sphere is seen almost entirely by `l ≤ 2`.

#### Why 4πa²

With only the s wave, `σ = (4π/k²)sin²(ka) → 4πa²` as `k → 0`. The angular distribution is isotropic, `|f|² → a²`, four times the classical `a²/4` in every direction. The quantum cross section is the full surface area of the sphere, not its silhouette.

There are two ways to see why. In the archery picture of Section 6.3.1, the s wave occupies the bull's-eye of area `π/k²`, which for `ka ≪ 1` is vastly larger than the sphere. The sphere cannot block the bull's-eye; it can only shift its phase by `−ka`. The scattered amplitude is `(S₀ − 1)/(2ik) ≈ −a` in every direction, so `|f|² = a²` per steradian and `4πa²` in all. In the language of waves, a long wave diffracts around the sphere so completely that there is no shadow and no geometrical reflection, only an isotropic outgoing wave whose strength is fixed by the one length available, `a`. Sound behaves the same way: a pebble scatters a deep note uniformly in all directions, with no acoustic shadow.

**Example 6.25** (Four times the geometric cross section). The program evaluates `|f|²` at three angles and the total cross section at `ka = 0.1` and `ka = 1`:

```text
--- Example 6.25: Four times the geometric cross section
hard sphere at ka = 0.1 and 1: |f|^2/a^2 at 0, 90, 180 degrees (classical a^2/4 = 0.25)
  ka = 0.1:  1.0165  0.9967  0.9770   sigma/(pi a^2) = 3.986816
  ka =   1:  2.0810  0.6698  0.3365   sigma/(pi a^2) = 3.382438
```

At `ka = 0.1` the distribution is isotropic to 4%, the small tilt coming from s–p interference, and `|f(90°)|² = sin²(ka)/(ka)² = 0.9967a²`. At `ka = 1` the p and d waves have arrived, the distribution leans forward by a factor of 6 between 0° and 180°, and the cross section has begun to fall.

#### Exercises

**Exercise 6.24.** Derive `δ₀ = −ka` and the small-`ka` law `tan δ_l ≈ −(ka)^{2l+1}/[(2l+1)!!(2l−1)!!]`. Evaluate `δ₀`, `δ₁` and `σ/(πa²)` at `ka = 0.1`.

<details><summary>Answer</summary>

`tan δ₀ = j₀/y₀ = −tan x`, so `δ₀ = −x = −ka`. For small `x`, `j_l ≈ x^l/(2l+1)!!` and `y_l ≈ −(2l−1)!!/x^{l+1}`, whose ratio is the stated law; for `l = 1` it is `−(ka)³/3`. At `ka = 0.1`: `δ₀ = −0.1`; `δ₁ = −3.3135 × 10⁻⁴` from the exact `j₁ = sin x/x² − cos x/x` and `y₁ = −cos x/x² − sin x/x`, against `−3.3333 × 10⁻⁴` from the leading term; and `σ/(πa²) = [4 sin²(0.1) + 12 sin²δ₁]/0.01 = 3.98682`. The p wave contributes `1.3 × 10⁻⁴` of this.

</details>

**Exercise 6.25.** A soft sphere is a repulsive square barrier `V = +ħ²κ₀²/(2m)` for `r < R`. Show that its scattering length is `a = R[1 − tanh(κ₀R)/(κ₀R)]`, evaluate it for `κ₀R = 1, 3, 10`, and check against `radial_phase_shifts`.

<details><summary>Answer</summary>

At zero energy the inside solution is `sinh(κ₀r)` and the outside `c(r − a)`. Matching `u′/u` at `R`: `κ₀ coth(κ₀R) = 1/(R − a)`, so `a = R − tanh(κ₀R)/κ₀`. The same result follows from the attractive formula by `K₀ → iκ₀`, since `tan(ix)/(ix) = tanh x/x`. The values are `0.2384R`, `0.6683R` and `0.9000R`, and Numerov at `kR = 0.001` reproduces all three. As `κ₀ → ∞` the barrier becomes the hard sphere and `a → R`; a finite barrier lets the wave leak in and acts smaller than its size.

</details>

### 6.4.2 High Energy: Shadow and Diffraction

When `ka ≫ 1` the wavelength is short, about `ka` partial waves contribute, and one might expect classical mechanics with its `πa²`. The exact answer approaches `2πa²` instead.

#### The Approach to 2πa²

For `l < ka` the phase shifts of a hard sphere are large and vary rapidly with `l`, so `sin²δ_l` averages to ½. The partial waves `l < ka` cover the sphere's disk, and

    σ ≈ (4π/k²) Σ_{l<ka} (2l+1) · ½ = (2π/k²)(ka)² = 2πa².

The same estimate with `sin²δ_l → 1` would give the unitarity limit `4πa²`; the averaging halves it.

**Example 6.26** (From 4πa² to 2πa²). The program sums `partial_wave_cross_section` over `l ≤ ka + 3(ka)^{1/3} + 15` from `ka = 0.01` to 1000. The last column multiplies the excess over `2πa²` by `(ka)^{2/3}`:

```text
--- Example 6.26: From 4 pi a^2 to 2 pi a^2
hard sphere: sigma/(pi a^2) = (4/(ka)^2) sum (2l+1) sin^2 delta_l, l <= ka + 3(ka)^(1/3) + 15
      ka      sigma/(pi a^2)   (sigma/(2 pi a^2) - 1)(ka)^(2/3)
     0.01    3.999867         0.0464
      0.1    3.986816         0.2140
        1    3.382438         0.6912
       10    2.397229         0.9219
      100    2.090949         0.9797
     1000    2.019852         0.9926
```

At `ka = 0.01` the cross section is `4πa²(1 − (ka)²/3)` to eight digits. It falls through `3.38πa²` at `ka = 1` and reaches `2.02πa²` at `ka = 1000`. The last column settles near 1: the excess falls like `(ka)^{−2/3}`. It comes from the edge of the sphere, where grazing rays creep around the surface: a strip about `(ka)^{1/3}` partial waves wide, `a(ka)^{−2/3}` in impact parameter, whose area `2πa · a(ka)^{−2/3}` sets the excess (Nussenzveig 1992). The same `(ka)^{1/3}` is why the sums keep `3(ka)^{1/3}` extra waves. The program also checks that 40 more partial waves change `σ` at `ka = 1000` by less than `10⁻¹²`.

#### The Forward Peak

Where does the extra `πa²` go? A detailed look at `|f(θ)|²` at `ka ≫ 1` shows two parts. Over most angles the distribution is close to the classical `a²/4`, which integrates to `πa²`. Superimposed on it, in the forward direction, is a sharp peak of height about `(ka)²a²/4` and angular width about `1/(ka)`. Its integral is another `πa²`.

The peak is the shadow. Behind the sphere the incident wave is absent, and in the language of the scattering state this absence is produced by a scattered wave equal and opposite to the incident wave over the sphere's cross section. By Babinet's principle of optics, a wave cancelling the beam over a disk of radius `a` diffracts exactly as a wave passing through a hole of radius `a`: an Airy pattern, `|f|² = (ka²)²[J₁(kaθ)/(kaθ)]²`, with its first dark ring at `kaθ = 3.8317`, the first zero of `J₁`. The scattered wave that builds the shadow carries flux `πa²`, the area it cancels. Any obstacle, absorbing or reflecting, that removes the beam over an area `A` must also diffract `A`, and so has total cross section `2A` at short wavelength. Optics knows this as the **extinction paradox**.

**Example 6.27** (The forward diffraction peak). At `ka = 30` and `100` the program computes the forward amplitude, checks the optical theorem `Im f(0) = kσ/(4π)`, and locates the first minimum of `|f|²` by a scan and Brent's method:

```text
--- Example 6.27: The forward diffraction peak
hard sphere, a = 1: forward amplitude and the first minimum of |f|^2
     ka     Re f(0)     Im f(0)    (ka/2)(sigma/2 pi a^2)   |f(0)|^2/(ka)^2   first min ka*theta
     30    -2.7804    16.4911         16.4911              0.3108           3.6556
    100    -4.0712    52.2737         52.2737              0.2749           3.7476
  black disk (Fraunhofer): |f(0)|^2 = (ka)^2/4 a^2, first zero at ka*theta = j_1,1 = 3.8317
```

The forward amplitude is nearly imaginary, as a shadow-forming amplitude must be, and its imaginary part is the optical theorem's `kσ/(4π)` exactly. The peak height and the first minimum approach the black-disk values as `ka` grows: `|f(0)|²/(ka)²` falls from 0.311 to 0.275 towards 0.25, and the first minimum moves from 3.66 to 3.75 towards 3.83. The peak narrows like `1/(ka)`, but its integral stays `πa²`.

#### What a Detector Counts

So the classical limit is subtle. The quantum cross section never approaches `πa²`, however short the wavelength; the diffraction peak narrows but never disappears. What does approach the classical answer is the cross section a real detector measures. A detector cannot separate particles deflected by less than its angular resolution from the unscattered beam, so it counts only `θ > θ_d`. Once `θ_d` covers the diffraction peak, `kaθ_d ≫ 1`, the count is `πa²`, and classical mechanics is recovered. The classical limit is a statement about what is measured, not about the wave function. The same idea returns in the semiclassical methods of Chapter 7 and in the stationary-phase reading of path integrals in Chapter 8.

**Example 6.28** (What a detector counts). At `ka = 100` the program integrates `|f|²` over `θ > θ_d` with 600-point Gauss–Legendre quadrature, and compares with a black-disk model: the Airy pattern outside the cone, `πa²[J₀(x)² + J₁(x)²]` with `x = kaθ_d`, plus the isotropic classical reflection outside it:

```text
--- Example 6.28: What a detector counts
ka = 100: cross section outside a forward cone theta < theta_d, in units of pi a^2
   ka*theta_d    counted     black disk + reflection: 1 + J0^2 + J1^2 - (1 - cos theta_d)/2
         2        1.4265       1.3826
         5        1.1762       1.1382
        10        1.0923       1.0599
        20        1.0411       1.0224
```

The counted cross section falls toward `πa²` as the excluded cone widens, tracking the model to within 0.05. The remaining difference is the penumbra excess of Example 6.26, `2πa² × 0.98/(ka)^{2/3} ≈ 0.09πa²` in total at `ka = 100`, part of which lies outside the cone. For 1 MeV neutrons on a nucleus of radius 7 fm, `ka ≈ 1.5` and the peak is broad, so no detector sees `πa²`. For light on a raindrop, `ka ≈ 10⁴`, and the peak is far narrower than any detector's opening; that is why extinction measurements must use tiny apertures to see the factor of 2.

#### Exercises

**Exercise 6.26.** How wide is the forward diffraction peak, to its first minimum, at `ka = 100` and `ka = 1000`?

<details><summary>Answer</summary>

`θ₁ ≈ 3.8317/(ka)`: 0.0383 rad = 2.20° at `ka = 100`, and 0.220° at `ka = 1000`. The exact minimum at `ka = 100` lies 2% inside this (Example 6.27). A detector with a 1° opening would count `πa²` well at `ka = 1000` but not at `ka = 100`.

</details>

**Exercise 6.27.** Show that the Airy pattern `|f|² = (ka²)²[J₁(kaθ)/(kaθ)]²` integrates to `πa²` over small angles, using `∫₀^X J₁(x)²/x dx = ½[1 − J₀(X)² − J₁(X)²]`.

<details><summary>Answer</summary>

For small angles `dΩ ≈ 2πθ dθ = 2πx dx/(ka)²` with `x = kaθ`. Then `σ_diff = (ka²)²(2π/(ka)²)∫₀^∞ J₁(x)²/x dx = 2πa² · ½ = πa²`. The program checks the integral formula at `X = 50` (both sides 0.493688) and its limit ½. The same formula, `1 − J₀² − J₁²` being the fraction of the peak inside the cone, is the black-disk model of Example 6.28.

</details>

## Further reading

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley, 1977.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- J. R. Taylor, *Scattering Theory: The Quantum Theory of Nonrelativistic Collisions*, Wiley, 1972.
- R. G. Newton, *Scattering Theory of Waves and Particles*, 2nd ed., Springer, 1982.
- H. M. Nussenzveig, *Diffraction Effects in Semiclassical Scattering*, Cambridge University Press, 1992.
- E. Rutherford, *The scattering of α and β particles by matter and the structure of the atom*, Philosophical Magazine, 1911.
- M. Born, *Quantenmechanik der Stoßvorgänge*, Zeitschrift für Physik, 1926.
- B. A. Lippmann and J. Schwinger, *Variational principles for scattering processes. I*, Physical Review, 1950.
- H. A. Bethe, *Theory of the effective range in nuclear scattering*, Physical Review, 1949.
