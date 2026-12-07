
## 10.4 Dimensional Transmutation and the Limits of Perturbation Theory

The running coupling has one more consequence, and it may be the most important. A theory with no mass parameter acquires a mass scale. This sub chapter defines that scale, `Λ_QCD`, sets QCD beside QED, whose coupling runs the other way, and ends where perturbation theory itself ends.

### 10.4.1 Λ_QCD

Classical QCD with massless quarks has no scale at all. Its only parameter, `g`, is dimensionless, so the classical theory looks the same at every magnification. The quantum theory does have a scale, and every hadron mass is a multiple of it.

#### A Scale from Nothing

Section 10.2.1 introduced `Λ` as a constant of integration of the one-loop flow:

    Λ = μ exp(−2π/(β₀α_s(μ))) = μ exp(−8π²/(β₀g²(μ))).

By Exercise 10.7 it has the same value whichever `μ` is used to compute it. It is an *RG invariant*. The renormalization group therefore trades the dimensionless pair `(g(μ), μ)`, in which `μ` is arbitrary, for one dimensionful number. Coleman named this exchange *dimensional transmutation*. The classical theory is a map without a scale bar: its coupling is a pure number, and nothing in it says how large anything is. The quantum theory draws the bar. Because `g` runs, the statement "the coupling is 0.118" is incomplete until it says at which `μ`. The pairs (0.118, 91.19 GeV) and (0.173, 10 GeV) describe the same theory, and the one number they share is `Λ`.

The proton's mass is almost entirely of this origin. The up and down quarks weigh a few MeV, about 1 % of the proton's 938 MeV. The rest is the energy of confined quarks and gluons, and in the limit of massless quarks it would be a pure number times `Λ`. Computing that number is a non-perturbative problem, one for the lattice of [Chapter 12](12-lattice-field-theory.md).

**Example 10.19** (Λ⁽⁵⁾ at one loop from four starting scales). The program runs the one-loop coupling to four scales between 10 and 150 GeV and evaluates `qfd.lambda_qcd_one_loop` at each:

```text
--- Example 10.19: Lambda^(5) at one loop from four starting scales
  Q (GeV)    alpha_s(Q), 1 loop   Lambda^(5) = Q exp(-2pi/(beta0 alpha_s)) (MeV)
   10.0000   0.173084             87.8271
   30.0000   0.140488             87.8271
   91.1876   0.118000             87.8271
  150.0000   0.110109             87.8271
M_Z exp(-6 pi/(23 x 0.118)) = 87.8271 MeV;  Lambda/M_Z = 9.6315e-04
```

The coupling changes by more than 50 % across the table, while `Λ⁽⁵⁾` is the same to all six printed digits, and the program checks it to `10⁻¹²` GeV. The superscript records the number of flavours of the effective theory in which it is defined. The scale is about a thousandth of the Z mass, 87.8 MeV. The exponent `2π/(β₀α_s) = 6.95` explains the hierarchy: a coupling of 0.118 at the Z mass implies a strong-interaction scale a factor `e^{6.95} ≈ 1000` lower.

#### Invisible to Perturbation Theory

The formula `Λ = μ e^{−8π²/(β₀g²)}` has a remarkable property. As a function of `g²` near zero, every derivative vanishes, so its Taylor series about `g = 0` is identically zero. No finite order of perturbation theory, which is an expansion in powers of `g²`, can produce it. Every perturbative amplitude is a power series in `g²` multiplied by logarithms of `Q/μ`. Only after the logarithms are resummed by the RG does `Λ` appear. The scale is a property of the whole series, and no single term shows it.

**Example 10.20** (Λ is invisible at every order). The program tabulates `Λ/μ` for five values of `α_s` with `β₀ = 23/3`, and divides it by `α_s⁵`. A perturbative contribution of order `α_s⁵` would give a constant in the last column:

```text
--- Example 10.20: Lambda is invisible at every order
  alpha_s    Lambda/mu = exp(-2pi/(beta0 alpha_s))   divided by alpha_s^5
  0.300      6.5101e-02                           2.6790e+01
  0.200      1.6610e-02                           5.1907e+01
  0.118      9.6315e-04                           4.2100e+01
  0.050      7.6123e-08                           2.4359e-01
  0.020      1.5988e-18                           4.9962e-10
```

At large couplings the ratio first rises: over a narrow range an exponential can pass for a power. Below `α_s = 0.2` the exponential takes over. By `α_s = 0.02` the ratio has fallen to `5 × 10⁻¹⁰`, and it tends to zero for every power, not only the fifth. The same structure appears in the instanton effects of Chapter 11, which carry a factor `e^{−8π²/g²}`. Both are effects that perturbation theory cannot see, however far it is carried.

#### One Scale, Many Definitions

`Λ` is a parameter, not an observable. Its value depends on the scheme (Exercise 10.12), on the number of active flavours, and on the loop order of the relation that defines it. At two loops the module uses the exact relation of [§10.2.2](10-asymptotic-freedom.md#1022-two-loops-and-beyond) with a particular choice of constant,

    ln(Q²/Λ²) = 1/(β₀a) + (β₁/β₀²) ln(β₀²a/(β₀ + β₁a)),

whose expansion at large `Q` is the standard `a = 1/(β₀L) − β₁ ln L/(β₀³L²)` with `L = ln(Q²/Λ²)` (Bardeen, Buras, Duke and Muta 1978).

**Example 10.21** (Two-loop Λ and the Λs of fewer flavours). The program evaluates `qfd.lambda_qcd_two_loop` at the Z mass, checks it by hand and for invariance under two-loop running, and finds the one-loop `Λ⁽⁴⁾` and `Λ⁽³⁾` of the effective theories below `m_b` and `m_c`:

```text
--- Example 10.21: Two-loop Lambda and the Lambdas of fewer flavours
two loops: ln(M_Z^2/Lambda^2) = 12.129239 (one loop: 13.890609)
Lambda^(5): one loop 87.8 MeV, two loops 211.9 MeV, ratio 2.413
two-loop Lambda^(5) from Q = 10, 30, 150 GeV: 211.8874, 211.8874, 211.8874 MeV
one loop: Lambda^(4) = 119.6 MeV, Lambda^(3) = 142.5 MeV
```

The one-loop and two-loop `Λ⁽⁵⁾` differ by a factor of 2.4, yet each is exactly invariant under its own running. They are not two estimates of one quantity with a large error. They are two definitions, like a temperature quoted in kelvin and in degrees Fahrenheit. The second-order term moves `ln(M_Z²/Λ²)` by 1.76, and the exponential turns that into a factor of 2.4. Removing flavours raises `Λ`, from 87.8 to 119.6 to 142.5 MeV, because the effective theory with fewer quarks has a larger `β₀` and so reaches strong coupling sooner.

#### Exercises

**Exercise 10.17.** Show that `μ e^{−8π²/(β₀g²)}` and `μ e^{−2π/(β₀α_s)}` are the same, and that the first has a vanishing Taylor series in `g²` at `g = 0`.

<details><summary>Answer</summary>

`8π²/g² = 8π²/(4πα_s) = 2π/α_s`. With `x = g²`, `f(x) = e^{−c/x}`, every derivative is `e^{−c/x}` times a polynomial in `1/x`, which tends to zero as `x → 0⁺`. So every Taylor coefficient vanishes.

</details>

**Exercise 10.18.** By what factor does the one-loop `Λ⁽⁵⁾` change if `α_s(M_Z)` is 0.119 instead of 0.118?

<details><summary>Answer</summary>

`Λ′/Λ = exp((2π/β₀)(1/0.118 − 1/0.119)) = exp(0.8196 × 0.0712) = 1.0601`. A 0.85 % change in the coupling moves `Λ⁽⁵⁾` by 6 %. Through the thresholds, at fixed quark masses, `Λ⁽³⁾ ∝ (Λ⁽⁵⁾)^{23/27}` (Exercise 10.13 twice), so the scale of light hadron masses moves by 5 %. The exponential relation magnifies small changes in `α_s` into large changes in `Λ`.

</details>

### 10.4.2 QED Runs the Other Way

QED's β function is the quark part of QCD's without the gluon part. Setting the two theories side by side shows the meaning of the sign of `β₀` more clearly than any formula.

#### Only Screening

Photons carry no electric charge, so the only loops that renormalize `α` are those of charged fermions, and they screen:

    μ dα/dμ = (2α²/3π) Σ_f N_c Q_f²,

the result of the quantum field theory book, §11.3.3. In this chapter's language, QED has `β₀ = −(4/3) Σ_f N_c Q_f²`, negative. On a plot of inverse coupling against `ln Q`, QCD's `1/α_s` rises with slope `β₀/2π` and QED's `1/α` falls.

**Example 10.22** (QED and QCD run in opposite directions). The program differentiates `qfd.qed_inverse_alpha_leptonic`, which keeps only the three charged leptons, and the five-flavour `1/α_s` at the Z mass:

```text
--- Example 10.22: QED and QCD run in opposite directions
d(1/alpha)/d ln Q at M_Z: QED (3 leptons) -0.636620, QCD (5 flavours) +1.220188
```

The QED slope is `−(2/3π) × 3 = −2/π` and the QCD slope `+23/6π`. The magnitudes are of the same order and the signs opposite. Screening makes the coupling grow at short distances, antiscreening makes it shrink. In the dielectric picture of [§10.1.2](10-asymptotic-freedom.md#1012-where-the-sign-comes-from), the QED vacuum is an ordinary dielectric that hides part of the charge from distant observers. The QCD vacuum is paramagnetic, so it hides part of the colour charge from *close* observers and shows its full strength only far away.

#### From 137 to 132

A charge seen from far away has `1/α = 137.036`, the value of atomic physics. Closer in, the screening cloud is penetrated and the charge looks larger.

**Example 10.23** (1/α from 137 to 132 with the leptons). The program evaluates `1/α(Q)` at each lepton mass, at 10 GeV and at `M_Z`, checking each against the hand formula with the lepton masses:

```text
--- Example 10.23: 1/alpha from 137 to 132 with the leptons
  Q (GeV)     1/alpha, leptons only, one loop
  5.1100e-04  137.036
  1.0566e-01  135.905
  1.7768e+00  134.707
  1.0000e+01  133.607
  9.1188e+01  132.200
measured 1/alpha(M_Z) = 128.9 lies 3.3 lower
```

The electron alone lowers `1/α` by 1.13 between its own mass and the muon's. With all three leptons, `1/α` reaches 132.200 at the Z, the leading-log value of the quantum field theory book, §11.3.3. The measured 128.9 lies 3.3 lower. About 0.5 of that is the non-logarithmic part of the lepton loops, which the leading log leaves out (the full one-loop lepton value is 132.73). The rest is hadronic vacuum polarization, the quark loops. It cannot be computed in perturbation theory, because the quark loops run through the strongly coupled region below 1–2 GeV, where Section 10.4.3 shows perturbation theory failing. It is taken from data through a dispersion relation. The two halves of this chapter meet here: QCD's strong coupling at low energy is what prevents a clean perturbative prediction of QED's running.

#### Exercises

**Exercise 10.19.** Locate the one-loop Landau pole of QED with the three charged leptons only.

<details><summary>Answer</summary>

`1/α(μ) = 1/α − (2/3π) Σ_ℓ ln(μ/m_ℓ) = 0` gives `ln μ = [3π/(2α) + ln(m_e m_μ m_τ)]/3`, so `μ ≈ 10^{92.14}` GeV, far beyond the Planck scale of `10^{19}` GeV. QED's pole is a matter of principle, not of practice. With the electron alone and at leading log, the quantum field theory book (§11.3.1) puts the corresponding pole at `10^{277}` GeV. More charged particles screen more and bring the pole down, but never into a physically relevant range.

</details>

**Exercise 10.20.** Add the five quarks below the top to the leptons, with `N_c = 3` and charges `2/3` and `−1/3`. What is the slope of `1/α` against `ln Q` above the bottom mass?

<details><summary>Answer</summary>

`Σ_f N_c Q_f² = 3 + 3(4/9 + 1/9 + 1/9 + 4/9 + 1/9) = 3 + 11/3 = 20/3`, so the slope is `−(2/3π)(20/3) = −40/9π = −1.4147`, more than twice the leptons' `−2/π`. Quarks screen electric charge more strongly than leptons, because each comes in three colours.

</details>

### 10.4.3 Where Perturbation Theory Ends

Running down, the coupling grows, and eventually the perturbative description fails. This section locates the failure in three ways: the pole of the one-loop formula, the disagreement between loop orders, and the dependence of the pole on the truncation.

#### The Infrared Landau Pole

With three flavours below the charm mass, the one-loop coupling is `α_s(Q) = 4π/(9 ln(Q²/Λ⁽³⁾²))`, which diverges at `Q = Λ⁽³⁾`. This is the Landau pole of φ⁴ theory and QED, moved from the far ultraviolet to a few hundred MeV.

**Example 10.24** (The one-loop Landau pole of three-flavour QCD). The program computes `Λ⁽³⁾` from the one-loop `α_s(m_c)`, checks that it reproduces that coupling, and continues the one-loop coupling below 1 GeV:

```text
--- Example 10.24: The one-loop Landau pole of three-flavour QCD
alpha_s(m_c), one loop = 0.31916124;  Lambda^(3) = m_c exp(-2pi/(9 alpha_s)) = 142.5 MeV
4pi/(beta0 ln(m_c^2/Lambda^2)) = 0.31916124
  Q = 1.00 GeV: one-loop alpha_s = 0.3583
  Q = 0.50 GeV: one-loop alpha_s = 0.5562
  Q = 0.30 GeV: one-loop alpha_s = 0.9378
  Q = 0.20 GeV: one-loop alpha_s = 2.0597
  Q = 0.15 GeV: one-loop alpha_s = 13.6199
```

From 1 GeV to 0.5 GeV the coupling rises by half. Just below 0.3 GeV it passes 1, and at 0.15 GeV, just above `Λ⁽³⁾ = 142.5 MeV`, it is 13.6. Long before the pole the expansion parameter `α_s/π` has stopped being small.

#### The Loop Orders Part Ways

**Example 10.25** (The loop orders part ways). The program takes the difference between the four-loop and one-loop columns of Example 10.16:

```text
--- Example 10.25: The loop orders part ways
  Q        4-loop minus 1-loop   relative to 4-loop
  m_b      0.0124               5.5 %
  m_tau    0.0397               12.4 %
  m_c      0.0676               17.5 %
  1 GeV    0.1147               24.2 %
```

The gap grows steadily toward low `Q`: from 5.5 % at `m_b` to 24 % at 1 GeV, where the coupling is 0.358 at one loop and 0.473 at four. Example 10.13 showed the reason: at 1 GeV successive terms of the β function shrink too slowly to estimate the remainder. The coupling is still finite there, but its value depends on the truncation by a quarter, so its numerical value means little.

#### Confinement and the Lattice

**Example 10.26** (Where each truncation puts its pole). Every truncation with positive coefficients reaches infinity at some finite `Q*`, where `ln(Q*²/m_c²) = −∫ da/β(a)` from `a(m_c)` to infinity. The program evaluates the integral by quadrature for each truncation, starting from that truncation's own `α_s(m_c)`. It checks the one-loop pole against `Λ⁽³⁾`, and the two-loop pole against the closed form `G(∞) − G(a)` of [§10.2.2](10-asymptotic-freedom.md#1022-two-loops-and-beyond):

```text
--- Example 10.26: Where each truncation puts its pole
  loops   alpha_s(m_c)   pole of the truncated flow (MeV)
  1       0.3192         142.5
  2       0.3743         391.8
  3       0.3828         502.2
  4       0.3868         587.3
```

The pole moves from 142.5 MeV at one loop to 587 MeV at four, more than a factor of four. A physical singularity could not depend on how many terms of a series were kept. The pole is an artifact of truncating perturbation theory, and it marks where the approximation fails, not where anything physical happens. Analyticity forbids a physical singularity there as well: correlation functions at spacelike momenta are smooth, and their only singularities lie at timelike momenta where real states can be produced.

What really happens below about 1 GeV is confinement. Quarks and gluons are bound into hadrons, and `α_s(Q)` stops being a useful variable. The physics has to be computed without expanding in it, on a lattice ([Chapter 12](12-lattice-field-theory.md)). Couplings defined non-perturbatively, for example from the force between two static quarks computed on the lattice, grow smoothly with distance and have no pole at any finite distance. The lattice also closes the loop opened by Example 10.19: it computes hadron masses in units of a scale that perturbation theory can relate to `α_s(M_Z)`.

#### Exercises

**Exercise 10.21.** At what `Q` does the one-loop three-flavour `α_s`, run from `α_s(m_c)`, reach 1?

<details><summary>Answer</summary>

`α_s = 4π/(9 ln(Q²/Λ²)) = 1` gives `ln(Q/Λ) = 2π/9`, so `Q = Λ⁽³⁾ e^{2π/9} = 0.2864 GeV`. That is far inside the region where one loop cannot be trusted (Example 10.25).

</details>

**Exercise 10.22.** A student argues that since the four-loop pole lies at 587 MeV, a five-loop calculation would locate "the true" pole more precisely. What is wrong with the argument?

<details><summary>Answer</summary>

There is no true pole to converge to. The poles of Example 10.26 move by factors, not by small corrections, so the sequence shows no sign of converging. Near the pole `α_s` is of order 1 or larger, where each new term of the β function can be as large as the last. The truncated flows can only say that perturbation theory fails somewhere around a few hundred MeV. What happens there is decided non-perturbatively, by confinement, which no finite truncation contains.

</details>

## Further reading

- D. J. Gross and F. Wilczek, *Ultraviolet behavior of non-Abelian gauge theories*, Physical Review Letters, 1973.
- H. D. Politzer, *Reliable perturbative results for strong interactions?*, Physical Review Letters, 1973.
- S. Coleman and D. J. Gross, *Price of asymptotic freedom*, Physical Review Letters, 1973.
- W. E. Caswell, *Asymptotic behavior of non-Abelian gauge theories to two-loop order*, Physical Review Letters, 1974.
- T. van Ritbergen, J. A. M. Vermaseren and S. A. Larin, *The four-loop β-function in quantum chromodynamics*, Physics Letters B, 1997.
- N. K. Nielsen, *Asymptotic freedom as a spin effect*, American Journal of Physics, 1981.
- T. Appelquist and J. Carazzone, *Infrared singularities and massive fields*, Physical Review D, 1975.
- T. Banks and A. Zaks, *On the phase structure of vector-like gauge theories with massless fermions*, Nuclear Physics B, 1982.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- S. Navas et al. (Particle Data Group), *Review of Particle Physics*, Physical Review D, 2024.
