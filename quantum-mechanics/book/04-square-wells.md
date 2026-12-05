# Chapter 4 — Square Wells and Bound States

A particle that cannot escape has a discrete set of allowed energies. That one statement covers the colours of quantum dots, the lines of atomic spectra, the levels of a nucleus and the subbands of a semiconductor laser, and it separates quantum from classical mechanics more sharply than any other. A marble in a bowl can roll with any energy, from rest at the bottom upwards. An electron in a well of the same shape can have only certain energies, and the lowest of them is not at the bottom. This chapter shows where the discreteness comes from in the simplest setting there is: potentials made of flat pieces, the *square wells*.

No real potential has vertical walls, but square wells earn their place. On each flat piece the Schrödinger equation is solved by sines, cosines and exponentials, so every step is visible. They already contain the whole story of bound states: quantized energies, a zero-point energy, waves that leak into the classically forbidden region, a number of levels that grows with the depth, and the fact that in one dimension every attractive well binds. And they are a severe test of numerical methods, because a step in the potential is what a grid handles worst.

[§4.1](#41-the-infinite-square-well) solves the infinite well and restores the units for an electron in a nanometre box. [§4.2](#42-the-finite-square-well) solves the finite well by matching inside and outside solutions, reduces it to one dimensionless number `z₀`, counts its bound states and finds them by root finding. [§4.3](#43-the-delta-function-well) squeezes the well into a delta function, which binds exactly one state. [§4.4](#44-finite-differences-for-bound-states) solves the same well independently, as the eigenvalues of the finite-difference Hamiltonian of [§2.4.2](02-schrodinger-equation.md#242-exact-and-naive-propagation), and learns what that method needs: a careful treatment of the step, Richardson's extrapolation, and a box big enough for the tails. Afterwards you will be able to solve any piecewise-constant well by hand, predict how many states it binds, compute its levels to ten digits, and judge which digits of a grid calculation to believe.

Units are `ħ = m = 1` in the grid calculations and most examples, so the equation reads `−½ψ″ + Vψ = Eψ`, with lengths in some unit `a` and energies in `ħ²/(ma²)`. SI units and electronvolts appear where an electron is involved, and each example says which. The functions come from the course module `qm.py`; the notebook `ch04-square-wells.ipynb` draws the figures this chapter describes in words, and the program `book/examples/ch04.py` prints and checks every number quoted below.

## 4.1 The Infinite Square Well

The infinite square well is a particle between two impenetrable walls. It is the first potential for which the time-independent Schrödinger equation of [§2.2.3](02-schrodinger-equation.md#223-stationary-states) is solved with boundary conditions, and the boundary conditions turn out to be the whole source of quantization.

### 4.1.1 Standing Waves Between Hard Walls

Inside the well the particle is free. All the physics is in the walls, which force the wave function to vanish at both ends.

#### The Boundary-Value Problem

Take `V = 0` for `0 < x < L` and `V = ∞` elsewhere. The particle cannot be found where the potential energy is infinite, so `ψ = 0` outside. The wave function is continuous (a jump in `ψ` would make the kinetic energy infinite), so it vanishes *at* the walls too:

    ψ(0) = 0,   ψ(L) = 0.

Inside, `−(ħ²/2m)ψ″ = Eψ` reads `ψ″ = −k²ψ` with `k = √(2mE)/ħ`. This is simple harmonic motion with `x` in place of time, solved by `ψ = A sin kx + B cos kx`. The left wall gives `B = 0`. The right wall gives `A sin kL = 0`, and since `A = 0` would leave no particle, `kL = nπ`. The allowed wave functions and energies are

    ψ_n(x) = √(2/L) sin(nπx/L),   E_n = n²π²ħ²/(2mL²),   n = 1, 2, 3, …

The value `n = 0` gives `ψ = 0`; a negative `n` gives `−ψ_{|n|}`, the same state, since a constant phase changes no probability ([§2.1.2](02-schrodinger-equation.md#212-phase-what-can-and-cannot-be-measured)); and `E ≤ 0` gives no solution at all (Exercise 4.1).

Nothing in the differential equation chose these energies: it has a solution for every `E`. What selects a discrete set is the demand that one solution satisfy *two* boundary conditions. The left wall fixes the solution up to a factor, and the right wall accepts only those `E` for which a whole number of half-wavelengths, `π/k`, fits between the walls.

A guitar string makes the same selection. Clamped at both ends, it vibrates only in the shapes `sin(nπx/L)`, its harmonics, identical to the box states. The difference is how the frequency depends on `n`. A string's wave speed is fixed, so its frequency is proportional to `k`, and the harmonics are evenly spaced: `f, 2f, 3f, …`. A quantum particle's energy is proportional to `k²`, because `E = p²/(2m)` and `p = ħk`, so the box's "harmonics" go as `1, 4, 9, 16, …`.

**Example 4.1** (The box spectrum in model units). With `ħ = m = 1` and `L = 1`, `qm.infinite_well_energy(n, 1.0)` returns `n²π²/2`:

```text
--- Example 4.1: The box spectrum in model units
L = 1, hbar = m = 1:  E_n = n^2 pi^2/2
  n = 1:  E_n =   4.93480   E_n/E_1 =  1.00
  n = 2:  E_n =  19.73921   E_n/E_1 =  4.00
  n = 3:  E_n =  44.41322   E_n/E_1 =  9.00
  n = 4:  E_n =  78.95684   E_n/E_1 = 16.00
  n = 5:  E_n = 123.37006   E_n/E_1 = 25.00
  gaps E_(n+1) - E_n: 14.8044, 24.6740, 34.5436, 44.4132
```

The ratios are the squares, and the gaps `E_{n+1} − E_n = (2n + 1)E₁` are 3, 5, 7, 9 times `E₁`. A box is not a musical instrument: its overtones are not harmonic.

#### Normalization, Orthogonality and Nodes

The Born rule of [§2.1.1](02-schrodinger-equation.md#211-probability-from-the-wave-function) requires `∫|ψ|² dx = 1`. With `sin² θ = (1 − cos 2θ)/2` the integral of `sin²(nπx/L)` over the box is `L/2`, hence the factor `√(2/L)`. The product-to-sum identity `2 sin α sin β = cos(α − β) − cos(α + β)` turns `∫ψ_m ψ_n dx` into cosine integrals over whole periods, which vanish for `m ≠ n`:

    ∫₀ᴸ ψ_m(x) ψ_n(x) dx = δ_mn.

This is no accident of sines. [§3.1.1](03-uncertainty.md#311-operators-and-expectation-values) showed that eigenfunctions of a Hermitian operator with distinct eigenvalues are orthogonal. Physically, orthogonal states are states one measurement can tell apart with certainty: a particle in `ψ₂` is never found with energy `E₁`. The box states are also *complete*. Any wave function that vanishes at the walls is a Fourier sine series `Σ c_n ψ_n`, and by [§2.2.3](02-schrodinger-equation.md#223-stationary-states) each term then evolves with its own phase `e^{−iE_n t/ħ}`.

The state `ψ_n` has `n − 1` *nodes*, interior points where it crosses zero. Each extra node adds a half-wavelength and so more curvature, and the kinetic energy `(ħ²/2m)∫(ψ′)² dx` (after an integration by parts) is large when `ψ` bends sharply and often. The ground state is the smoothest function that fits, a single arch; each higher state buys its extra nodes with energy. This "more nodes, more energy" rule holds for every one-dimensional potential, as the finite well will confirm.

**Example 4.2** (Orthonormal sines and their nodes). The program integrates `ψ_m ψ_n` over `[0, 1]` by the trapezoid rule. It then builds the finite-difference Hamiltonian of the free box on 199 interior points ([§4.4](#44-finite-differences-for-bound-states) explains the matrix), takes its four lowest eigenvectors from `qm.eigenstates`, counts their sign changes and overlaps them with the exact sines:

```text
--- Example 4.2: Orthonormal sines and their nodes
overlaps int psi_m psi_n dx, m, n = 1..4 (trapezoid rule, 20001 points): max |S - I| = 2.2e-16
grid eigenvectors (n = 199 points): nodes 0, 1, 2, 3; |overlap with sqrt(2) sin(n pi x)| = 1.000000, 1.000000, 1.000000, 1.000000
```

The sines are orthonormal to rounding. The grid eigenvectors have 0, 1, 2 and 3 nodes and are the sampled sines exactly, a property of the free box that the computational-physics book proves in its §11.2.1.

#### Zero-Point Energy and Uncertainty

The lowest energy `E₁ = π²ħ²/(2mL²)` is not zero, although the potential inside is. A classical particle can lie still on the floor of a box. A quantum particle cannot, for the reason [§3.3.2](03-uncertainty.md#332-robertsons-inequality) gives: confinement limits `Δx`, so `Δp ≥ ħ/(2Δx)`, and momentum spread costs kinetic energy. The energy that confinement forces on a particle is its *zero-point energy*.

The argument gives a bound. For any state `⟨p²⟩ = Δp² + ⟨p⟩² ≥ Δp²`, so

    E = ⟨p²⟩/(2m) ≥ ħ²/(8mΔx²).

No distribution on `[0, L]` has a standard deviation above `L/2`, so every state in the box has `E ≥ ħ²/(2mL²)`: rigorous, but `π²` times below `E₁`. A sharper comparison uses the ground state's actual `Δx`.

**Example 4.3** (The ground state against the uncertainty bound). For `ψ₁` on `[0, 1]` the program computes `⟨x⟩`, `Δx` and `Δp = √⟨p²⟩`, with `⟨p²⟩ = ħ²∫(ψ′)² dx`, by quadrature:

```text
--- Example 4.3: The ground state against the uncertainty bound
L = 1: <x> = 0.50000, Delta x = 0.18076, Delta p = 3.14159 (pi = 3.14159)
  Delta x Delta p = 0.5679 hbar  (bound 0.5; excess 13.6%)
  E_1 = 4.9348;  uncertainty floor hbar^2/(8 m Delta x^2) = 3.8258;  ratio 1.2899
```

As [§3.2.3](03-uncertainty.md#323-a-state-with-corners-the-box-ground-state) and [§3.3.3](03-uncertainty.md#333-the-uncertainty-product-in-motion-and-in-a-box) derived, `Δx = L√(1/12 − 1/(2π²)) = 0.18076 L` and `Δp = πħ/L`, and their product `0.5679ħ` exceeds `ħ/2` by 13.6%. The floor `ħ²/(8mΔx²)` is `3.8258`, and `E₁ = 4.9348` lies a factor 1.29 above it, which is `(0.5679/0.5)²`. Only a Gaussian saturates the bound, and a state that must vanish at two walls cannot be one.

Zero-point energy has visible consequences. Helium stays liquid at atmospheric pressure down to absolute zero, because the zero-point motion of its light atoms outweighs the weak attraction that would freeze them. The oscillator of [Chapter 5](05-harmonic-oscillator.md) has a zero-point energy `ħω/2` of its own.

#### Exercises

**Exercise 4.1.** Show that the infinite well has no state with `E ≤ 0`.

<details><summary>Answer</summary>

For `E = 0`, `ψ = A + Bx`, and the two walls force `A = B = 0`. For `E < 0`, `ψ″ = κ²ψ` gives `ψ = A sinh κx + B cosh κx`; the left wall gives `B = 0`, and `sinh κL > 0` forces `A = 0`. Where `ψ″/ψ > 0` the function curves away from the axis and cannot return to zero.

</details>

**Exercise 4.2.** Show that `Δx_n = L√(1/12 − 1/(2n²π²))` for `ψ_n` and evaluate it for `n = 2`. What is the large-`n` limit?

<details><summary>Answer</summary>

By symmetry `⟨x⟩ = L/2`, and two integrations by parts give `⟨x²⟩ = L²/3 − L²/(2n²π²)`. Subtracting `L²/4` gives the result; `Δx₂ = 0.26583 L`. For large `n` it tends to `L/√12`, the spread of a uniform distribution: the classical density of a particle bouncing between the walls at constant speed.

</details>

**Exercise 4.3.** A particle starts in `(ψ₁ + ψ₂)/√2`. Show that `⟨x⟩(t) = L/2 − (16L/(9π²)) cos ωt` with `ω = (E₂ − E₁)/ħ`, and give the amplitude and period for `ħ = m = L = 1`.

<details><summary>Answer</summary>

Each term evolves with its phase, so `⟨x⟩ = ½(x₁₁ + x₂₂) + x₁₂ cos ωt` with `x_mn = ∫ψ_m x ψ_n dx`. Here `x₁₁ = x₂₂ = L/2` and `x₁₂ = −16L/(9π²) = −0.180127 L`. The amplitude is `0.18013 L` and the period `2πħ/(E₂ − E₁) = 4mL²/(3πħ) = 0.42441`: the particle sloshes between the walls at the Bohr frequency of [§2.2.3](02-schrodinger-equation.md#223-stationary-states).

</details>

### 4.1.2 Electrons in Nanometre Boxes

The model-unit formula becomes physics once the constants are restored. For an electron, a box level is a fraction of an electronvolt per square nanometre, which is why nanometre structures have spectra in the visible and the infrared.

#### Restoring the Units

In model units the box levels are `n²π²/2` in units of `ħ²/(mL²)`, the only energy that can be built from `ħ`, `m` and `L`. A convenient route to its value avoids small SI exponents: with `ħc = 197.327 eV nm` and the electron rest energy `mc² = 510 999 eV`,

    ħ²/m = (ħc)²/(mc²) = 0.0762 eV nm².

Divide by `L²` in nm² and the unit is in eV. With Planck's constant `h = 2πħ`, the ground level takes the textbook form `E₁ = h²/(8mL²)`.

**Example 4.4** (An electron in a 1 nm box). The program calls `qm.infinite_well_energy(1, 1e-9, mass=qm.M_E, hbar=qm.HBAR)`, converts joules to electronvolts, and checks the result against `h²/(8mL²)` and the energy unit against CODATA's `ħc` and `mc²`:

```text
--- Example 4.4: An electron in a 1 nm box
energy unit hbar^2/(m L^2) = 0.07620 eV
E_1 = (pi^2/2) x unit = 0.37603 eV;  h^2/(8 m L^2) = 0.37603 eV
E_2 = 1.50412 eV, E_3 = 3.38427 eV
check: (hbar c)^2/(m c^2) with hbar c = 197.327 eV nm, m c^2 = 510999 eV: 0.07620 eV nm^2
a proton in the same box: E_1 = 2.0479e-04 eV (m_p/m_e = 1836.15)
```

An electron in a 1 nm box has `E₁ = 0.37603 eV`, and any model-unit number in this chapter converts to such an electron by multiplying by `0.0762 eV`. The scaling `E ∝ 1/(mL²)` is the quantitative form of "small things are quantum": halve the box and every level rises fourfold; replace the electron by a proton, 1836 times heavier, and the levels fall by that factor.

#### Size Tunes the Colour

An electron dropping from `ψ₂` to `ψ₁` gives `E₂ − E₁ = 3E₁` to a photon of wavelength `λ = hc/(3E₁) = 8mcL²/(3h)`. The colour depends on the *size* of the box, not on the material. That is the principle of the semiconductor *quantum dot*: crystals of one compound, a few nanometres across, glow blue when small and red when larger. In conjugated dye molecules electrons move almost freely along a carbon chain, and the "free-electron model" treats the chain as a box; longer chains absorb at longer wavelengths.

Two cautions keep the model honest. A real dot or dye holds many electrons, which fill the lowest levels in pairs ([§12.1.2](12-entanglement-and-bell.md#1212-slater-determinants-and-pauli-exclusion) explains why), so the absorption is from the highest filled level to the lowest empty one, not from `n = 1` to `n = 2`. And an electron in a semiconductor moves with an *effective mass* below `m_e`, which raises the levels. The single-electron box gets the scale and the `1/L²` trend right, not the details. Quantization is also visible only when the level spacing beats the thermal energy `k_BT`, `25.85 meV` at room temperature; below that, thermal agitation spreads the particle over many levels and they blur into a continuum.

**Example 4.5** (Absorption wavelengths and the thermal limit). The program computes `E₁`, the gap and the `1 → 2` wavelength for three box sizes, checking `λ` against `8mcL²/(3h)`, and finds the size at which the gap equals `k_BT` at 300 K:

```text
--- Example 4.5: Absorption wavelengths and the thermal limit
   L [nm]    E_1 [eV]    E_2 - E_1 [eV]   lambda(1 -> 2) [nm]
    0.50     1.50412      4.51236            274.8
    0.70     0.76741      2.30223            538.5
    2.00     0.09401      0.28202           4396.3
k_B T at 300 K = 0.025852 eV; E_2 - E_1 = k_B T at L = 6.61 nm
```

A 0.5 nm box absorbs in the ultraviolet at 275 nm, a 0.7 nm box in the green at 539 nm, and a 2 nm box in the mid-infrared at 4.4 μm. Only boxes smaller than about 6.6 nm have a first gap above `k_BT` at room temperature, which is why quantum-size effects in electronics are a nanometre business.

#### Exercises

**Exercise 4.4.** An electron in a 1 nm infinite well drops from `n = 2` to `n = 1`. What wavelength is emitted?

<details><summary>Answer</summary>

`E₂ − E₁ = 3E₁ = 1.12809 eV`, so `λ = hc/(3E₁) = 8mcL²/(3h) = 1099.1 nm`, in the near infrared.

</details>

**Exercise 4.5.** An electron is in a box 1 cm wide. Compute `E₁`, the quantum number `n` at which `E_n = k_BT` at 300 K, and the relative level spacing there.

<details><summary>Answer</summary>

`E₁ = 0.37603 eV × (10⁻⁹/10⁻²)² = 3.7603 × 10⁻¹⁵ eV`, `n = √(k_BT/E₁) = 2.622 × 10⁶`, and `(E_{n+1} − E_n)/E_n ≈ 2/n = 7.6 × 10⁻⁷`. A macroscopic box shows no quantization.

</details>

**Exercise 4.6.** Show that `E_{n+1} − E_n` grows with `n` while the relative spacing tends to zero. Why is this the correspondence principle?

<details><summary>Answer</summary>

The gap `(2n + 1)E₁` grows linearly, but `(2n + 1)/n² → 0`. At large `n` the levels are dense on the scale of the energy itself, and Exercise 4.2 showed the spread approaching that of the uniform classical density: classical mechanics re-emerges at large quantum numbers.

</details>

## 4.2 The Finite Square Well

Real walls are never infinite. An electron in a thin layer of one semiconductor between layers of another, or a neutron in a nucleus, sees a well of finite depth. The wave then leaks into the walls, the number of bound states becomes finite, and the energies come from a transcendental equation instead of a formula.

### 4.2.1 Inside, Outside and the Matching Conditions

The finite well is solved separately in each region where `V` is constant, and the pieces are then joined.

#### Classically Allowed and Forbidden Regions

Let `V = −V₀` for `|x| < a` and `V = 0` outside, with `V₀ > 0`. The well has width `2a`; `a` is its *half-width*, the course's convention. A *bound state* is a normalizable solution, and its energy lies between the bottom of the well and the potential outside, `−V₀ < E < 0`. In each region `ψ″ = (2m/ħ²)(V − E)ψ` has constant coefficients:

- **Inside** (`|x| < a`), `E + V₀ > 0`: the kinetic energy is positive and `ψ` oscillates, `ψ″ = −k²ψ`, with `k = √(2m(E + V₀))/ħ`. This is the *classically allowed* region.
- **Outside** (`|x| > a`), `E < 0`: a classical particle would need negative kinetic energy, so the region is *classically forbidden*. Here `ψ″ = κ²ψ`, with `κ = √(−2mE)/ħ`, and `ψ = C e^{−κ|x|} + D e^{κ|x|}`.

Normalizability kills the growing exponential, `D = 0`, so `ψ` decays outside as `e^{−κ|x|}` with *decay length* `1/κ`. The two wavenumbers obey `k² + κ² = 2mV₀/ħ²`: a deep state oscillates slowly inside and dies quickly outside, a shallow one the reverse. For `E < −V₀` no solution decays on both sides (Exercise 4.7); for `E > 0` the solution oscillates outside too, and these are the scattering states of [§6.1.1](06-tunneling.md#611-plane-waves-that-cannot-be-normalized).

The tail has an exact optical counterpart. Light in glass that meets the surface beyond the critical angle is totally reflected, yet an *evanescent* field reaches a fraction of a wavelength into the air, decaying exponentially. Bring a second piece of glass within that distance and light crosses the gap: *frustrated total internal reflection*. A bound state's tail is the same evanescent wave, and [§6.3.1](06-tunneling.md#631-tunnelling-below-the-top) adds the second piece of glass as a tunnelling barrier.

**Example 4.6** (Wavenumbers and decay lengths). The chapter's standard well is `a = 1`, `V₀ = 32` with `ħ = m = 1`. Taking the energies of its lowest and highest bound states from root finding ([§4.2.3](#423-root-finding-and-the-spectrum)):

```text
--- Example 4.6: Wavenumbers and decay lengths
a = 1, V0 = 32: level   E           k = sqrt(2(E+V0))   kappa = sqrt(-2E)   1/kappa
               0     -31.026337       1.39547             7.87735         0.1269
               5      -0.340517       7.95732             0.82525         1.2118
level 0: wavelength inside 2 pi/k = 4.5026; one quarter wave 1.1256 vs a = 1
```

The ground state decays within `0.127`, an eighth of the half-width; the top state's decay length, `1.21`, exceeds the half-width itself. Inside, the ground state's quarter wavelength, `1.13`, is longer than `a`, so its cosine has not reached zero at the edge, and the tail takes over from a nonzero value.

#### Parity and the Matching Conditions

At a finite step `ψ` is continuous, and so is `ψ′`. To see the second, integrate the equation over `[a − ε, a + ε]`:

    ψ′(a + ε) − ψ′(a − ε) = (2m/ħ²) ∫ (V − E)ψ dx.

The integrand is bounded, so the integral vanishes as `ε → 0`. A finite step in `V` makes a jump in `ψ″` only. At an infinite wall the argument fails, which is why the box states have kinks at the walls.

The well is symmetric, so if `ψ(x)` solves the equation so does `ψ(−x)`. A one-dimensional bound state is *nondegenerate*: two decaying solutions with the same `E` have a constant Wronskian `ψ₁ψ₂′ − ψ₂ψ₁′` that vanishes at infinity, so they are proportional. Hence `ψ(−x) = cψ(x)`, and reflecting twice gives `c² = 1`: every bound state is *even* (`A cos kx` inside, `B e^{−κ|x|}` outside) or *odd* (`A sin kx` inside, `±B e^{−κ|x|}` outside). It is enough to match at `x = a`. For an even state,

    A cos ka = B e^{−κa},   −kA sin ka = −κB e^{−κa},

and dividing removes both amplitudes:

    even:   k tan ka = κ,        odd (same steps with sin):   −k cot ka = κ.

What is matched is the *logarithmic derivative* `ψ′/ψ`, the fractional slope, which ignores normalization and must equal `−κ` at the edge, the fractional slope of `e^{−κx}`. The inside wave must arrive at the edge bending down at exactly the rate the outside exponential needs, and since `k` and `κ` are both fixed by `E`, that happens only at special energies. This is the quantization of the finite well: not a whole number of half-wavelengths, but an exact fit between an oscillation and a decay.

**Example 4.7** (Logarithmic derivatives at the edge). For the six bound states of the standard well, the program evaluates `ψ′/ψ` of the inside solution at `x = a`, `−k tan ka` (even) or `k cot ka` (odd), and compares it with `−κ`:

```text
--- Example 4.7: Logarithmic derivatives at the edge
level  parity  psi'/psi inside at x = a    -kappa (outside)    difference
  0     even       -7.87735198            -7.87735198      +2.0e-14
  1     odd        -7.49924992            -7.49924992      +1.4e-14
  2     even       -6.83038677            -6.83038677      +1.8e-15
  3     odd        -5.78909573            -5.78909573      -6.2e-15
  4     even       -4.16435928            -4.16435928      -2.7e-15
  5     odd        -0.82524823            -0.82524823      -1.9e-15
```

The two sides agree to round-off. Even and odd states alternate as the energy rises, as the node count requires.

#### Probability in the Forbidden Region

The tail carries probability. For an even state with `A = 1` and `Be^{−κa} = cos ka`,

    inside:  ∫_{−a}^{a} cos² kx dx = a + sin(2ka)/(2k),
    outside: 2∫_a^∞ cos²(ka) e^{−2κ(x − a)} dx = cos²(ka)/κ,

and `P(|x| > a)` is the outside part over the total. For an odd state `cos` becomes `sin` and the inside integral `a − sin(2ka)/(2k)`.

A particle found outside has, classically, negative kinetic energy. There is no contradiction: a measurement that locates it in the tail confines it within about `1/κ`, and the uncertainty relation then gives it enough momentum spread to pay for the visit. "The kinetic energy at the point `x`" is not an observable.

**Example 4.8** (How much of each state lies outside). The closed form against the eigenvectors of the grid Hamiltonian of [§4.4](#44-finite-differences-for-bound-states) (`h = 0.01`, box `L = 10`, edge points counted half):

```text
--- Example 4.8: How much of each state lies outside
level   P(|x| > a) closed form   FD eigenvector (h = 0.01, L = 10)
  0          0.00343                  0.00343
  1          0.01427                  0.01428
  4          0.14117                  0.14114
  5          0.54204                  0.53603
```

The ground state spends 0.34% of its probability outside, level 4 already 14%, and level 5 *more than half*: it is more likely to be found in the forbidden region than in the well. The grid agrees to `10⁻⁴` for the deep states; for level 5 it gives `0.536`, because the box walls at `±5` cut off the far end of its long tail, an effect [§4.4.3](#443-the-box-around-the-well) measures.

#### Exercises

**Exercise 4.7.** Show that the finite well has no bound state with `E < −V₀`.

<details><summary>Answer</summary>

Then `V − E > 0` everywhere, so `ψ″/ψ > 0`: `ψ` always curves away from the axis. A solution that decays at large negative `x` is positive and rising, keeps curving upward, and can never decay at large positive `x`. A bound state's energy lies above the minimum of the potential.

</details>

**Exercise 4.8.** Show that `ψ′` is continuous at a finite step, and explain why the argument fails at an infinite wall.

<details><summary>Answer</summary>

The jump of `ψ′` across `[a − ε, a + ε]` is `(2m/ħ²)∫(V − E)ψ dx`, which vanishes as `ε → 0` when `V` and `ψ` are bounded. At an infinite wall `Vψ` is `∞ · 0` and the integral need not vanish: `ψ₁` of the box has slope `√(2/L)·π/L` at `x = 0⁺` and zero outside.

</details>

**Exercise 4.9.** Derive `P(|x| > a)` for an odd state, and evaluate the even-state formula for level 2 of the standard well (`E = −23.32709173`).

<details><summary>Answer</summary>

Odd: inside `a − sin(2ka)/(2k)`, outside `sin²(ka)/κ`. Level 2 is even, with `k = 4.16483` and `κ = 6.83039`, and the even formulas give `0.03461`, which the grid eigenvector confirms. Across the six levels the fraction grows as 0.34%, 1.4%, 3.5%, 7%, 14%, 54%.

</details>

### 4.2.2 The Dimensionless Problem and Its Graphical Solution

The matching conditions contain `a`, `V₀`, `m`, `ħ` and `E`. A change of variables shows that only one combination of parameters matters, and turns the equations into a picture.

#### One Number Decides: z₀

Multiply the conditions by `a` and define

    z = ka = a√(2m(E + V₀))/ħ,   z₀ = a√(2mV₀)/ħ,   (κa)² = z₀² − z².

The conditions become

    even:  z tan z = √(z₀² − z²),     odd:  −z cot z = √(z₀² − z²).

Everything about the well is in one number, its *strength* `z₀`, returned by `qm.finite_well_z0(a, v0)`. It combines depth and width as `a√V₀`: a well twice as wide and a quarter as deep has the same roots and the same energies in units of its depth, since `E/V₀ = z²/z₀² − 1`. Physically, `z₀` is the phase, in radians, that a particle with kinetic energy `V₀` accumulates across the half-width.

**Example 4.9** (Three wells with z0 = 8). The standard well, the well `a = 2`, `V₀ = 8`, and an electron in a well of half-width 0.5 nm and depth `z₀²ħ²/(2ma²)` all have `z₀ = 8`. The program solves each with `qm.finite_well_energies` and divides by the depth:

```text
--- Example 4.9: Three wells with z0 = 8
(a, V0) = (1, 32): z0 = 8; (2, 8): z0 = 8; electron, a = 0.5 nm: z0 = 8 needs V0 = 9.7536 eV
  E/V0 for each:  -0.969573  -0.878730  -0.728972  -0.523650  -0.270967  -0.010641
                  -0.969573  -0.878730  -0.728972  -0.523650  -0.270967  -0.010641
                  -0.969573  -0.878730  -0.728972  -0.523650  -0.270967  -0.010641
  electron levels [eV]: -9.4568, -8.5707, -7.1101, -5.1075, -2.6429, -0.1038
```

The three rows agree in every digit. The electron well is 9.7536 eV deep, with levels from −9.4568 eV to −0.1038 eV, so this chapter's model-unit well is also an electron in a 1 nm well about 10 eV deep (Exercise 4.10).

#### Branches and the Quarter Circle

The equations can be solved with a pencil. Plot `√(z₀² − z²)` against `z`, a quarter circle of radius `z₀`, together with the left-hand sides, and look for crossings. The notebook draws exactly this figure with the six roots marked.

Only the positive parts of the left-hand sides matter, and they tile the axis. `z tan z` rises from 0 to `+∞` on `[0, π/2)`, is negative on `(π/2, π)`, and rises again on `[π, 3π/2)`; `−z cot z` is negative on `(0, π/2)` and rises from 0 to `+∞` on `[π/2, π)`. So on each interval

    [kπ/2, (k + 1)π/2],   k = 0, 1, 2, …,

there is one rising *branch*, even for even `k` and odd for odd `k`. Each branch starts at zero, below the circle, and ends either at infinity or where the circle reaches zero at `z₀`, above it. A branch that starts below `z₀` therefore crosses the circle exactly once; one that starts beyond `z₀` never does. The roots alternate even, odd, even, and the `k`-th has `k` nodes.

**Example 4.10** (The six roots on their branches). For `z₀ = 8`, each root `z_k`, its branch, parity, energy `E_k = z_k²/(2a²) − V₀` and residual:

```text
--- Example 4.10: The six roots on their branches
branch  interval [k pi/2, (k+1) pi/2]   parity   z_k          E_k            residual
  0     [0.0000, 1.5708]              even    1.39546614   -31.02633712   -2.0e-14
  1     [1.5708, 3.1416]              odd     2.78590211   -28.11937471   -1.4e-14
  2     [3.1416, 4.7124]              even    4.16483091   -23.32709173   -1.8e-15
  3     [4.7124, 6.2832]              odd     5.52144643   -16.75681466   +6.2e-15
  4     [6.2832, 7.8540]              even    6.83067433    -8.67094412   +2.7e-15
  5     [7.8540, 9.4248]              odd     7.95732149    -0.34051732   +1.9e-15
```

Each root lies on its own branch with a residual at round-off. The sixth branch starts at `5π/2 = 7.854`, just below `z₀ = 8`, and is cut off there; its root `z₅ = 7.957` crowds against the end of the circle, which is why level 5 is bound by only `0.34` out of a depth of 32.

#### Counting Bound States

Branch `k` holds a root exactly when `kπ/2 < z₀`, so the number of bound states is

    N = ⌈2z₀/π⌉,

with `⌈y⌉` the smallest integer not below `y`. A new state appears each time `z₀` passes a multiple of `π/2`. It is born at `E = 0`, with `κ = 0` and an infinitely long tail, and sinks as the well deepens. The first branch starts at `z = 0`, below every `z₀ > 0`, so **in one dimension every attractive well binds at least one state, however shallow or narrow.** In three dimensions this is false (Exercise 4.12), and the difference matters: the deuteron, a proton and a neutron, is bound so weakly that it has no excited state, and a slightly weaker nuclear force would not bind it at all.

**Example 4.11** (The staircase ceil(2 z0/pi)). The program counts the roots `qm.finite_well_energies` finds for strengths straddling the first thresholds (`a = z₀`, `V₀ = ½` makes the strength equal to `a`) and compares with `qm.finite_well_bound_count`:

```text
--- Example 4.11: The staircase ceil(2 z0/pi)
   z0      2 z0/pi    ceil    roots found
   0.05     0.032       1         1
   1.50     0.955       1         1
   1.60     1.019       2         2
   3.10     1.974       2         2
   3.20     2.037       3         3
   8.00     5.093       6         6
  12.00     7.639       8         8
```

The count steps up at `z₀ = π/2`, `π`, `3π/2`, …, and is 1, never 0, for the feeble `z₀ = 0.05`. The notebook plots the staircase over `0 < z₀ < 12` on top of `⌈2z₀/π⌉`, and the two coincide.

#### Exercises

**Exercise 4.10.** How many bound states does an electron have in a well 10 eV deep and 1 nm wide?

<details><summary>Answer</summary>

`a = 0.5 nm`, so `z₀ = a√(2mc²V₀)/(ħc) = 8.1004`, `2z₀/π = 5.1569`, and there are 6 states, like the 9.75 eV well of Example 4.9.

</details>

**Exercise 4.11.** How deep must a 1 nm wide well be to hold a second bound state for an electron? Compare with Example 4.4.

<details><summary>Answer</summary>

The second state appears at `z₀ = π/2`, so `V₀ = (π/2)²ħ²/(2ma²) = π²ħ²/(2m(2a)²) = 0.37603 eV`: exactly `E₁` of an infinite well of the same width.

</details>

**Exercise 4.12.** In three dimensions an `s`-wave in a spherical well of radius `a` obeys the one-dimensional equation for `u = rR`, but with `u(0) = 0`. Show that the well binds only if `z₀ > π/2`.

<details><summary>Answer</summary>

`u(0) = 0` allows only `sin kr` inside, the odd branches, the first of which starts at `z = π/2`. Since `−z cot z ≤ 0` for `z ≤ π/2`, it reaches `√(z₀² − z²)` before `z₀` only if `z₀ > π/2`. A weak three-dimensional attraction need not bind. The deuteron's well is only just above the first threshold `z₀ = π/2`, far below the `z₀ = 3π/2` that a second s state would need, which is why it has no excited states.

</details>

### 4.2.3 Root Finding and the Spectrum

The branches tell a computer exactly where to look for each root.

#### Bracketing with brentq

A *bracket* is an interval on which a continuous function changes sign, so it contains a root. Brent's method, `scipy.optimize.brentq`, combines bisection, which always works, with faster secant and inverse-quadratic steps, and converges on any bracket (Brent 1973). The branches are ready-made brackets. The heart of `qm.finite_well_energies`:

```python
z0 = finite_well_z0(a, v0, mass, hbar)
zs = []
for k in range(finite_well_bound_count(z0)):
    lo = k * np.pi / 2
    hi = min((k + 1) * np.pi / 2, z0)
    if k % 2 == 0:
        f = lambda z: z * np.sin(z) - np.sqrt(z0**2 - z**2) * np.cos(z)
    else:
        f = lambda z: -z * np.cos(z) - np.sqrt(z0**2 - z**2) * np.sin(z)
    if f(lo) * f(hi) > 0:          # root at the threshold z = z₀ exactly
        continue
    zs.append(optimize.brentq(f, lo, hi, xtol=1e-15))
z = np.array(zs)
return hbar**2 * z**2 / (2 * mass * a**2) - v0
```

The functions are the conditions multiplied by `cos z` (even) or `sin z` (odd). At the bracket's right end `tan` or `cot` has a pole, and a function that leaps from `+∞` to `−∞` changes sign there without having a root; a root finder may converge to the pole. Multiplied out, the function is smooth on the whole bracket and its only zero is the root.

**Example 4.12** (A second root finder on the phase form). An independent check rewrites the conditions as equations for a phase: on even branches `z = jπ + arctan(√(z₀² − z²)/z)` with `j = k/2`, on odd branches `z = (j + 1)π − arctan(z/√(z₀² − z²))` with `j = (k − 1)/2`. The program solves these by plain bisection:

```text
--- Example 4.12: A second root finder on the phase form
level   brentq (finite_well_energies)   bisection on the phase form   difference
  0          -31.02633712                -31.02633712           +3.6e-15
  1          -28.11937471                -28.11937471           +3.6e-15
  2          -23.32709173                -23.32709173           -3.9e-14
  3          -16.75681466                -16.75681466           -5.0e-14
  4           -8.67094412                 -8.67094412           +3.9e-14
  5           -0.34051732                 -0.34051732           +1.3e-13
```

Two root finders on two forms of the conditions agree to `10⁻¹³`. These energies are the reference for the grid calculations of [§4.4](#44-finite-differences-for-bound-states).

#### Below the Infinite Well

An infinite well of the same width `2a` has its levels at `z = nπ/2`, `n = 1, 2, …`, the *right* ends of the branches, or `E + V₀ = n²π²ħ²/(8ma²)`. Branch `k` ends at `n = k + 1`. Every finite-well root lies strictly inside its branch, so for level `k` of the finite well

    E_k + V₀ < (k + 1)²π²ħ²/(8ma²)   for every level.

The reason is the leak. The wave continues into the walls, so its inside part need not fit whole half-wavelengths into `2a`; a longer wavelength means lower kinetic energy.

The leak gives an estimate. A deep level has `κ ≈ √(2mV₀)/ħ = z₀/a`, so its tail reaches about `a/z₀` beyond each edge. Treat the well as an infinite well widened by that much:

    E_k + V₀ ≈ (k + 1)²π²ħ²/(8ma²(1 + 1/z₀)²).

The conditions say the same: for the ground state, `z tan z ≈ z₀` makes `tan z` large, so `z ≈ π/2 − z/z₀`, which is `z ≈ (π/2)·z₀/(z₀ + 1)`. A drumhead held by a soft rubber ring instead of a rigid hoop behaves alike: it vibrates as if slightly larger, at a slightly lower pitch.

**Example 4.13** (Effective width of a leaky well). The six levels of the standard well against `n²π²/8` and the effective-width estimate:

```text
--- Example 4.13: Effective width of a leaky well
level   E + V0      infinite well n^2 pi^2/8    width 2(a + 1/sqrt(2 V0))    ratio
  0      0.97366         1.23370                  0.97478            0.9989
  1      3.88063         4.93480                  3.89910            0.9953
  2      8.67291        11.10330                  8.77298            0.9886
  3     15.24319        19.73921                 15.59641            0.9774
  4     23.32906        30.84251                 24.36939            0.9573
  5     31.65948        44.41322                 35.09193            0.9022
```

Every level lies below the infinite well, the ground state by 21% and the top one by 29%. The effective width gets the ground state to 0.11% and level 3 to 2.3%, and degrades toward the top: it assumed `κ ≈ 8`, while level 5 has `κ = 0.83`.

#### Exercises

**Exercise 4.13.** Suppose `z₀ = kπ/2` exactly. Where is the "root" of branch `k`, and why is it right that `⌈2z₀/π⌉ = k` does not count it?

<details><summary>Answer</summary>

Branch `k` starts at `z = z₀`, where both sides vanish, so its root has `E = 0` and `κ = 0`. The outside solution is a constant and cannot be normalized: a threshold, not a bound state. `⌈2z₀/π⌉ = k` counts branches `0, …, k − 1`; the guard `if f(lo) * f(hi) > 0: continue` protects the same case when rounding puts `z₀` a hair above `kπ/2`.

</details>

**Exercise 4.14.** Predict the ground state of the well `a = 1`, `V₀ = 128` with the effective-width estimate, and compare with `qm.finite_well_energies(1.0, 128.0)`.

<details><summary>Answer</summary>

`z₀ = 16`, so `E₀ ≈ (π²/8)/(1 + 1/16)² − 128 = −126.9072`; root finding gives `−126.9074`. The relative error in `E + V₀` is `1.7 × 10⁻⁴`, against `1.1 × 10⁻³` at `z₀ = 8`: the estimate improves quickly as the well deepens.

</details>

**Exercise 4.15.** Show that at fixed `a` each level tends to the infinite-well level as `V₀ → ∞`, energies measured from the bottom. Which levels converge first?

<details><summary>Answer</summary>

As `z₀ → ∞` the quarter circle is nearly flat at height `z₀` over any fixed range of `z`, so each root approaches the right end of its branch. The effective width gives `z ≈ (k + 1)(π/2)·z₀/(z₀ + 1)`, a relative error of order `1/z₀`. The estimate needs `z ≪ z₀`, so the low levels converge first and those near the top last.

</details>

## 4.3 The Delta-Function Well

Make the finite well narrower and deeper while holding its area `2aV₀` fixed. The limit is a spike of zero width and infinite depth with a finite integral: a *delta-function well*, the simplest model of a short-range attraction, such as an impurity in a crystal binding an electron.

### 4.3.1 The Limit of a Narrow, Deep Well

The Dirac delta function `δ(x)` vanishes for `x ≠ 0` and has `∫δ(x) dx = 1`: the limit of a rectangle of width `2a` and height `1/(2a)`. The potential `V = −αδ(x)`, with `α > 0` an energy times a length, is the limit of the finite well with `2aV₀ = α`.

#### The Jump in the Derivative

Integrate the Schrödinger equation across `[−ε, ε]`:

    −(ħ²/2m)[ψ′(ε) − ψ′(−ε)] − α ψ(0) = E ∫_{−ε}^{ε} ψ dx.

The right side vanishes as `ε → 0`, but the delta function picks out `αψ(0)` however narrow the interval. So `ψ` stays continuous but `ψ′` jumps:

    ψ′(0⁺) − ψ′(0⁻) = −(2mα/ħ²) ψ(0).

Away from the origin the particle is free with `E < 0`, so `ψ ∝ e^{−κ|x|}` on each side, and continuity makes it `A e^{−κ|x|}`. Its slope jumps from `+κA` to `−κA`, by `−2κA`, and the jump condition gives

    κ = mα/ħ²,   E = −ħ²κ²/(2m) = −mα²/(2ħ²).

The normalized state is `√κ e^{−κ|x|}`, and `qm.delta_well_energy(alpha)` returns `E`.

The delta well is to a finite well what a point charge is to a charged sphere. From far away the sphere acts like a point with the same total charge. A bound state whose decay length far exceeds the well's width likewise sees only the well's total "charge", its area `α`, and not its shape.

**Example 4.14** (The kink of e^(-kappa |x|)). For `α = 1` in model units, the program measures the one-sided slopes of `e^{−κ|x|}` at the origin by finite differences and compares the jump with `−2mαψ(0)/ħ²`:

```text
--- Example 4.14: The kink of e^(-kappa |x|)
alpha = 1: E = -m alpha^2/(2 hbar^2) = -0.5, kappa = 1
  psi'(0+) = -1.00000, psi'(0-) = 1.00000, jump -2.00000; -2 m alpha psi(0)/hbar^2 = -2.00000
```

The slope drops from `+1` to `−1`, a jump of `−2`, as the matching condition demands.

#### Exactly One Bound State

An odd state has `ψ(0) = 0`, so the delta function, which acts only through `ψ(0)`, does not see it; and a decaying odd function `±A e^{−κ|x|}` is discontinuous at the origin unless `A = 0`. Among even states, the jump condition fixes `κ` uniquely. One state.

The finite well agrees. With `V₀ = α/(2a)` the strength is `z₀ = √(mαa)/ħ`, in model units simply

    z₀ = a√(2V₀) = √(αa).

As the well narrows, `z₀ → 0`, and `⌈2z₀/π⌉ = 1` once `z₀ < π/2`: the excited states have been squeezed out through the top, and the ground state's energy tends to `−mα²/(2ħ²)`.

**Example 4.15** (Shrinking a well at fixed area). With `α = 1`, finite wells from half-width 10 down to `10⁻⁶`, at depth `V₀ = α/(2a)`:

```text
--- Example 4.15: Shrinking a well at fixed area
   a          V0 = alpha/(2a)     z0       bound states   lowest E
       10     5.0000e-02        3.1623        3         -0.042964
        3     1.6667e-01        1.7321        2         -0.113989
        1     5.0000e-01        1.0000        1         -0.226877
      0.1     5.0000e+00        0.3162        1         -0.442107
    0.001     5.0000e+02        0.0316        1         -0.499334
    1e-06     5.0000e+05        0.0010        1         -0.499999
```

The wide, shallow wells hold 3 and then 2 states; below `a = π²/4 = 2.47`, where `z₀ < π/2`, one remains, approaching `−0.5`. At `a = 10⁻³` the gap to the limit, `6.66 × 10⁻⁴`, is two thirds of `a`, a coefficient Exercise 4.16 derives. The notebook plots the approach on a logarithmic axis.

#### The Weak-Well Expansion

A weak well, `z₀ ≪ 1`, can be solved by expansion. Its root lies at small `z`, where `tan z ≈ z`, so the even condition reads `z² ≈ κa`. With `z² = z₀² − (κa)²` and `(κa)²` of order `z₀⁴`, `κa ≈ z₀²`, and

    E = −ħ²κ²/(2m) ≈ −ħ²z₀⁴/(2ma²) = −m(2aV₀)²/(2ħ²) = −mα²/(2ħ²),

the delta-well result. The binding energy is proportional to `V₀²`: a weak well binds *very* weakly. And the decay length `1/κ ≈ a/z₀²` is far larger than the well, so the state lives mostly outside it, the condition under which only the area counts.

**Example 4.16** (kappa a -> z0^2 for shallow wells). For `a = 1`, wells of strength `z₀ = 0.5`, `0.2` and `0.05`:

```text
--- Example 4.16: kappa a -> z0^2 for shallow wells
   z0      kappa a        z0^2          kappa a / z0^2
  0.50    2.175654e-01   2.500000e-01     0.870262
  0.20    3.898172e-02   4.000000e-02     0.974543
  0.05    2.495846e-03   2.500000e-03     0.998338
```

The ratio climbs to 1 as the well weakens, and its deficit falls by about 16 when `z₀` falls by 4: the next correction is proportional to `z₀²`.

#### Exercises

**Exercise 4.16.** Carry the weak-well expansion one order further to show `E ≈ −(ħ²z₀⁴/(2ma²))(1 − 4z₀²/3)`, and check it at `z₀ = 0.1`.

<details><summary>Answer</summary>

With `q = κa`, `z tan z ≈ z² + z⁴/3` and `z² = z₀² − q²` give `q ≈ z₀² − z₀⁴ + z₀⁴/3 = z₀² − 2z₀⁴/3`, and `E = −ħ²q²/(2ma²)` follows. At `z₀ = 0.1` (`a = 1`, `V₀ = 0.005`) root finding gives `E = −4.93434 × 10⁻⁵`, so `E/(−z₀⁴/2) = 0.98687`, against `1 − 4z₀²/3 = 0.98667`. At fixed area, `z₀² = αa`, so `E + α²/2 ≈ (2/3)α³a`, as Example 4.15 showed.

</details>

**Exercise 4.17.** Compute `Δx`, `Δp` and their product for the delta-well bound state.

<details><summary>Answer</summary>

`|ψ|² = κe^{−2κ|x|}` gives `Δx = 1/(√2 κ)`; `⟨p²⟩ = ħ²∫|ψ′|² dx = ħ²κ²` gives `Δp = ħκ`. The product `ħ/√2 = 0.7071ħ` is independent of `α` and 41% above the Gaussian minimum: the kink costs momentum spread.

</details>

**Exercise 4.18.** An electron is bound by a delta well of strength `α = 1 eV nm`. Find its binding energy and decay length.

<details><summary>Answer</summary>

With `ħ²/m = 0.0762 eV nm²`, `E = −α²/(2ħ²/m) = −6.5617 eV` and `1/κ = (ħ²/m)/α = 0.0762 nm`. The delta model is good only if the real potential is narrower still.

</details>

### 4.3.2 The Delta Well on a Grid

A grid cannot hold a function of zero width, but it can hold a single spike. The lattice problem is exactly solvable, and it previews [§4.4](#44-finite-differences-for-bound-states).

#### A One-Point Potential

On a grid of spacing `h`, `∫V dx ≈ Σ_j V_j h`. A single point carries the area `−α` if

    V_j = −α/h at the point x_j = 0,   V_j = 0 at every other point.

The finite-difference equation of [§2.4.2](02-schrodinger-equation.md#242-exact-and-naive-propagation) (`ħ = m = 1`) at a point `j ≠ 0` reads `−(ψ_{j+1} − 2ψ_j + ψ_{j−1})/(2h²) = Eψ_j`. Try `ψ_j = r^{|j|}` with `0 < r < 1`. Away from the origin this gives

    E = −(r + 1/r − 2)/(2h²),

and at `j = 0`, where both neighbours equal `r`, the spike enters: `−(2r − 2)/(2h²) − α/h = E`. Equating the two and multiplying by `−2h²` gives `r² + 2αhr − 1 = 0`, so `r = √(1 + α²h²) − αh` and `r + 1/r = 2√(1 + α²h²)`:

    E(h) = −(√(1 + α²h²) − 1)/h².

As `h → 0` this tends to `−α²/2`. The program places the spike like this, with a grid point exactly at `x = 0`:

```python
xd, hd = qm.grid(999, 30.0)
vd = np.zeros_like(xd)
vd[np.argmin(np.abs(xd))] = -alpha / hd
ed, psid = qm.eigenstates(qm.fd_hamiltonian(vd, hd), k=2, h=hd)
```

**Example 4.17** (The lattice delta well). The grid's lowest eigenvalues at `h = 0.03` against the lattice formula, and a finite well of half-width `10⁻⁶` with the same area:

```text
--- Example 4.17: The lattice delta well
h = 0.03, V = -alpha/h = -33.3333 at x = 0 only
  FD ground state E = -0.49988755; lattice closed form -0.49988755; continuum -0.5
  next eigenvalue +0.02193 (positive: a box state)
  finite well a = 1e-6, V0 = alpha/(2a): 1 bound state, E = -0.499999
```

The grid equals the lattice formula to all printed digits, `1.1 × 10⁻⁴` above `−0.5`. The next eigenvalue is positive: the lattice delta well, too, binds exactly one state, and the rest of the spectrum belongs to the box ([§4.4.3](#443-the-box-around-the-well)). The program also checks that the eigenvector decays as `r^{|j|}`.

#### Second-Order Convergence

With `√(1 + u) − 1 = u/2 − u²/8 + u³/16 − …` and `u = α²h²`,

    E(h) = −α²/2 + α⁴h²/8 − α⁶h⁴/16 + …,

a positive, second-order error with coefficient `α⁴/8`.

**Example 4.18** (Lattice error alpha^4 h^2/8). Four grids:

```text
--- Example 4.18: Lattice error alpha^4 h^2/8
   h       E(h)            E(h) + 1/2      (E(h) + 1/2)/h^2
  0.20    -0.49509757    4.902432e-03    0.122561
  0.10    -0.49875621    1.243789e-03    0.124379
  0.05    -0.49968789    3.121100e-04    0.124844
  0.03    -0.49988755    1.124494e-04    0.124944
```

The error over `h²` tends to `1/8`, approached as the next term `−α⁶h²/16` predicts. Compare the step of the finite well in [§4.4.2](#442-convergence-and-the-edge-of-a-step). The delta function is the most singular potential in this chapter, yet the grid treats it at second order, because the spike sits exactly on a grid point with exactly the right area. A naively sampled step is much milder, yet converges only at first order, because its edge becomes uncertain by a fraction of `h`.

#### Exercises

**Exercise 4.19.** Derive `r² + 2αhr − 1 = 0` and `E(h)` from the lattice equations, and compare `r` at `h = 0.03` with `e^{−κh}`.

<details><summary>Answer</summary>

The working is in the text. At `α = 1`, `h = 0.03`, `r = 0.9704499` against `e^{−0.03} = 0.9704455`: the lattice state decays slightly more slowly, consistent with its slightly weaker binding.

</details>

**Exercise 4.20.** Why is the spike `−α/h` and not `−α`? What would a spike of fixed height `−α` give as `h → 0`?

<details><summary>Answer</summary>

The grid's area of the spike is `V_j h` at its one point, which must be `−α`. A spike of height `−α` has area `−αh`: a well of strength `αh` with energy `−(αh)²/2`, which vanishes under refinement.

</details>

## 4.4 Finite Differences for Bound States

Root finding works because the finite well can be solved by hand on each piece. Most potentials cannot. The finite-difference method of [§2.4.2](02-schrodinger-equation.md#242-exact-and-naive-propagation) turns any one-dimensional Hamiltonian into a matrix, and the finite well, where root finding supplies exact answers, shows what the grid gets right and what it needs help with.

| | Root finding (`finite_well_energies`) | Grid (`finite_well_fd_energies`) |
|---|---|---|
| Works for | wells solvable on each piece | any potential `V(x)` |
| Domain | the whole line, exact tails | a box with walls at `±L/2` |
| Accuracy | round-off | `O(h²)` plus a box error |
| Output | bound energies only | energies and wave functions, bound or not |

### 4.4.1 The Grid Hamiltonian in a Box

The grid replaces `ψ″` by a difference of neighbouring values, and `Hψ = Eψ` by a matrix eigenvalue problem.

#### The Matrix and Its Solver

`qm.grid(n, length)` places `n` interior points with spacing `h = length/(n + 1)` in `[−L/2, L/2]`; the walls, where `ψ = 0`, lie one step beyond the end points. The three-point formula `ψ″(x_j) ≈ (ψ_{j+1} − 2ψ_j + ψ_{j−1})/h²` makes `H` symmetric and tridiagonal, with diagonal `ħ²/(mh²) + V_j` and off-diagonals `−ħ²/(2mh²)`. `qm.fd_hamiltonian` builds it densely; for the finite well the module passes only the two diagonals to LAPACK:

```python
def _fd_lowest_levels(potential, h, k=None, mass=1.0, hbar=1.0, vectors=False):
    v = np.asarray(potential, dtype=float)
    t = hbar**2 / (2 * mass * h**2)
    select, rng = ("a", None) if k is None else ("i", (0, k - 1))
    return linalg.eigh_tridiagonal(v + 2 * t, np.full(v.size - 1, -t), eigvals_only=not vectors,
                                   select=select, select_range=rng)
```

With `select="i"`, `eigh_tridiagonal` returns the lowest `k` eigenvalues at a cost proportional to `n·k`, instead of the `n³` of a dense diagonalization (Exercise 4.23). Each row has a picture: its kinetic part is `(ħ²/mh²)[ψ_j − ½(ψ_{j−1} + ψ_{j+1})]`, the amount by which `ψ_j` sticks out above its neighbours' average. Think of beads on a string, where only bends cost energy; `V_jψ_j` is a local price for being at `x_j`.

**Example 4.19** (The free box on a grid). First a test whose exact answer is known both on the lattice and in the continuum: the free box `L = 1` on 99 points, whose lattice eigenvalues are `(1 − cos kπh)/h²` (the computational-physics book derives this in its §11.2.1):

```text
--- Example 4.19: The free box on a grid
L = 1, n = 99 interior points, h = 0.01
  E_1: FD 4.9343963   lattice (1 - cos k pi h)/h^2 4.9343963   exact 4.9348022   error -4.059e-04
  E_2: FD 19.7327157   lattice (1 - cos k pi h)/h^2 19.7327157   exact 19.7392088   error -6.493e-03
  E_3: FD 44.3803540   lattice (1 - cos k pi h)/h^2 44.3803540   exact 44.4132198   error -3.287e-02
```

The matrix eigenvalues equal the lattice formula, so the whole difference from `k²π²/2` is the discretization, `−π⁴h²k⁴/24` to leading order (Exercise 4.21), and every level lies *below* the exact one. Finite differences are not variational: they do not minimize the true energy over trial functions, which would give upper bounds, but replace each wave's kinetic energy by a smaller one. Like a polygon inscribed in a circle, which always falls short of the circumference, the grid always sees too little curvature in a sine.

#### The Finite Well on the Grid

The potential array comes from `qm.finite_well_potential`:

```python
def finite_well_potential(x, a, v0, edge_average=True):
    x = np.asarray(x, dtype=float)
    v = np.where(np.abs(x) < a, -v0, 0.0)
    if edge_average:
        on_edge = np.isclose(np.abs(x), a, rtol=0, atol=1e-9 * max(a, 1.0))
        v[on_edge] = -v0 / 2
    return v
```

A point exactly on an edge gets the average `−V₀/2`, for a reason [§4.4.2](#442-convergence-and-the-edge-of-a-step) explains. `qm.finite_well_fd_energies(a, v0, box_length, n, k)` combines the two and returns the lowest `k` eigenvalues and `h`.

**Example 4.20** (Six negative eigenvalues). The standard well in a box `L = 10` on 999 points, so `h = 0.01` with points exactly at `x = ±1`:

```text
--- Example 4.20: Six negative eigenvalues
box L = 10, h = 0.01 (999 points): 6 negative eigenvalues
level   root finding    FD h = 0.01    FD - root     kinetic      edge         sum
  0    -31.02633712    -31.026181    +1.56e-04   -7.07e-05   +2.27e-04   +1.56e-04
  1    -28.11937471    -28.118955    +4.20e-04   -4.35e-04   +8.56e-04   +4.20e-04
  2    -23.32709173    -23.326894    +1.97e-04   -1.52e-03   +1.72e-03   +1.98e-04
  3    -16.75681466    -16.758236    -1.42e-03   -3.93e-03   +2.51e-03   -1.42e-03
  4     -8.67094412     -8.676300    -5.36e-03   -7.97e-03   +2.61e-03   -5.36e-03
  5     -0.34051732     -0.346837    -6.32e-03   -7.65e-03   +3.94e-04   -7.26e-03
  6         --           +0.304839    (box state)
```

Exactly six eigenvalues are negative, the six bound states. The seventh, `+0.30`, is a standing wave of the box ([§4.4.3](#443-the-box-around-the-well)). The errors range from `1.6 × 10⁻⁴` to `6.3 × 10⁻³` and have *both* signs: levels 0 to 2 lie above the root-finding values, levels 3 to 5 below. Two errors compete, and both can be computed from the exact state (model units):

- *Kinetic.* The three-point formula sees `ψ″ + h²ψ⁗/12` ([§4.4.2](#442-convergence-and-the-edge-of-a-step)), so the grid's kinetic energy is off by `−(h²/24)∫ψψ⁗ dx = −(h²/24)∫(ψ″)² dx`, after two integrations by parts whose edge terms cancel (`ψ″` and `ψ‴` jump there by `2V₀ψ` and `2V₀ψ′`). With `ψ″ = 2(V − E)ψ` this is `−(h²/6)[(E + V₀)²P_in + E²P_out]`, where `P_in` and `P_out` are the probabilities inside and outside: always negative, as for the free box, and largest for states that oscillate fast.
- *Edge.* With the edge points at `−V₀/2`, the grid's potential energy `Σ V_j|ψ_j|²h` is exactly the trapezoid rule for `∫V|ψ|² dx` on the inside piece. The trapezoid rule's leading error is set by the slopes of the integrand at the ends of the piece, `(h²/12)[f′]` (the Euler–Maclaurin formula), and with `f = −V₀ψ²` and `ψ′/ψ = −κ` at the edge it overestimates the potential energy by `(h²/3)V₀κ|ψ(a)|²`: always positive.

Their sum reproduces the measured error to better than 1% for levels 0 to 4. The deep states oscillate slowly, so the edge term wins; higher up the kinetic term wins. For level 5 the remaining `+0.9 × 10⁻³` is a third error, the push of the box walls on its long tail, which [§4.4.3](#443-the-box-around-the-well) computes.

#### Exercises

**Exercise 4.21.** Expand `(1 − cos kπh)/h²` to predict the error of `E₁` in Example 4.19.

<details><summary>Answer</summary>

`1 − cos θ = θ²/2 − θ⁴/24 + …` with `θ = πh` gives `E₁(h) ≈ π²/2 − π⁴h²/24`. The prediction `−4.0587 × 10⁻⁴` matches the actual `−4.0586 × 10⁻⁴`; the difference is the next term, `+π⁶h⁴/720`.

</details>

**Exercise 4.22.** A student argues: "the grid ground state of the finite well lies above the exact one, so the variational principle makes the grid an upper bound." What is wrong?

<details><summary>Answer</summary>

The variational principle bounds the expectation value of the *true* Hamiltonian in a trial state. The grid replaces the Hamiltonian by a different operator, whose eigenvalues obey no bound in either direction. Example 4.20 shows both signs in one spectrum: the kinetic error pushes every level down, the sampling of the step pushes it up, and which wins depends on the state.

</details>

**Exercise 4.23.** Estimate how much cheaper `eigh_tridiagonal` with `k = 8` is than a dense `eigh` for `n = 999`.

<details><summary>Answer</summary>

Dense diagonalization costs of order `n³ ≈ 10⁹` operations. Bisection on a tridiagonal matrix counts the eigenvalues below a trial energy in `O(n)` operations, and about 50 halvings pin each eigenvalue to double precision, so `k` eigenvalues cost of order `50·n·k ≈ 4 × 10⁵`: more than a thousand times less. That is what makes the notebook's scan over dozens of box sizes cheap.

</details>

### 4.4.2 Convergence and the Edge of a Step

A grid result is only as useful as its error estimate. For a smooth potential the error is second order and can be extrapolated away. A step needs one extra precaution.

#### Second Order and Richardson's Extrapolation

Taylor-expand `ψ(x ± h) = ψ ± hψ′ + h²ψ″/2 ± h³ψ‴/6 + h⁴ψ⁗/24 + …`. In `ψ(x + h) + ψ(x − h)` the odd terms cancel, so

    (ψ_{j+1} − 2ψ_j + ψ_{j−1})/h² = ψ″ + h²ψ⁗/12 + O(h⁴).

For a smooth potential the eigenvalues inherit this *truncation error*: `E(h) = E + Ch² + O(h⁴)`, with `C` depending on the state but not on `h`. Halving `h` divides the error by 4, and two grids eliminate `C`:

    E ≈ (4E(h/2) − E(h))/3.

This is *Richardson's extrapolation* (Richardson 1911): knowing the *form* of the error, not just its order, lets two inaccurate answers combine into an accurate one.

**Example 4.21** (Extrapolating the six levels). The standard well in the box `L = 10` at `h = 0.02` and `0.01`:

```text
--- Example 4.21: Extrapolating the six levels
 level   root finding    FD h = 0.02    FD h = 0.01    Richardson     Richardson - root
   0    -31.02633712    -31.025715     -31.026181     -31.026336     +7.0e-07
   1    -28.11937471    -28.117702     -28.118955     -28.119372     +2.4e-06
   2    -23.32709173    -23.326314     -23.326894     -23.327088     +3.8e-06
   3    -16.75681466    -16.762511     -16.758236     -16.756812     +3.0e-06
   4     -8.67094412     -8.692363      -8.676300      -8.670945     -1.1e-06
   5     -0.34051732     -0.369049      -0.346837      -0.339433     +1.1e-03
```

For levels 0 to 4 the extrapolation agrees with root finding to a few `10⁻⁶`, two to four orders of magnitude better than the `h = 0.01` grid, and the program checks that the two grids' errors are in the ratio 4. Level 5 lands at `−0.339433` instead of `−0.340517`, a thousand times worse than its neighbours, and on the wrong side. Richardson removes errors that depend on `h`; this one does not. It is the box wall pressing on the long tail (decay length 1.2), which no refinement of `h` removes, and [§4.4.3](#443-the-box-around-the-well) computes it.

#### Sampling a Step

A grid point exactly on a step faces a question: is `V` there `−V₀` or `0`? The naive rule, `−V₀` only for `|x| < a` strictly, gives it `0`; the module's default gives it `−V₀/2`. It looks like a detail.

**Example 4.22** (Edge-averaged against naive sampling). The ground-state error at three spacings, with the edge point averaged and with `edge_average=False`:

```text
--- Example 4.22: Edge-averaged against naive sampling
   h      error (edge = -V0/2)  ratio    error (naive step)  ratio
   0.04     +2.4538e-03             -     +3.2414e-02            -
   0.02     +6.2171e-04         3.947     +1.6757e-02        1.934
   0.01     +1.5595e-04         3.987     +8.5110e-03        1.969
  at h = 0.01 the naive error is 54.6 times the edge-averaged one
```

With the edge averaged the error ratio approaches 4, second order. With the naive step it approaches 2: *first* order. At `h = 0.01` the naive grid is 54.6 times less accurate at exactly the same cost, and since its error falls only in proportion to `h`, it would need a spacing about 55 times finer to catch up.

#### The Effective Width of a Naive Step

The cause is simple. Each grid point stands for a cell of width `h`, and the potential at the point acts as the potential of the cell. The naive grid fills with `−V₀` the cells of the points from `−a + h` to `a − h`, which reach from `−a + h/2` to `a − h/2`: it has silently narrowed the well to half-width `a − h/2`. Averaging fills the two edge cells halfway and restores the half-width `a`. A narrower well has higher levels, so the naive error is, to first order,

    ΔE₀ ≈ E₀(a − h/2) − E₀(a) ≈ −(dE₀/da)·(h/2).

A carpenter who measures a room by counting whole floor tiles, ignoring the cut tiles at the walls, makes the same mistake: half a tile at each wall, whatever the room, shrinking only as fast as the tiles. Counting each cut tile as a half removes the bias.

**Example 4.23** (Predicting the first-order error). The program differentiates the root-finding energy with respect to `a` numerically, confirms the derivative by implicit differentiation of `z tan z = √(z₀² − z²)`, and compares the naive error with `−(dE₀/da)h/2`:

```text
--- Example 4.23: Predicting the first-order error
dE_0/da = -1.72797 (central difference of finite_well_energies)
   h      naive error    -(dE_0/da) h/2    ratio
  0.040   3.2414e-02      3.4559e-02       0.9379
  0.020   1.6757e-02      1.7280e-02       0.9697
  0.010   8.5110e-03      8.6398e-03       0.9851
  0.005   4.2880e-03      4.3199e-03       0.9926
```

The ratio tends to 1 as `h` shrinks; the remainder is the ordinary second-order error. The first-order error is entirely a misplaced edge, and averaging the edge point is a statement about where the edge is. For a step that falls between grid points, the corresponding cure is to give each cell the *average* of `V` over the cell (Exercise 4.25).

#### Exercises

**Exercise 4.24.** Apply `(4E(h/2) − E(h))/3` to the naive-step ground state at `h = 0.02` and `0.01`. Why does it fail, and what works?

<details><summary>Answer</summary>

The naive error is `C₁h + O(h²)`, so the second-order formula leaves most of it: error `+5.762 × 10⁻³`. The first-order combination `2E(h/2) − E(h)` cancels `C₁h` and gives `+2.653 × 10⁻⁴`. Extrapolation needs the right model of the error, which is why the edge must be fixed first.

</details>

**Exercise 4.25.** Run `qm.finite_well_fd_energies(1.0, 32.0, 10.0, n, k=1)` for `n = 500` and `501`, where no grid point falls on `x = ±1`, and explain the errors.

<details><summary>Answer</summary>

The errors are `+2.722 × 10⁻³` (`h = 0.019960`) and `−1.096 × 10⁻²` (`h = 0.019920`), against `6.2 × 10⁻⁴` for the averaged grid at `h = 0.02`. With no point on the edge, the effective half-width ends wherever the last inside cell ends, anywhere in `(a − h/2, a + h/2)`: an error first order in size and erratic in sign. Put grid points on the edges, or average `V` over each cell.

</details>

### 4.4.3 The Box Around the Well

The Dirichlet walls at `±L/2` force `ψ = 0`, while a true bound state is only exponentially small there. The box is a second, independent source of error, and it does not shrink with `h`.

#### Tails That Must Fit

A bound state's tail must fit between the edge and the wall, a distance `d = L/2 − a`. Since `κ → 0` as `E → 0`, the states near the top of the well, the ones that show the count `⌈2z₀/π⌉`, feel the wall most. A box comfortable for the ground state can squeeze the top state, and a box too small can squeeze it out of the bound spectrum. Think of a drawer: a short ruler fits, a long one must be bent, and bending costs energy.

**Example 4.24** (A box that is too small). The standard well in a box `L = 3`, leaving `0.5` between each edge and the wall, at `h = 0.01`:

```text
--- Example 4.24: A box that is too small
box L = 3 (h = 0.01): 5 negative eigenvalues; level 5 at +0.5771 (true -0.3405)
  level 0 moves by +1.62e-04 from its L = 10 value (decay length 0.127)
box L = 10: level 5 at -0.3468; its decay length 1/kappa = 1.212
level 5 reaches E = 0 when k cot ka = -1/d: d = 0.850, L = 3.700; grid: E_5(3.6) = +0.0361, E_5(3.8) = -0.0501
```

The ground state, decay length `0.127`, moves by `1.6 × 10⁻⁴`. The sixth state, decay length `1.21`, is pushed to `+0.577`, and the grid reports five bound states instead of six.

The box length at which level 5 leaves the bound spectrum can be predicted. At `E = 0` the outside equation is `ψ″ = 0`, so between edge and wall `ψ` is a straight line reaching zero at the wall, with logarithmic derivative `−1/d`. The odd inside solution has `k = √(2mV₀)/ħ` at `E = 0` and logarithmic derivative `k cot ka`, and matching gives `d = −1/(k cot ka) = 0.850`, so `L = 3.70`, which the grid brackets between 3.6 and 3.8. The notebook plots all levels against `L` from 2.4 to 12: the deep levels are flat lines, and level 5 rises steeply as the box shrinks and crosses zero near `L = 3.7`.

#### How Big a Box?

The wall's effect can be computed. Let `ψ` be the exact bound state with energy `E` and `φ` the box state with `E_b`, both real, with `φ(±D) = 0` at `D = L/2`. Multiply the equation for `ψ` by `φ` and that for `φ` by `ψ`, subtract and integrate over the box. The potential terms cancel and the kinetic terms leave a boundary term (`ħ = m = 1`):

    (E_b − E) ∫ ψφ dx = −½[ψ(D)φ′(D) − ψ(−D)φ′(−D)].

Near the wall `φ ≈ B(e^{−κx} − e^{−2κD}e^{κx})`, the combination that vanishes at `D`, with slope `−2κBe^{−κD}` there, while `ψ(D) = Be^{−κD}`. Both walls contribute equally, and with `∫ψφ ≈ 1` and `Be^{−κa} = ψ(a)`,

    E_b − E ≈ (ħ²/m) · 2κ |ψ(a)|² e^{−2κd}.

The shift is the density the free tail would have at the wall, times `2κħ²/m`: always positive, and exponentially small in the margin `d`, at a rate set by the state's own `κ`.

**Example 4.25** (Predicting the wall shift). To isolate the box shift, the program removes the `h` error by Richardson extrapolation (`h = 0.01` and `0.005`) and subtracts the same quantity in a box `L = 40`, which is effectively infinite:

```text
--- Example 4.25: Predicting the wall shift
 L    level   measured shift   2 kappa psi(a)^2 e^(-2 kappa d)   ratio
   4     4      1.1831e-03          1.1823e-03                    1.0006
   5     4      1.8373e-05          1.8373e-05                    1.0000
   6     4      2.8550e-07          2.8551e-07                    1.0000
   8     5      5.4160e-03          5.2219e-03                    1.0372
  10     5      1.0113e-03          1.0024e-03                    1.0089
  12     5      1.9271e-04          1.9241e-04                    1.0016
```

For level 4 the formula is good to a few parts in `10⁴` over shifts from `10⁻³` to `3 × 10⁻⁷`. For level 5 it is good to 4% at `L = 8` and 0.2% at `L = 12`; as a first-order estimate it needs the shift to be small. At `L = 10` it predicts `1.0 × 10⁻³` for level 5 and nothing measurable for the deeper levels, which accounts for Example 4.21. It also says how large a box must be: the margin `d` must be several times `1/(2κ)` of the shallowest state of interest (Exercise 4.26). The oscillator grid of [Chapter 5](05-harmonic-oscillator.md) carries the same kind of wall error, there with a Gaussian tail instead of an exponential one.

#### Bound States or Box States?

The positive eigenvalues are not bound states. At `E > 0` the true solution oscillates outside the well out to infinity: a scattering state of [§6.1.1](06-tunneling.md#611-plane-waves-that-cannot-be-normalized), whose energy can take any positive value. The box quantizes it, as the walls of [§4.1](#41-the-infinite-square-well) quantize a free particle, and its energy, of order `(ħ²/2m)(π/L)²`, changes with the box. That gives a test worth applying to any computed spectrum: move the walls and see which eigenvalues move. A guitar body has resonances of its own that change when the body changes, while the string's pitch belongs to the string. Bound states are the string; box states are the body.

**Example 4.26** (Eigenvalues that move with L). Levels 5, 6 and 7 at `h = 0.01` in boxes of length 10, 20 and 40:

```text
--- Example 4.26: Eigenvalues that move with L
   L     level 5      level 6     level 7     L^2 x level 6
    10   -0.346837   +0.304839   +0.416701    30.484
    20   -0.347795   +0.060659   +0.072778    24.263
    40   -0.347795   +0.013643   +0.014934    21.828
```

Level 5 settles at `−0.347795` once the box is large enough; its remaining difference from `−0.340517` is the `h` error. Levels 6 and 7 fall by factors between 4.4 and 5.7 each time the box doubles, and `L²E₆` changes less and less, as for a particle in a box whose effective length is `L` plus a fixed correction from the well. They are the discretized continuum, a finite sample of the scattering states that [Chapter 6](06-tunneling.md) treats properly.

#### Exercises

**Exercise 4.26.** How large must the box be for the wall shift of level 5 to be `10⁻⁶`? Check on the grid.

<details><summary>Answer</summary>

Solve `2κ|ψ(a)|²e^{−2κd} = 10⁻⁶` with `κ = 0.82525` and `|ψ(a)|² = 0.4473`: `d = ln(2κ|ψ(a)|²/10⁻⁶)/(2κ) = 8.19`, so `L = 2(a + d) = 18.4`. There the extrapolated grid gives `9.764 × 10⁻⁷`, against `9.783 × 10⁻⁷` from the formula. Each further decade of accuracy costs `ln 10/(2κ) = 1.4` in `d`.

</details>

**Exercise 4.27.** In the box `L = 3` the grid has an eigenvalue `+0.5771`. Is it a physical state of the finite well? What happened to the sixth bound state?

<details><summary>Answer</summary>

It is not. As the box shrinks the eigenvalues move continuously; level 5 crosses `E = 0` at `L = 3.70` (Example 4.24), and below that it is a box state whose energy depends on `L`, like the positive eigenvalues of Example 4.26. The bound state still exists in the infinite system; this box is too small to represent it.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Vol. 1, Wiley, 1977.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- L. F. Richardson, *The approximate arithmetical solution by finite differences of physical problems involving differential equations, with an application to the stresses in a masonry dam*, Philosophical Transactions of the Royal Society A, 1911.
- R. P. Brent, *Algorithms for Minimization without Derivatives*, Prentice-Hall, 1973.
