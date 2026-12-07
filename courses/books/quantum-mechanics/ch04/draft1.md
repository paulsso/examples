# Chapter 4 — Square Wells and Bound States

A particle that cannot escape has a discrete set of allowed energies. That one statement covers the colours of quantum dots, the lines of atomic spectra, the levels of a nucleus and the subbands of a semiconductor laser. It also does more than any other to separate quantum from classical mechanics. A marble in a bowl can roll with any energy at all, from rest at the bottom upwards. An electron in a well of the same shape can have only certain energies, and the lowest of them is not at the bottom. This chapter shows where the discreteness comes from in the simplest setting there is: potentials made of flat pieces, the *square wells*.

Square wells are crude models, since no real potential has vertical walls. They earn their place for three reasons. First, the Schrödinger equation can be solved on each flat piece with nothing more than sines, cosines and exponentials, so every step of the argument is visible. Second, they already contain the whole qualitative story of bound states: quantized energies, a zero-point energy, waves that leak into the classically forbidden region, a finite number of levels that grows with the depth of the well, and the fact that in one dimension any attractive well holds at least one state. Third, they are a severe test of numerical methods, because a step in the potential is exactly what a grid handles worst.

The chapter has four parts. Sub chapter 4.1 solves the infinite well and restores the units for an electron in a nanometre box. Sub chapter 4.2 solves the finite well by matching inside and outside solutions, reduces the problem to one dimensionless number `z₀`, counts the bound states and finds them by root finding. Sub chapter 4.3 squeezes the well into a delta function, which binds exactly one state. Sub chapter 4.4 solves the same well a second, independent way, as the eigenvalues of the finite-difference Hamiltonian of Chapter 2, and learns what that method needs: a careful treatment of the step, Richardson's extrapolation, and a box big enough for the tails. After the chapter you will be able to solve any piecewise-constant well by hand, predict how many states it binds, compute its levels to ten digits, and judge which digits of a grid calculation to believe.

Units are `ħ = m = 1` model units in the grid calculations and in most examples, so the equation reads `−½ψ″ + Vψ = Eψ`. Lengths are then in some unit `a` and energies in `ħ²/(ma²)`. SI units and electronvolts appear where an electron is involved, and each example says which. The functions come from the course module `qm.py`, and the notebook `ch04-square-wells.ipynb` draws the figures that this chapter describes in words. The program `book/examples/ch04.py` prints and checks every number quoted below.

## 4.1 The Infinite Square Well

The infinite square well is a particle between two impenetrable walls. It is the first potential for which the time-independent Schrödinger equation of Chapter 2 has to be solved with boundary conditions, and the boundary conditions turn out to be the whole source of quantization.

### 4.1.1 Standing Waves Between Hard Walls

Inside the well the particle is free. All the physics is in the walls, which force the wave function to vanish at both ends.

#### The Boundary-Value Problem

Take `V = 0` for `0 < x < L` and `V = ∞` elsewhere. Outside the well the particle cannot be found at all, because an infinite potential energy would require infinite energy, so `ψ = 0` there. The wave function is continuous (a jump in `ψ` would make `ψ″`, and so the kinetic energy, infinite), and so it must vanish *at* the walls too:

    ψ(0) = 0,   ψ(L) = 0.

Inside, the time-independent equation `−(ħ²/2m)ψ″ = Eψ` reads `ψ″ = −k²ψ` with

    k = √(2mE)/ħ.

This is the equation of simple harmonic motion with `x` in place of time. Its general solution is `ψ = A sin kx + B cos kx`. The left wall gives `ψ(0) = B = 0`. The right wall gives `A sin kL = 0`, and since `A = 0` would leave no particle at all, `sin kL = 0`, so `kL = nπ`. The allowed wave functions and energies are

    ψ_n(x) = √(2/L) sin(nπx/L),   E_n = n²π²ħ²/(2mL²),   n = 1, 2, 3, …

The normalization `√(2/L)` is derived below. Three cases are excluded. The value `n = 0` gives `ψ = 0`, no particle. A negative `n` gives `−ψ_{|n|}`, the same state with a different overall sign, and Chapter 2 showed that a constant factor of modulus one changes no probability. And `E ≤ 0` gives no solution at all: then `ψ″ = +κ²ψ`, whose solutions `sinh κx` and `cosh κx` curve away from the axis and cannot return to zero at `x = L` (Exercise 4.1).

Nothing in the differential equation chose these energies. The equation has a solution for every `E`; what selects a discrete set is the demand that one solution satisfy *two* boundary conditions at once. The left wall fixes the solution up to a factor, and the right wall then accepts only those `E` for which a whole number of half-wavelengths, `λ/2 = π/k`, fits between the walls.

A guitar string makes the same selection. Clamped at both ends, it can vibrate only in shapes `sin(nπx/L)` that fit a whole number of half-wavelengths, which are its harmonics. The shapes of the box states and of the string's harmonics are identical. The difference is in how the *frequency* depends on `n`. For a string, the wave speed is fixed, so the frequency is proportional to `k` and the harmonics are evenly spaced: `f, 2f, 3f, …`. For a quantum particle, the energy is proportional to `k²`, because `E = p²/(2m)` and `p = ħk`. The box's "harmonics" are therefore spaced as `1, 4, 9, 16, …`, and the gaps between them grow.

**Example 4.1** (The box spectrum in model units). In units `ħ = m = 1` and `L = 1`, `qm.infinite_well_energy(n, 1.0)` returns `n²π²/2`. The program prints the first five levels, their ratios to `E₁`, and the gaps:

@@4.1@@

The ratios are the squares 1, 4, 9, 16, 25, and the gaps `E_{n+1} − E_n = (2n + 1)E₁` are 3, 5, 7, 9 times `E₁`. A box is not a musical instrument: its overtones are not harmonic. The function itself is one line, vectorized over `n`:

```python
def infinite_well_energy(n, length, mass=1.0, hbar=1.0):
    n = np.asarray(n, dtype=float)
    return n**2 * np.pi**2 * hbar**2 / (2 * mass * length**2)
```

#### Normalization, Orthogonality and Nodes

The Born rule of Chapter 2 requires `∫|ψ|² dx = 1`. With `sin² θ = (1 − cos 2θ)/2`, the integral of `sin²(nπx/L)` over `[0, L]` is `L/2`, because the cosine integrates to zero over a whole number of periods. Hence the factor `√(2/L)`.

Two different box states are *orthogonal*: the product-to-sum identity `2 sin α sin β = cos(α − β) − cos(α + β)` turns `∫ψ_m ψ_n dx` into two cosine integrals over whole periods, which vanish for `m ≠ n`. So

    ∫₀ᴸ ψ_m(x) ψ_n(x) dx = δ_mn.

This is not a special property of sines. Chapter 3 showed that the eigenfunctions of a Hermitian operator with distinct eigenvalues are orthogonal, and the Hamiltonian is Hermitian. Physically, orthogonal states are states that one measurement can tell apart with certainty: a particle known to be in `ψ₂` is never found with energy `E₁`. The box states are also *complete*. Any wave function in the box that vanishes at the walls can be expanded as `ψ = Σ c_n ψ_n`, which is the Fourier sine series. Chapter 2's rule for time evolution then applies directly: each term turns with its own phase `e^{−iE_n t/ħ}`.

The state `ψ_n` has `n − 1` *nodes*, interior points where it crosses zero. Each extra node adds one half-wavelength, and so more curvature. The kinetic energy is `−(ħ²/2m)∫ψψ″ dx = (ħ²/2m)∫(ψ′)² dx`, which is large when `ψ` bends sharply and often. The ground state is the smoothest function that fits, a single arch, and each higher state buys its extra nodes with extra energy. This "more nodes, more energy" rule holds for every one-dimensional potential, as the finite well below confirms.

**Example 4.2** (Orthonormal sines and their nodes). The program integrates `ψ_m ψ_n` over `[0, 1]` with the trapezoid rule on 20001 points. It then builds the finite-difference Hamiltonian of a free box with 199 interior points (Sub chapter 4.4 explains the matrix), takes its four lowest eigenvectors from `qm.eigenstates`, counts their sign changes, and overlaps each with the exact sine:

@@4.2@@

The overlap matrix is the identity to six decimals. The grid eigenvectors have 0, 1, 2 and 3 nodes and are the sampled sines exactly, a property of the free box that the computational-physics book proves in its §11.2.1. The notebook draws these states as arches, each with one more hump than the last.

#### Zero-Point Energy and Uncertainty

The lowest energy is `E₁ = π²ħ²/(2mL²)`, not zero, although the potential inside is zero. A classical particle in a box can lie still on the floor. A quantum particle cannot, and Chapter 3 gives the reason: a particle confined to a length `L` has a position spread `Δx` no larger than about `L`, so its momentum spread is at least `ħ/(2Δx)`, and a momentum spread costs kinetic energy. The minimum energy that confinement forces on a particle is its *zero-point energy*.

The bound can be made precise. For any state, `⟨p²⟩ = Δp² + ⟨p⟩² ≥ Δp²`, and `Δp ≥ ħ/(2Δx)` by the uncertainty relation, so

    E = ⟨p²⟩/(2m) ≥ ħ²/(8mΔx²).

Inside a box of length `L`, no distribution has a standard deviation larger than `L/2` (the extreme is half the probability at each wall), so every state has `E ≥ ħ²/(2mL²)`. That is a rigorous floor, though a loose one: `E₁` is `π²` times larger. A sharper comparison uses the actual `Δx` of the ground state.

**Example 4.3** (The ground state against the uncertainty bound). For `ψ₁` on `[0, 1]` the program computes `⟨x⟩`, `Δx` and `Δp = √⟨p²⟩` (with `⟨p²⟩ = ħ²∫(ψ′)² dx`) by quadrature:

@@4.3@@

The spreads are `Δx = L√(1/12 − 1/(2π²)) = 0.18076 L` and `Δp = πħ/L`, as Chapter 3 derived, and their product `0.5679ħ` exceeds `ħ/2` by 13.6%. The floor `ħ²/(8mΔx²)` evaluated with this `Δx` is `3.8258`, and `E₁ = 4.9348` sits a factor 1.29 above it. That factor is `(0.5679/0.5)²`, the squared excess of the uncertainty product. Only a Gaussian saturates the bound, and a state that must vanish at two walls cannot be a Gaussian.

The zero-point energy has visible consequences. Helium stays liquid at atmospheric pressure down to absolute zero because the zero-point motion of its light atoms outweighs the weak attraction that would lock them into a crystal. The oscillator of [Chapter 5](05-harmonic-oscillator.md) has its own zero-point energy `ħω/2`, and that of the electromagnetic field is measurable as the Casimir force.

#### Exercises

**Exercise 4.1.** Show that the infinite well has no state with `E ≤ 0`.

<details><summary>Answer</summary>

For `E = 0`, `ψ″ = 0` gives `ψ = A + Bx`; `ψ(0) = 0` forces `A = 0` and `ψ(L) = 0` forces `B = 0`. For `E < 0`, `ψ″ = κ²ψ` with `κ = √(−2mE)/ħ`, so `ψ = A sinh κx + B cosh κx`. The left wall gives `B = 0`, and `sinh κL > 0` then forces `A = 0`. Geometrically, where `ψ″/ψ > 0` the function curves away from the axis and cannot come back to zero.

</details>

**Exercise 4.2.** Show that `Δx_n = L√(1/12 − 1/(2n²π²))` for the box state `ψ_n`, and evaluate it for `n = 2`. What is the limit for large `n`, and what classical distribution has that spread?

<details><summary>Answer</summary>

By symmetry `⟨x⟩ = L/2`. With `sin² = (1 − cos)/2`, `⟨x²⟩ = L²/3 − (1/L)∫₀ᴸ x² cos(2nπx/L) dx = L²/3 − L²/(2n²π²)`, after two integrations by parts. Subtracting `L²/4` gives the result, `Δx₂ = 0.26583 L`. For large `n` it tends to `L/√12`, the spread of a uniform distribution on `[0, L]`, which is the classical density of a particle bouncing between the walls at constant speed.

</details>

**Exercise 4.3.** A particle starts in `ψ = (ψ₁ + ψ₂)/√2`. Show that `⟨x⟩(t) = L/2 − (16L/(9π²)) cos ωt` with `ω = (E₂ − E₁)/ħ`, and give the amplitude and the period in units `ħ = m = L = 1`.

<details><summary>Answer</summary>

Each term evolves with its phase, so `⟨x⟩ = ½(x₁₁ + x₂₂) + x₁₂ cos ωt` with `x_mn = ∫ψ_m x ψ_n dx`. Here `x₁₁ = x₂₂ = L/2` and `x₁₂ = −16L/(9π²) = −0.180127 L` (product-to-sum and one integration by parts). The amplitude is `0.18013 L`, and the period `2πħ/(E₂ − E₁) = 4mL²/(3πħ) = 0.42441`. The packet sloshes from wall to wall at the Bohr frequency of Chapter 2.

</details>

### 4.1.2 Electrons in Nanometre Boxes

The model-unit formula becomes physics once the constants are put back. For an electron the natural scale of a box level is a fraction of an electronvolt per square nanometre, which is why nanometre structures have spectra in the visible and the infrared.

#### Restoring the Units

In model units the box levels are `n²π²/2` in units of `ħ²/(mL²)`. That combination is the only energy that can be formed from `ħ`, `m` and `L`, so every level of every box must be a pure number times it. To put the units back, compute it once. A convenient route avoids small SI exponents: with `ħc = 197.327 eV nm` and the electron rest energy `mc² = 510 999 eV`,

    ħ²/m = (ħc)²/(mc²) = 0.0762 eV nm².

Divide by `L²` in nm² and the unit is in eV. Written with Planck's constant `h = 2πħ`, the ground level takes the textbook form `E₁ = h²/(8mL²)`.

**Example 4.4** (An electron in a 1 nm box). The program calls `qm.infinite_well_energy(1, 1e-9, mass=qm.M_E, hbar=qm.HBAR)`, converts the result from joules to electronvolts, and compares it with `h²/(8mL²)`. It also checks the energy unit against `(ħc)²/(mc²)` taken from the CODATA constants in eV and fm:

@@4.4@@

An electron in a 1 nm box has `E₁ = 0.37603 eV`. Higher levels follow as `n²E₁`: 1.50 eV, 3.38 eV. Any model-unit number in this chapter converts to an electron in a box of size 1 nm by multiplying by `0.0762 eV`.

The scaling `E ∝ 1/(mL²)` is the quantitative form of "small things are quantum". Halve the box and every level rises fourfold. Replace the electron by a proton, 1836 times heavier, and the levels fall by the same factor, to `2.05 × 10⁻⁴ eV`, as the last line of the output shows.

#### Size Tunes the Colour

An electron that drops from `ψ₂` to `ψ₁` gives its energy `E₂ − E₁ = 3E₁` to a photon of wavelength `λ = hc/(3E₁) = 8mcL²/(3h)`. The colour depends on the *size* of the box, not on any property of a material. That is the principle of the semiconductor *quantum dot*: crystals of the same compound, a few nanometres across, glow blue when small and red when larger. In conjugated dye molecules the electrons move almost freely along a chain of carbon atoms, and the "free-electron model" treats the chain as a one-dimensional box. Longer chains absorb at longer wavelengths.

Two cautions keep the model honest. A real dot or dye holds many electrons, which fill the lowest levels in pairs (Chapter 12 explains why), so the absorption is from the highest filled level to the lowest empty one, not from `n = 1` to `n = 2`. And an electron inside a semiconductor moves with an *effective mass* smaller than `m_e`, which raises the levels. The single-electron box gets the scale and the `1/L²` trend right, not the details.

Quantization is visible only when the level spacing beats the thermal energy `k_BT`, which is `25.85 meV` at room temperature. Below that, collisions and thermal radiation spread the particle over so many levels that they blur into a continuum.

**Example 4.5** (Absorption wavelengths and the thermal limit). The program computes `E₁`, the gap `E₂ − E₁` and the wavelength of the `1 → 2` absorption for three box sizes, checks `λ` against `8mcL²/(3h)` and `E₁` against `0.37603 eV/L²`, and finds the size at which the gap equals `k_BT` at 300 K:

@@4.5@@

A box of 0.5 nm absorbs in the ultraviolet at 275 nm, one of 0.7 nm in the green at 539 nm, and one of 2 nm in the mid-infrared at 4.4 μm. Only boxes smaller than about 6.6 nm have a first gap larger than `k_BT` at room temperature, which is why quantum-size effects in electronics are a nanometre business.

#### Exercises

**Exercise 4.4.** An electron in a 1 nm infinite well drops from `n = 2` to `n = 1`. What wavelength is emitted?

<details><summary>Answer</summary>

`E₂ − E₁ = 3E₁ = 1.12809 eV`, so `λ = hc/(3E₁) = 8mcL²/(3h) = 1099.1 nm`, in the near infrared.

</details>

**Exercise 4.5.** An electron is in a box 1 cm wide. Compute `E₁`, the quantum number `n` at which `E_n` equals `k_BT` at 300 K, and the relative spacing of neighbouring levels there.

<details><summary>Answer</summary>

`E₁ = 0.37603 eV × (10⁻⁹/10⁻²)² = 3.7603 × 10⁻¹⁵ eV`. Then `n = √(k_BT/E₁) = 2.622 × 10⁶`, and the relative spacing `(E_{n+1} − E_n)/E_n ≈ 2/n = 7.6 × 10⁻⁷`. The levels form a continuum for every practical purpose: a macroscopic box shows no quantization.

</details>

**Exercise 4.6.** Show that the level spacing `E_{n+1} − E_n` grows with `n` but the *relative* spacing tends to zero. Why is this the correspondence principle at work?

<details><summary>Answer</summary>

`E_{n+1} − E_n = (2n + 1)E₁` grows linearly, while `(2n + 1)/n² → 0`. At large `n` the allowed energies are dense on the scale of the energy itself, so a measurement of finite resolution cannot tell them from a continuum, and Exercise 4.2 showed that the probability density approaches the uniform classical one. Classical mechanics re-emerges at large quantum numbers.

</details>

## 4.2 The Finite Square Well

Real walls are never infinite. An electron in a thin layer of one semiconductor between two layers of another, or a neutron in a nucleus, sees a well of finite depth. A finite well changes three things: the wave leaks into the walls, the number of bound states becomes finite, and the energies are no longer given by a formula but by a transcendental equation that must be solved numerically.

### 4.2.1 Inside, Outside and the Matching Conditions

The finite well is solved by solving the equation separately in each region where `V` is constant, and then joining the pieces.

#### Classically Allowed and Forbidden Regions

Let `V = −V₀` for `|x| < a` and `V = 0` outside, with `V₀ > 0`. The well has width `2a`, and `a` is its *half-width*; the course uses this convention throughout. A *bound state* is a normalizable solution, one with `∫|ψ|² dx` finite, and its energy lies between the bottom of the well and the potential outside: `−V₀ < E < 0`.

In each region the equation `ψ″ = (2m/ħ²)(V − E)ψ` has constant coefficients, and the sign of `V − E` decides the character of the solution.

- **Inside** (`|x| < a`), `E − V = E + V₀ > 0`. The kinetic energy is positive and the solution oscillates, `ψ″ = −k²ψ`, with `k = √(2m(E + V₀))/ħ`. This is the *classically allowed* region.
- **Outside** (`|x| > a`), `E − V = E < 0`. A classical particle would need negative kinetic energy to be there; the region is *classically forbidden*. The solution is exponential, `ψ″ = κ²ψ`, with `κ = √(−2mE)/ħ`, so `ψ = C e^{−κ|x|} + D e^{κ|x|}`.

The growing exponential must go: `D = 0`, or the state cannot be normalized. The wave function therefore decays outside as `e^{−κ|x|}`, with a *decay length* `1/κ`. The two wavenumbers are tied together, since `k² + κ² = 2mV₀/ħ²`: a state deep in the well oscillates slowly inside and dies quickly outside, and a state near the top oscillates fast inside and decays slowly outside.

The two other ranges of `E` give no bound state. For `E < −V₀` the solution is exponential everywhere and cannot decay on both sides (Exercise 4.7). For `E > 0` it oscillates outside too, and is not normalizable; those are the scattering states of Chapter 6.

The decaying tail has an exact optical counterpart. When light in glass meets the glass–air surface beyond the critical angle, it is totally reflected, but an *evanescent* field still reaches a fraction of a wavelength into the air, decaying exponentially. Bring a second piece of glass within that distance and some of the light crosses the gap: *frustrated total internal reflection*. The tail of a bound state is the same evanescent wave, and Chapter 6 makes the second piece of glass into a tunnelling barrier.

**Example 4.6** (Wavenumbers and decay lengths). The chapter's standard well has `a = 1` and `V₀ = 32` in units `ħ = m = 1`. Taking the energies of its lowest and highest bound states from root finding (Section 4.2.3), the program computes `k`, `κ` and `1/κ`:

@@4.6@@

The ground state decays within `0.127`, an eighth of the half-width. The top state has a decay length of `1.21`, larger than the half-width itself. Inside, the ground state's wavelength is `4.50`, so a quarter wavelength, `1.13`, is longer than `a`: the cosine has not fallen to zero when it reaches the edge, and the tail takes over from a nonzero value.

#### Parity and the Matching Conditions

The pieces must be joined at `x = ±a`. Two conditions hold at a finite step. First, `ψ` is continuous. Second, `ψ′` is continuous. To see the second, integrate `ψ″ = (2m/ħ²)(V − E)ψ` over a short interval `[a − ε, a + ε]`:

    ψ′(a + ε) − ψ′(a − ε) = (2m/ħ²) ∫ (V − E)ψ dx.

The integrand is bounded, because `V` is finite, so the integral vanishes as `ε → 0`, and `ψ′` has no jump. A finite step in `V` makes a jump in `ψ″`, a corner in nothing. At an infinite wall the argument fails, which is why the box states of Sub chapter 4.1 have kinks at the walls, and the delta well of Sub chapter 4.3 shows what an infinitely strong but infinitely thin step does.

The well is symmetric, `V(−x) = V(x)`, which halves the work. If `ψ(x)` solves the equation, so does `ψ(−x)`, with the same energy. In one dimension a bound state is *nondegenerate*: two decaying solutions with the same `E` have a Wronskian `ψ₁ψ₂′ − ψ₂ψ₁′` that is constant and vanishes at infinity, so it vanishes everywhere and the two are proportional. Hence `ψ(−x) = cψ(x)`, and applying the reflection twice gives `c² = 1`. Every bound state is either *even* or *odd*:

- even: `ψ = A cos kx` inside, `ψ = B e^{−κ|x|}` outside;
- odd: `ψ = A sin kx` inside, `ψ = ±B e^{−κ|x|}` outside (sign of `x`).

By symmetry it is enough to match at `x = a`. For an even state, continuity of `ψ` and `ψ′` gives

    A cos ka = B e^{−κa},   −kA sin ka = −κB e^{−κa}.

Dividing the second by the first removes both amplitudes:

    even:   k tan ka = κ.

The same steps with `sin` inside give

    odd:   −k cot ka = κ.

The quantity that is matched is the *logarithmic derivative* `ψ′/ψ`, the fractional slope. It does not care about normalization, so the amplitudes drop out, and it must equal `−κ` at the edge because that is the fractional slope of `e^{−κx}`. The inside solution must arrive at `x = a` bending downward at exactly the rate the outside exponential needs. That can happen only at special energies, because `k` and `κ` are both fixed by `E`. Here is the quantization of the finite well: not a whole number of half-wavelengths, but an exact fit between an oscillation and a decay.

**Example 4.7** (Logarithmic derivatives at the edge). For each of the six bound states of the standard well, the program evaluates `ψ′/ψ` of the inside solution at `x = a`, which is `−k tan ka` for even states and `k cot ka` for odd ones, and compares it with `−κ`:

@@4.7@@

The two sides agree to round-off for every level. Even and odd states alternate as the energy rises, as the node count requires: the ground state is even with no node, the next is odd with one node at the centre, and so on.

#### Probability in the Forbidden Region

The tail outside the well is not a numerical nuisance; it carries probability. The chance of finding the particle at `|x| > a` is the outside integral of `|ψ|²` divided by the total. For an even state, with `A = 1` and `B e^{−κa} = cos ka`,

    inside:  ∫_{−a}^{a} cos² kx dx = a + sin(2ka)/(2k),
    outside: 2∫_a^∞ cos²(ka) e^{−2κ(x − a)} dx = cos²(ka)/κ.

For an odd state `cos` becomes `sin` and the inside integral becomes `a − sin(2ka)/(2k)`.

A particle found outside has, in a classical reckoning, negative kinetic energy. There is no contradiction. A measurement that locates the particle in the tail confines it to a region smaller than about `1/κ`, and by the uncertainty relation that gives it a momentum spread, and a kinetic energy, large enough to pay for the visit. Energy and position are not sharp together, and "the kinetic energy at the point `x`" is not an observable.

**Example 4.8** (How much of each state lies outside). The program evaluates the closed form for four levels and compares it with the eigenvectors of the grid Hamiltonian of Sub chapter 4.4 (`h = 0.01`, box `L = 10`, edge points counted half):

@@4.8@@

The ground state spends 0.34% of its probability outside, level 4 already 14%, and the top state, level 5, *more than half*: a particle in it is more likely to be found in the forbidden region than in the well. The grid agrees to `10⁻⁴` for the deep states. For level 5 it gives `0.536` instead of `0.542`, because the box walls at `±5` cut off the far end of its long tail. Section 4.4.3 measures that effect.

#### Exercises

**Exercise 4.7.** Show that the finite well has no bound state with `E < −V₀`.

<details><summary>Answer</summary>

Then `V − E > 0` everywhere, so `ψ″/ψ > 0`: wherever `ψ > 0` it curves upward, and wherever `ψ < 0` downward. Start at large negative `x` with a decaying solution, positive and rising. It keeps curving away from zero and can never turn round to decay at large positive `x`. The energy of a bound state lies above the minimum of the potential, a general rule.

</details>

**Exercise 4.8.** Show that `ψ′` is continuous at a finite step and explain why the argument fails at an infinite wall.

<details><summary>Answer</summary>

Integrate the equation across `[a − ε, a + ε]`: the jump of `ψ′` equals `(2m/ħ²)∫(V − E)ψ dx`, which tends to zero when `V` and `ψ` are bounded. At an infinite wall `Vψ` is of the form `∞ · 0` and the integral need not vanish; indeed the box states jump from slope `√(2/L)·π/L` to zero at the wall.

</details>

**Exercise 4.9.** Derive the probability outside for an odd state and evaluate it for level 2 of the standard well, an even state with `E = −23.32709173`.

<details><summary>Answer</summary>

For an odd state the inside integral is `∫_{−a}^{a} sin² kx dx = a − sin(2ka)/(2k)` and the outside one `sin²(ka)/κ`. Level 2 is even, with `k = 4.16483` and `κ = 6.83039`, and the even formulas give `P(|x| > a) = 0.03461`, which the grid eigenvector confirms. The fractions grow steadily with the level: 0.34%, 1.4%, 3.5%, 7%, 14%, 54%.

</details>

### 4.2.2 The Dimensionless Problem and Its Graphical Solution

The matching conditions contain `a`, `V₀`, `m`, `ħ` and the unknown `E`. A change of variables shows that only one combination of the parameters matters, and turns the equations into a picture.

#### One Number Decides: z₀

Multiply the conditions by `a` and introduce

    z = ka = a√(2m(E + V₀))/ħ,   z₀ = a√(2mV₀)/ħ,   (κa)² = z₀² − z².

The last relation is `k² + κ² = 2mV₀/ħ²` multiplied by `a²`. The conditions become

    even:  z tan z = √(z₀² − z²),     odd:  −z cot z = √(z₀² − z²).

Everything about the well is now in the single number `z₀`, the *strength* of the well. It combines depth and width in the form `a√V₀`: a well twice as wide and a quarter as deep has the same `z₀`, the same roots `z`, and the same energies measured in units of the depth, since `E/V₀ = z²/z₀² − 1`. Physically, `z₀` measures how many radians of phase a particle with kinetic energy `V₀` accumulates across the half-width: it is a ratio of the well's size to the wavelength of the fastest particle the well can hold. `qm.finite_well_z0(a, v0)` returns it.

**Example 4.9** (Three wells with z0 = 8). The standard well (`a = 1`, `V₀ = 32`) has `z₀ = 8`. So does the well `a = 2`, `V₀ = 8`, and so does an electron in a well of half-width 0.5 nm (width 1 nm) and depth `V₀ = z₀²ħ²/(2ma²)`. The program solves all three with `qm.finite_well_energies` and divides each spectrum by its depth:

@@4.9@@

The three rows of `E/V₀` agree in every digit. The electron well is 9.7536 eV deep and its levels run from −9.4568 eV to −0.1038 eV. The model-unit calculation of this chapter is therefore also a calculation for an electron in a 1 nm well about 10 eV deep, and Exercise 4.10 makes that connection for a depth of exactly 10 eV.

#### Branches and the Quarter Circle

The dimensionless equations can be solved with a pencil. Plot the right-hand side `√(z₀² − z²)` against `z`: it is a quarter circle of radius `z₀`, falling from `z₀` at `z = 0` to zero at `z = z₀`. On the same axes plot the left-hand sides, and look for crossings. The notebook draws exactly this figure, with the six roots of the standard well marked as dots.

The left-hand sides have a simple structure. `z tan z` is zero at `z = 0`, rises to `+∞` at `π/2`, is negative on `(π/2, π)`, then rises again from zero at `π` to `+∞` at `3π/2`, and so on. `−z cot z` is negative on `(0, π/2)`, rises from zero at `π/2` to `+∞` at `π`, is negative on `(π, 3π/2)`, and so on. Since the right-hand side is positive, only the positive parts matter, and they tile the axis in turn: on the interval

    [kπ/2, (k + 1)π/2],   k = 0, 1, 2, …,

the even function `z tan z` provides a rising *branch* for even `k`, and the odd function `−z cot z` for odd `k`. Each branch starts at zero and rises without bound. The quarter circle falls. So a branch whose left end `kπ/2` lies below `z₀` meets the circle exactly once: at its left end the branch (0) is below the circle (positive), and further right either the branch has gone to infinity or the circle has fallen to zero at `z₀`. A branch that starts beyond `z₀` meets nothing. The roots come in order of energy, and they alternate even, odd, even, odd: the `k`-th root has `k` nodes.

**Example 4.10** (The six roots on their branches). For `z₀ = 8` the program lists each root `z_k`, the branch it lies on, its parity, the energy `E_k = z_k²/(2a²) − V₀`, and the residual of its equation:

@@4.10@@

Each root lies on its own branch, and each residual is at the level of round-off. Since `5π/2 = 7.854` and `3π = 9.425`, the sixth branch starts below `z₀ = 8` but is cut off at `z₀`. Its root, `z₅ = 7.957`, crowds against the end of the circle, which is why level 5 is bound by only `0.34` out of a depth of 32.

#### Counting Bound States

Branch `k` holds a root exactly when `kπ/2 < z₀`. Counting the integers `k ≥ 0` that satisfy this gives

    N = ⌈2z₀/π⌉,

where `⌈y⌉` is the smallest integer not less than `y`. A new bound state appears each time `z₀` passes a multiple of `π/2`, that is, each time the depth passes `V₀ = (nπ/2)²ħ²/(2ma²)`. At the moment of its appearance the new state sits exactly at `E = 0`, with `κ = 0` and an infinitely long tail; as the well deepens it sinks and its tail contracts.

The first branch starts at `z = 0`, below every `z₀ > 0`. **In one dimension every attractive well binds at least one state, however shallow or narrow.** This is not true in three dimensions, as Exercise 4.12 shows, and the difference matters: the deuteron, the bound state of a proton and a neutron, is so weakly bound that it has no excited state at all, and a slightly weaker nuclear force would not bind it.

**Example 4.11** (The staircase ceil(2 z0/pi)). The program counts the roots that `qm.finite_well_energies` finds for wells of strength `z₀` straddling the first thresholds (`a = z₀` with `V₀ = ½` makes the strength equal to `a`), and compares the count with `qm.finite_well_bound_count`:

@@4.11@@

The count is a staircase that steps up by one at `z₀ = π/2 = 1.571`, `π = 3.142`, `3π/2`, …, and it is 1, never 0, for the feeble well `z₀ = 0.05`. The notebook plots the staircase together with `⌈2z₀/π⌉` over `0 < z₀ < 12`, and the two curves coincide.

#### Exercises

**Exercise 4.10.** How many bound states does an electron have in a well 10 eV deep and 1 nm wide?

<details><summary>Answer</summary>

The half-width is `a = 0.5 nm`, so `z₀ = a√(2mV₀)/ħ = 0.5 nm × √(2 mc² V₀)/(ħc) = 8.1004`. Then `2z₀/π = 5.1569` and there are 6 bound states, the same count as the standard well of Example 4.9, which is 9.75 eV deep.

</details>

**Exercise 4.11.** An electron is in a well 1 nm wide. How deep must the well be to hold a second bound state? Compare with Example 4.4.

<details><summary>Answer</summary>

The second state appears at `z₀ = π/2`, so `V₀ = (π/2)²ħ²/(2ma²) = π²ħ²/(2m(2a)²) = 0.37603 eV`. That is exactly `E₁` of an infinite well of the same width `2a = 1 nm`. A well just deep enough to hold its second state is as deep as the infinite well's ground level is high.

</details>

**Exercise 4.12.** In three dimensions, an `s`-wave in a spherical well of radius `a` obeys the same equation for `u = rR` as the one-dimensional problem, but with `u(0) = 0`. Show that the spherical well binds only if `z₀ > π/2`.

<details><summary>Answer</summary>

The condition `u(0) = 0` allows only the odd solutions `sin kr` inside, so only the odd branches survive, the first of which starts at `z = π/2`. Since `−z cot z ≤ 0` for `z ≤ π/2`, it cannot reach the positive `√(z₀² − z²)` before `z = z₀` unless `z₀ > π/2`. In three dimensions a weak attraction need not bind, which is why the barely bound deuteron has no excited states.

</details>

### 4.2.3 Root Finding and the Spectrum

The graphical solution shows where the roots are. A computer needs to find them to full precision, and the branch structure tells it exactly where to look.

#### Bracketing with brentq

A *bracket* is an interval `[lo, hi]` on which a continuous function changes sign; it must contain a root. Brent's method, `scipy.optimize.brentq`, combines bisection, which always works, with faster secant and inverse-quadratic steps, and it is guaranteed to converge on any bracket (Brent 1973). The branches of Section 4.2.2 are ready-made brackets, one per root. Here is the heart of `qm.finite_well_energies`:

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

The functions are not `z tan z − √(z₀² − z²)` but that expression multiplied by `cos z` (and the odd one by `sin z`). The reason is the bracket's right end, `(k + 1)π/2`, where `tan` or `cot` has a pole. A root finder handed a function that leaps from `+∞` to `−∞` sees a sign change at the pole and may converge to it as if it were a root. Multiplied out, the function is smooth and finite on the whole bracket, and its only zero there is the root: `cos z` vanishes only at the end of an even branch, where the product equals `z sin z ≠ 0`. The `brentq` tolerance `1e-15` asks for the root to the last bit of a double.

**Example 4.12** (A second root finder on the phase form). An independent check writes the conditions as equations for a phase. On an even branch, `tan z = √(z₀² − z²)/z` is the same as `z = jπ + arctan(√(z₀² − z²)/z)` with `j = k/2`; on an odd branch, `cot z = −√(z₀² − z²)/z` becomes `z = (j + 1)π − arctan(z/√(z₀² − z²))` with `j = (k − 1)/2`. The program solves these with plain bisection and compares:

@@4.12@@

The two root finders, on two different forms of the conditions, agree to `10⁻¹³`. The energies are good to the precision of a double, and they serve as the reference for the grid calculations of Sub chapter 4.4.

#### Below the Infinite Well

How do these levels compare with an infinite well of the same width `2a`? That well has `E_n + V₀ = n²π²ħ²/(8ma²)` measured from the bottom, or `z = nπ/2` in the dimensionless variable, the *right* end of each branch. Every root of the finite well lies strictly inside its branch, so

    E_n + V₀ < n²π²ħ²/(8ma²)   for every level.

The finite well's levels are all lower. The reason is the leak. Because the wave continues into the walls instead of stopping at `±a`, its inside part need not complete a whole number of half-wavelengths within `2a`: part of the last arch lies outside. A longer wavelength means a smaller `k` and a lower kinetic energy.

The leak can be turned into an estimate. For a deep level the decay constant is close to its maximum, `κ ≈ √(2mV₀)/ħ = z₀/a`, so the tail reaches about `a/z₀` beyond each edge. Treat the finite well as an infinite well widened by that amount on each side:

    E_n + V₀ ≈ n²π²ħ²/(8ma²(1 + 1/z₀)²).

The same result comes from the conditions directly. For the ground state with `z ≪ z₀`, `z tan z ≈ z₀` makes `tan z` large, so `z ≈ π/2 − z/z₀`, which gives `z ≈ (π/2)·z₀/(z₀ + 1)`. A drumhead held by a soft rubber ring instead of a rigid hoop behaves in the same way: it vibrates as if it were slightly larger, and its pitch is slightly lower.

**Example 4.13** (Effective width of a leaky well). The program lists `E + V₀` for the six levels of the standard well, the infinite-well values `n²π²/8`, and the effective-width estimate with `z₀ = 8`:

@@4.13@@

Every level lies below the infinite well, by 21% for the ground state and 29% for the top one. The effective width gets the ground state to 0.11% and level 3 to 2.3%, but it fails gradually toward the top. The estimate assumed `κ ≈ z₀/a = 8`, and level 5 actually has `κ = 0.83`: its tail is ten times longer than the estimate allowed.

#### Exercises

**Exercise 4.13.** Suppose `z₀` is exactly `kπ/2`. What does branch `k` do, and why is it right that `⌈2z₀/π⌉ = k` does not count it?

<details><summary>Answer</summary>

The branch starts at `z = kπ/2 = z₀`, where both sides vanish, so its "root" is at `z = z₀`, `E = 0`, `κ = 0`. The outside solution is then a constant, not a decaying exponential, and the state cannot be normalized: it is a threshold, not a bound state. `⌈2z₀/π⌉ = k` counts branches `0, …, k − 1` only. The guard `if f(lo) * f(hi) > 0: continue` in `finite_well_energies` protects the same case when rounding puts `z₀` a hair above `kπ/2`.

</details>

**Exercise 4.14.** Use the effective-width estimate to predict the ground state of the well `a = 1`, `V₀ = 128`, and compare with `qm.finite_well_energies(1.0, 128.0)`.

<details><summary>Answer</summary>

Here `z₀ = 16`, so `E₀ ≈ (π²/8)/(1 + 1/16)² − 128 = −126.9072`. Root finding gives `−126.9074`. The estimate improves quickly as the well deepens: the error in `E + V₀` is `2 × 10⁻⁴` of its value here, against `1.1 × 10⁻³` at `z₀ = 8`.

</details>

**Exercise 4.15.** Show that each level of the finite well tends to the corresponding infinite-well level as `V₀ → ∞` at fixed `a`, when energies are measured from the bottom. Which levels converge first?

<details><summary>Answer</summary>

As `z₀ → ∞` the quarter circle becomes flat at height `z₀` over any fixed range of `z`, so each root approaches the right end of its branch, `(k + 1)π/2`, where the branch goes to infinity. The effective-width formula gives the rate: `z ≈ (k + 1)(π/2) z₀/(z₀ + 1)`, so the relative error is `1/z₀` to first order for every level. Levels near the top converge last, because the estimate needs `z ≪ z₀`, which fails for roots near `z₀`.

</details>

## 4.3 The Delta-Function Well

Make the finite well narrower and deeper while holding its area `2aV₀` fixed. In the limit it becomes a spike of zero width and infinite depth whose integral is finite: a *delta-function well*. It is the simplest model of a short-range attraction, such as an impurity in a crystal or a neutral atom binding an extra electron, and it is solvable in two lines.

### 4.3.1 The Limit of a Narrow, Deep Well

The Dirac delta function `δ(x)` is zero for `x ≠ 0` and has `∫δ(x) dx = 1`. Think of it as the limit of a rectangle of width `2a` and height `1/(2a)` as `a → 0`. A potential `V = −αδ(x)`, with `α > 0` an energy times a length, is therefore the limit of the finite well with `2aV₀ = α`.

#### The Jump in the Derivative

The matching rule of Section 4.2.1 changes at a delta function. Integrate the Schrödinger equation across `[−ε, ε]`:

    −(ħ²/2m)[ψ′(ε) − ψ′(−ε)] − α ψ(0) = E ∫_{−ε}^{ε} ψ dx.

The right side vanishes as `ε → 0`, but the delta function does not: it picks out `αψ(0)` however narrow the interval. So `ψ` stays continuous but `ψ′` jumps:

    ψ′(0⁺) − ψ′(0⁻) = −(2mα/ħ²) ψ(0).

The wave function has a kink at the origin, pointing up for an attractive well.

Away from the origin the particle is free, and a bound state has `E < 0`, so `ψ ∝ e^{−κ|x|}` on both sides, with `κ = √(−2mE)/ħ`. Continuity at 0 makes the two sides equal, `ψ = A e^{−κ|x|}`. Its derivative jumps from `+κA` to `−κA`, a jump of `−2κA`. The jump condition then reads `−2κA = −(2mα/ħ²)A`, so

    κ = mα/ħ²,   E = −ħ²κ²/(2m) = −mα²/(2ħ²).

The normalized state is `√κ e^{−κ|x|}`, with decay length `ħ²/(mα)`. `qm.delta_well_energy(alpha)` returns `E`.

The delta well is to a finite well what a point charge is to a charged sphere. Seen from distances large compared with its size, the sphere acts like a point charge with the same total charge. A bound state with a decay length much longer than the well's width sees only the well's total "charge", its area `α`, and not its shape.

**Example 4.14** (The kink of e^(-kappa |x|)). For `α = 1` in model units, the program takes `E` from `qm.delta_well_energy`, builds `e^{−κ|x|}`, measures its one-sided slopes at the origin by finite differences with a step of `10⁻⁶`, and compares the jump with `−2mαψ(0)/ħ²`:

@@4.14@@

The slope drops from `+1` to `−1` across the origin, a jump of `−2`, exactly as the matching condition demands. The program also checks the scaling `E ∝ mα²` with `m = 2`, `α = 0.5`.

#### Exactly One Bound State

The delta well binds one state, never two. An odd state has `ψ(0) = 0`, so the delta function, which acts only through `ψ(0)`, does not see it at all; an odd function that solves the free equation on each side and decays would be `±A e^{−κ|x|}`, which is discontinuous at the origin unless `A = 0`. Among even states, the jump condition fixes `κ` uniquely. One state.

The finite well agrees. With `V₀ = α/(2a)`, the strength is `z₀ = a√(2mV₀)/ħ = √(mαa)/ħ`, which in model units is simply

    z₀ = a√(2V₀) = a√(α/a) = √(αa).

As the well narrows, `z₀ → 0`, and `⌈2z₀/π⌉ = 1` as soon as `z₀ < π/2`. All excited states have been squeezed out through the top of the well, and the even ground state survives with an energy that tends to `−mα²/(2ħ²)`.

**Example 4.15** (Shrinking a well at fixed area). With `α = 1`, the program solves finite wells from half-width 10 down to `10⁻⁶`, at depth `V₀ = α/(2a)`:

@@4.15@@

The wide, shallow wells hold 3 and then 2 states. Below `a = π²/4 = 2.47`, where `z₀` falls under `π/2`, a single state remains, and its energy approaches `−0.5`. At `a = 10⁻³` the gap to the limit, `6.66 × 10⁻⁴`, is two thirds of `a`, and Exercise 4.16 derives that coefficient. At `a = 10⁻⁶` the energy is `−0.499999`. The notebook plots the lowest level against `a` on a logarithmic axis, where the approach to the dashed line `−mα²/(2ħ²)` is plain.

#### The Weak-Well Expansion

A weak well, `z₀ ≪ 1`, can be solved by expansion. Its single root lies at small `z`, where `tan z ≈ z`, so the even condition becomes `z² ≈ κa`. With `z² = z₀² − (κa)²` this gives `κa ≈ z₀² − (κa)² ≈ z₀²`, because `(κa)²` is of order `z₀⁴`. The binding energy is

    E = −ħ²κ²/(2m) ≈ −ħ²z₀⁴/(2ma²) = −2ma²V₀²/ħ² = −m(2aV₀)²/(2ħ²) = −mα²/(2ħ²),

the delta-well result. Two features deserve notice. The binding energy is proportional to `V₀²`, not `V₀`: a weak well binds *very* weakly. And the decay length is `1/κ ≈ a/z₀²`, far larger than the well. The state is mostly outside the well it is bound to, which is exactly the condition under which the well's shape stops mattering and only its area counts.

**Example 4.16** (kappa a -> z0^2 for shallow wells). For `a = 1` the program solves wells of strength `z₀ = 0.5`, `0.2` and `0.05` and compares `κa` with `z₀²`:

@@4.16@@

The ratio climbs to 1 as the well weakens: 0.870, 0.975, 0.998. Its deficit falls by a factor of about 16 when `z₀` falls by 4, so the next correction is proportional to `z₀²`. Exercise 4.16 finds its coefficient.

#### Exercises

**Exercise 4.16.** For a weak well (`z₀ ≪ 1`), carry the expansion one order further to show `E ≈ −(ħ²z₀⁴/(2ma²))(1 − 4z₀²/3)`, and check it at `z₀ = 0.1`.

<details><summary>Answer</summary>

Write `q = κa`. To the next order `z tan z ≈ z² + z⁴/3`, and `z² = z₀² − q²`, so `q ≈ (z₀² − q²) + z₀⁴/3 ≈ z₀² − z₀⁴ + z₀⁴/3 = z₀² − 2z₀⁴/3`. Then `E = −ħ²q²/(2ma²) ≈ −(ħ²z₀⁴/(2ma²))(1 − 4z₀²/3)`. At `z₀ = 0.1` (`a = 1`, `V₀ = 0.005`) root finding gives `E = −4.93434 × 10⁻⁵`, so `E/(−z₀⁴/2) = 0.98687`, against `1 − 4z₀²/3 = 0.98667`; the remaining difference is the next order. At fixed area, `z₀² = αa`, the correction reads `E ≈ −(α²/2)(1 − 4αa/3)`, so `E + α²/2 ≈ (2/3)α³a`, as seen in Example 4.15.

</details>

**Exercise 4.17.** Compute `Δx`, `Δp` and their product for the delta-well bound state.

<details><summary>Answer</summary>

`|ψ|² = κe^{−2κ|x|}` gives `⟨x²⟩ = 1/(2κ²)`, so `Δx = 1/(√2 κ)`. The slope is `∓κψ`, so `⟨p²⟩ = ħ²∫|ψ′|² dx = ħ²κ²` and `Δp = ħκ`. The product is `ħ/√2 = 0.7071ħ`, independent of `α`, and 41% above the Gaussian minimum: the kink costs momentum spread.

</details>

**Exercise 4.18.** An electron is bound by a delta well of strength `α = 1 eV nm`. Find its binding energy and decay length.

<details><summary>Answer</summary>

With `ħ²/m = 0.0762 eV nm²`, `E = −α²/(2ħ²/m) = −6.5617 eV` and `1/κ = (ħ²/m)/α = 0.0762 nm`. The decay length is less than a tenth of a nanometre, so the delta model is good only if the real potential is narrower still.

</details>

### 4.3.2 The Delta Well on a Grid

A grid cannot hold a function of zero width, but it can hold a single spike. The resulting lattice problem is solvable exactly, and it previews Sub chapter 4.4.

#### A One-Point Potential

On a grid of spacing `h` an integral becomes a sum, `∫V dx ≈ Σ_j V_j h`. To give a single grid point the area `−α`, set

    V_0 = −α/h at the point x = 0,   V_j = 0 elsewhere.

The finite-difference equation of Chapter 2, in units `ħ = m = 1`, reads at a point `j ≠ 0`

    −(ψ_{j+1} − 2ψ_j + ψ_{j−1})/(2h²) = E ψ_j,

which, like its continuum counterpart, has exponential solutions. Try `ψ_j = r^{|j|}` with `0 < r < 1`. Away from the origin, `ψ_{j±1} = r^{±1}ψ_j` gives

    E = −(r + 1/r − 2)/(2h²).

At `j = 0`, both neighbours equal `r`, and the equation picks up the spike:

    −(2r − 2)/(2h²) − (α/h) = E.

Equating the two expressions for `E` and multiplying by `−2h²` gives `r − 1/r + 2αh = 0`, or `r² + 2αhr − 1 = 0`, whose positive root is `r = √(1 + α²h²) − αh`. Then `1/r = √(1 + α²h²) + αh`, so `r + 1/r = 2√(1 + α²h²)` and

    E(h) = −(√(1 + α²h²) − 1)/h².

As `h → 0`, `√(1 + α²h²) − 1 ≈ α²h²/2`, and `E(h) → −α²/2`, the continuum result. The program sets up the spike like this:

```python
xd, hd = qm.grid(999, 30.0)
vd = np.zeros_like(xd)
vd[np.argmin(np.abs(xd))] = -alpha / hd
ed, psid = qm.eigenstates(qm.fd_hamiltonian(vd, hd), k=2, h=hd)
```

With 999 points the box `[−15, 15]` has `h = 0.03` and a point exactly at `x = 0`.

**Example 4.17** (The lattice delta well). The program diagonalizes the grid Hamiltonian and compares its lowest eigenvalue with the lattice closed form, and also solves a finite well of half-width `10⁻⁶` with the same area:

@@4.17@@

The grid's eigenvalue equals the lattice formula to all eight printed digits, and both differ from `−0.5` by `1.1 × 10⁻⁴`. The next eigenvalue is positive: the lattice delta well also binds exactly one state, and the rest of the spectrum is the box, which Section 4.4.3 discusses. The program also checks that the eigenvector decays as `r^{|j|}`.

#### Second-Order Convergence

Expanding the closed form further,

    √(1 + u) − 1 = u/2 − u²/8 + u³/16 − …,   u = α²h²,

so

    E(h) = −α²/2 + α⁴h²/8 − α⁶h⁴/16 + …

The error is positive, of second order in `h`, with coefficient `α⁴/8`.

**Example 4.18** (Lattice error alpha^4 h^2/8). The program repeats the calculation on four grids:

@@4.18@@

The error divided by `h²` tends to `0.125 = 1/8`, and its approach, `0.1226` at `h = 0.2`, is the next term, `−α⁶h²/16`. The comparison with the step of the finite well, in Section 4.4.2, is instructive. A delta function is the most singular potential in this chapter, yet the grid treats it at second order, because the spike sits exactly on a grid point and carries exactly the right area. The step of a finite well is much milder, yet a careless grid treats it only at first order, because the position of the edge becomes uncertain by a fraction of `h`.

#### Exercises

**Exercise 4.19.** Derive `r² + 2αhr − 1 = 0` and `E(h)` from the lattice equations, and compare `r` at `h = 0.03` with `e^{−κh}`.

<details><summary>Answer</summary>

The working is in the text. At `α = 1`, `h = 0.03`, `r = √1.0009 − 0.03 = 0.9704499`, while the continuum decay per step is `e^{−κh} = e^{−0.03} = 0.9704455`. The lattice state decays a little more slowly, consistent with its slightly weaker binding.

</details>

**Exercise 4.20.** Why is the spike `−α/h` and not `−α`? What would a spike of fixed height `−α` give as `h → 0`?

<details><summary>Answer</summary>

The grid represents `∫V dx` by `Σ V_j h`, so the area of the spike is `V_0 h`, which must equal `−α`. A spike of fixed height `−α` has area `−αh → 0`; it is a well of strength `αh`, and its binding energy `−(αh)²/2` vanishes with `h`. The well would disappear under grid refinement.

</details>

## 4.4 Finite Differences for Bound States

Root finding works because the finite well can be solved by hand on each piece. Most potentials cannot. The finite-difference method of Chapter 2 needs no such luck: it turns any one-dimensional Hamiltonian into a matrix. Applying it to the finite well, where root finding supplies exact answers, shows what the grid gets right and what it needs help with. The two methods compare as follows.

| | Root finding (`finite_well_energies`) | Grid (`finite_well_fd_energies`) |
|---|---|---|
| Works for | piecewise-constant wells solvable on each piece | any potential `V(x)` |
| Unknown | `E`, one root per branch | all `n` grid values of `ψ` at once |
| Domain | the whole real line, exact tails | a box with walls at `±L/2` |
| Accuracy | round-off, `10⁻¹⁵` | `O(h²)` plus a box error |
| Output | the bound energies only | energies and wave functions, bound or not |

### 4.4.1 The Grid Hamiltonian in a Box

The grid replaces the second derivative by a difference of neighbouring values, and the eigenvalue problem `Hψ = Eψ` by a matrix eigenvalue problem.

#### The Matrix and Its Solver

`qm.grid(n, length)` places `n` interior points `x_j` with spacing `h = length/(n + 1)` in the box `[−L/2, L/2]`; the walls, where `ψ = 0`, sit one step beyond the first and last points. The three-point formula `ψ″(x_j) ≈ (ψ_{j+1} − 2ψ_j + ψ_{j−1})/h²` turns the Hamiltonian into a symmetric tridiagonal matrix with diagonal `ħ²/(mh²) + V_j` and off-diagonals `−ħ²/(2mh²)`. `qm.fd_hamiltonian` builds it densely; for the finite well the module passes only the two diagonals to LAPACK:

```python
def _fd_lowest_levels(potential, h, k=None, mass=1.0, hbar=1.0, vectors=False):
    v = np.asarray(potential, dtype=float)
    t = hbar**2 / (2 * mass * h**2)
    select, rng = ("a", None) if k is None else ("i", (0, k - 1))
    return linalg.eigh_tridiagonal(v + 2 * t, np.full(v.size - 1, -t), eigvals_only=not vectors,
                                   select=select, select_range=rng)
```

`eigh_tridiagonal` with `select="i"` returns eigenvalues by index, the lowest `k` here, at a cost proportional to `n·k` instead of the `n³` of a dense diagonalization (Exercise 4.23).

The walls make the problem a *box*, and the matrix has `n` eigenvalues, not infinitely many. Each row has a picture. Its kinetic part is `(ħ²/mh²)[ψ_j − ½(ψ_{j−1} + ψ_{j+1})]`, the amount by which `ψ_j` sticks out above the average of its neighbours: beads on a string, where only bent places cost energy. The potential part `V_jψ_j` is a local price for being at `x_j`.

**Example 4.19** (The free box on a grid). Before the finite well, a test whose exact answer is known on the lattice as well as in the continuum: the free box `L = 1` on 99 interior points. Its lattice eigenvalues are `(1 − cos kπh)/h²` in units `ħ = m = 1` (the computational-physics book derives this in its §11.2.1 from the discrete sine vectors):

@@4.19@@

The matrix eigenvalues equal the lattice formula to all printed digits, so the whole difference from `k²π²/2` is the discretization, `−π⁴h²k⁴/24` to leading order (Exercise 4.21). Every level lies *below* the exact one. The finite-difference method is not variational: it does not minimize the true energy over a set of trial functions, which would give upper bounds, but replaces the kinetic energy of each wave by a smaller one, `(1 − cos kh)/h² < k²/2`. Like a polygon inscribed in a circle, which always falls short of the circumference, the grid always sees too little curvature in a sine.

#### The Finite Well on the Grid

For the finite well the potential array comes from `qm.finite_well_potential`:

```python
def finite_well_potential(x, a, v0, edge_average=True):
    x = np.asarray(x, dtype=float)
    v = np.where(np.abs(x) < a, -v0, 0.0)
    if edge_average:
        on_edge = np.isclose(np.abs(x), a, rtol=0, atol=1e-9 * max(a, 1.0))
        v[on_edge] = -v0 / 2
    return v
```

A point exactly on an edge gets the average `−V₀/2`; Section 4.4.2 shows why that matters. `qm.finite_well_fd_energies(a, v0, box_length, n, k)` puts the two together and returns the lowest `k` eigenvalues and the spacing `h`.

**Example 4.20** (Six negative eigenvalues). The standard well in a box `L = 10` on 999 points (`h = 0.01`, with grid points exactly at `x = ±1`):

@@4.20@@

The grid finds exactly six negative eigenvalues, the six bound states, in agreement with `⌈2z₀/π⌉`. The seventh eigenvalue, `+0.30`, is not a bound state but a standing wave of the box (Section 4.4.3). The errors range from `1.6 × 10⁻⁴` to `6.3 × 10⁻³`, and they have *both* signs: levels 0 to 2 lie above the root-finding values, levels 3 to 5 below. The free box explains the second group: these states oscillate fastest inside the well (level 5 has `k = 7.96`), and the lattice underestimates the kinetic energy of an oscillation as in Example 4.19. The deep states oscillate slowly, so that term is small, and the remaining contributions, from the tails and from the jump of `ψ″` at the edges, push the other way. No theorem fixes the sign of a finite-difference error (Exercise 4.22).

#### Exercises

**Exercise 4.21.** Expand `(1 − cos kπh)/h²` to predict the error of `E₁` in Example 4.19, and compare.

<details><summary>Answer</summary>

`1 − cos θ = θ²/2 − θ⁴/24 + …` with `θ = πh` gives `E₁(h) ≈ π²/2 − π⁴h²/24`. The predicted error is `−4.0587 × 10⁻⁴`, the actual one `−4.0586 × 10⁻⁴`; the difference is the next term, `+π⁶h⁴/720`.

</details>

**Exercise 4.22.** A student argues: "the grid ground state of the finite well lies above the exact one, so by the variational principle the grid must be giving upper bounds." What is wrong?

<details><summary>Answer</summary>

The variational principle bounds the expectation value of the *true* Hamiltonian in a trial state. The grid replaces the Hamiltonian by a different operator, and its eigenvalues obey no bound in either direction. Example 4.20 shows both signs in one spectrum, and the free box of Example 4.19 shows only negative errors.

</details>

**Exercise 4.23.** Estimate how much faster `eigh_tridiagonal` with `k = 8` is than a dense `eigh` for `n = 999`.

<details><summary>Answer</summary>

A dense symmetric eigensolver costs of order `n³ ≈ 10⁹` operations. Bisection on a tridiagonal matrix counts eigenvalues below a trial energy in `O(n)` operations, and about 50 halvings pin each of the `k` eigenvalues to double precision, so the selected call costs of order `50·n·k ≈ 4 × 10⁵`: more than a thousand times less. That is what makes scanning dozens of box sizes, as the notebook does, cheap.

</details>

### 4.4.2 Convergence and the Edge of a Step

A grid calculation is only as useful as our ability to estimate its error. For a smooth potential the error is second order in `h` and can be removed by extrapolation. A step needs one extra precaution.

#### Second Order and Richardson's Extrapolation

Taylor-expand `ψ(x ± h) = ψ ± hψ′ + h²ψ″/2 ± h³ψ‴/6 + h⁴ψ⁗/24 + …`. In the sum `ψ(x + h) + ψ(x − h)` the odd terms cancel, so

    (ψ_{j+1} − 2ψ_j + ψ_{j−1})/h² = ψ″ + h²ψ⁗/12 + O(h⁴).

The *truncation error* `h²ψ⁗/12` is second order. For a smooth potential the eigenvalues inherit it: `E(h) = E + Ch² + O(h⁴)`, with a constant `C` that depends on the state but not on `h`. Halving `h` divides the error by 4, and two grids determine `C` and eliminate it:

    E ≈ (4E(h/2) − E(h))/3.

This is *Richardson's extrapolation* (Richardson 1911). The same idea underlies Romberg integration: knowing the *form* of the error, not just its order, lets two inaccurate answers be combined into an accurate one.

**Example 4.21** (Extrapolating the six levels). The standard well in the box `L = 10` at `h = 0.02` and `h = 0.01`, and the extrapolation:

@@4.21@@

For levels 0 to 4 the extrapolated values agree with root finding to a few `10⁻⁶`, between two and four orders of magnitude better than the `h = 0.01` grid. The errors at the two spacings are in the ratio 4, as second order requires; the program checks this. Level 5 is different. Its extrapolation lands at `−0.339433` instead of `−0.340517`, off by `1.1 × 10⁻³`, a thousand times worse than its neighbours, and it overshoots: the raw values approach from below, the extrapolation ends above. Richardson's method removes errors that depend on `h`; the error of level 5 does not. It is the wall of the box pressing on its long tail (decay length 1.2), and no refinement of `h` removes it. Section 4.4.3 computes it.

#### Sampling a Step

A grid point that lies exactly on a step faces a question with no obvious answer: is `V` there `−V₀` or `0`? The naive answer, `V = −V₀` only for `|x| < a` strictly, gives the edge points `0`. The module's default gives them the average `−V₀/2`. The difference looks like a detail. It is not.

**Example 4.22** (Edge-averaged against naive sampling). The ground-state error at three spacings, with the edge point averaged and with the step sampled naively (`edge_average=False`):

@@4.22@@

With the edge averaged, the error ratio approaches 4: second order. With the naive step it approaches 2: *first* order. At `h = 0.01` the naive grid is 54.6 times less accurate, with exactly the same matrix size and cost. To match the averaged grid's accuracy at `h = 0.01`, the naive grid, whose error shrinks only in proportion to `h`, would need a spacing about 55 times finer.

#### The Effective Width of a Naive Step

The first-order error has a simple cause. On a grid, each point stands for a cell of width `h` around it, and the potential sampled at the point is, in effect, the potential of the whole cell. Count the cells that the naive grid fills with `−V₀`: the points strictly inside, from `−a + h` to `a − h`, whose cells reach from `−a + h/2` to `a − h/2`. The naive grid has silently made the well narrower, with half-width `a − h/2`. Averaging fills the two edge cells halfway, which restores the half-width `a` exactly.

A narrower well has higher levels. If `E₀(a)` is the ground state as a function of the half-width, the naive grid's error is, to first order,

    ΔE₀ ≈ E₀(a − h/2) − E₀(a) ≈ −(dE₀/da)·(h/2).

A carpenter who measures a room by counting whole floor tiles and ignores the cut tiles at the walls makes the same mistake. The error is half a tile at each wall, whatever the size of the room, and it shrinks only as fast as the tiles do. Counting each cut tile as a half removes the bias.

**Example 4.23** (Predicting the first-order error). The program differentiates the root-finding energy with respect to `a` numerically, checks the derivative independently by implicit differentiation of `z tan z = √(z₀² − z²)`, and compares the naive grid's error with `−(dE₀/da)h/2`:

@@4.23@@

The ratio of the measured error to the prediction tends to 1 as `h` shrinks: 0.94, 0.97, 0.985, 0.993. The remaining difference is the ordinary second-order error, which the prediction leaves out. So the first-order error is entirely a misplaced edge, and the cure, averaging the edge point, is a statement about where the edge is. For a potential with a step that does not fall on a grid point, the corresponding cure is to give each cell the *average* of `V` over the cell (Exercise 4.25).

#### Exercises

**Exercise 4.24.** Apply Richardson's formula `(4E(h/2) − E(h))/3` to the naive-step ground state at `h = 0.02` and `0.01`. Why does it fail, and which combination works?

<details><summary>Answer</summary>

The naive error is `C₁h + O(h²)`, so the second-order formula leaves most of it: the error is `+5.762 × 10⁻³`, hardly better than the raw `h = 0.01` value. The first-order combination `2E(h/2) − E(h)` cancels `C₁h` and gives `+2.653 × 10⁻⁴`. Extrapolation requires the right model of the error, which is why the edge must be treated before extrapolating.

</details>

**Exercise 4.25.** Run `qm.finite_well_fd_energies(1.0, 32.0, 10.0, n, k=1)` for `n = 500` and `n = 501`, where no grid point falls on `x = ±1`. Explain the errors.

<details><summary>Answer</summary>

The errors are `+2.722 × 10⁻³` (`h = 0.019960`) and `−1.096 × 10⁻²` (`h = 0.019920`), compared with `6.2 × 10⁻⁴` for the averaged grid at `h = 0.02`. With no point on the edge, the effective half-width is wherever the last inside cell ends, anywhere in `(a − h/2, a + h/2)`. The error is first order in size and erratic in sign. Choose grids that put points on the edges, or average `V` over each cell.

</details>

### 4.4.3 The Box Around the Well

A grid lives in a box. The Dirichlet walls at `±L/2` force `ψ = 0` there, while a true bound state is only exponentially small. The box is a second, independent source of error, and it does not shrink with `h`.

#### Tails That Must Fit

A bound state's tail `e^{−κ|x|}` must fit between the edge of the well and the wall, a distance `d = L/2 − a`. A deep state with a short decay length is unaffected; a shallow one feels the wall. Because `κ → 0` as `E → 0`, the states that feel it most are the ones near the top of the well, precisely the ones that show the count `⌈2z₀/π⌉`. A box that is comfortable for the ground state can squeeze the top state, and a box that is too small can squeeze it out of the bound spectrum altogether.

A drawer that is too short for a ruler is a fair picture: a short ruler fits, a long one has to be bent, and bending costs energy. Here the "length" of a state is its decay length, and the cost of squeezing it is a rise in its energy.

**Example 4.24** (A box that is too small). The standard well in a box `L = 3`, which leaves only `0.5` between each edge and the wall, at `h = 0.01`:

@@4.24@@

The ground state, decay length `0.127`, moves by `1.6 × 10⁻⁴`. The sixth state, decay length `1.21`, is pushed to `+0.577`, above zero: the grid reports five bound states instead of six. Even at `L = 10` level 5 still sits at `−0.3468` instead of `−0.3405`, partly because of `h` and partly because of the walls.

The box length at which level 5 leaves the bound spectrum can be predicted. At `E = 0` the equation outside the well is `ψ″ = 0`, so between the edge and the wall the solution is a straight line that reaches zero at the wall, with logarithmic derivative `−1/d`. The odd inside solution `sin kx`, with `k = √(2mV₀)/ħ = z₀/a` at `E = 0`, has logarithmic derivative `k cot ka` at the edge, and matching gives `d = −1/(k cot ka) = 0.850`, so `L = 2(a + d) = 3.70`. The grid agrees: level 5 is at `+0.036` in a box of 3.6 and at `−0.050` in a box of 3.8. The notebook shows the whole story in one figure, the eigenvalues against the box length from `L = 2.4` to `12`: the deep levels are flat lines, while level 5 rises steeply as the box shrinks and crosses zero near `L = 3.7`.

#### How Big a Box?

The wall's effect can be computed. Let `ψ` be the exact bound state with energy `E` and `φ` the box state with energy `E_b`, both real, with `φ(±D) = 0` where `D = L/2`. Multiply the equation for `ψ` by `φ` and the equation for `φ` by `ψ`, subtract, and integrate over the box. The potential terms cancel, and the kinetic terms integrate to a boundary term (in units `ħ = m = 1`):

    (E_b − E) ∫ ψφ dx = −½[ψ(D)φ′(D) − ψ(−D)φ′(−D)].

Near the wall, `φ` is the combination of `e^{−κx}` and `e^{κx}` that vanishes at `D`: `φ ≈ B(e^{−κx} − e^{−2κD}e^{κx})`, whose slope at `D` is `−2κBe^{−κD}`, while `ψ(D) = Be^{−κD}`. The two walls contribute equally, and with `∫ψφ ≈ 1`,

    E_b − E ≈ (ħ²/m) · 2κ |ψ(a)|² e^{−2κd},   d = L/2 − a,

where `B e^{−κa} = ψ(a)` has been used. The shift is the density the free tail would have at the wall, `|ψ(a)|²e^{−2κd}`, times `2κħ²/m`. It is always positive (squeezing raises the energy), and it falls exponentially with the margin `d`, at a rate set by the decay constant of the state.

**Example 4.25** (Predicting the wall shift). To measure the box shift alone, the program removes the `h` error by Richardson extrapolation (`h = 0.01` and `0.005`) and subtracts the same quantity in a box `L = 40`, which is effectively infinite. It compares the result with the formula, using `κ` and `ψ(a)` from the exact solution:

@@4.25@@

For level 4 the formula is exact to a few parts in `10⁴` over a range of shifts from `10⁻³` to `3 × 10⁻⁷`. For level 5 it is good to 4% at `L = 8` and to 0.2% at `L = 12`; it is a first-order estimate and needs the shift to be small. The formula explains the `1.1 × 10⁻³` error of Example 4.21: at `L = 10` it predicts `1.0 × 10⁻³` for level 5, and nothing for the deeper levels. It also answers the practical question of how large a box must be: the margin `d` must be several times `1/(2κ)` of the shallowest state of interest (Exercise 4.26).

#### Bound States or Box States?

The positive eigenvalues of the grid are not bound states. With `E > 0` the true solution oscillates outside the well and extends to infinity; it is a scattering state of Chapter 6, and its energy can take any positive value. The box forces it to vanish at `±L/2`, which quantizes it, just as the walls of Sub chapter 4.1 quantize a free particle. Its energy is then set by the box, of order `(ħ²/2m)(π/L)²`, and it changes when the box changes.

That gives a practical test, worth applying to any computed spectrum: move the walls and see which eigenvalues move. A guitar body has resonances of its own, the "wolf tones" that change when the body is altered, while the string's pitch belongs to the string. Bound states are the string; box states are the body.

**Example 4.26** (Eigenvalues that move with L). Levels 5, 6 and 7 at `h = 0.01` in boxes of length 10, 20 and 40:

@@4.26@@

Level 5 settles at `−0.347795` once the box is large enough; the remaining difference from `−0.340517` is the `h` error, which Richardson removes. Levels 6 and 7 fall by factors between 4.4 and 5.7 each time the box doubles, and `L²E₆` changes less and less (30.5, 24.3, 21.8), as for a particle in a box whose length is `L` plus a fixed correction from the well. They are the discretized continuum: a finite sample of the scattering states that Chapter 6 treats properly.

#### Exercises

**Exercise 4.26.** Using the wall-shift formula, how large must the box be for the shift of level 5 to be `10⁻⁶`? Check your answer on the grid.

<details><summary>Answer</summary>

Solve `2κ|ψ(a)|²e^{−2κd} = 10⁻⁶` with `κ = 0.82525` and `|ψ(a)|² = 0.4473` (from the normalized exact state): `d = ln(2κ|ψ(a)|²/10⁻⁶)/(2κ) = 8.19`, so `L = 2(a + d) = 18.4`. At `L = 18.4` the extrapolated grid gives a shift of `9.764 × 10⁻⁷`, against `9.783 × 10⁻⁷` from the formula. Every extra decade of accuracy costs `ln 10/(2κ) = 1.4` more in `d`.

</details>

**Exercise 4.27.** In the box `L = 3` the grid has an eigenvalue `+0.5771`. Is it a physical state of the finite well? What happened to the sixth bound state?

<details><summary>Answer</summary>

It is not. As the box shrinks, the eigenvalues move continuously; level 5 rises and crosses `E = 0` at `L = 3.70` (Example 4.24), and below that length it is a box state whose energy depends on `L`, like the positive eigenvalues of Example 4.26. The bound state still exists in the infinite system; the box is too small to represent it. Repeating the calculation at `L = 4` and `L = 5` and watching the value move confirms the diagnosis.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Vol. 1, Wiley, 1977.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- L. F. Richardson, *The approximate arithmetical solution by finite differences of physical problems involving differential equations, with an application to the stresses in a masonry dam*, Philosophical Transactions of the Royal Society A, 1911.
- R. P. Brent, *Algorithms for Minimization without Derivatives*, Prentice-Hall, 1973.
