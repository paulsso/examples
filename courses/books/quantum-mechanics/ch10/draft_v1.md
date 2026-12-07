# Chapter 10 — The Hydrogen Atom

Hydrogen is the one atom quantum mechanics solves exactly, and the one whose light first gave the theory away. Its spectrum is a handful of sharp lines that a nineteenth-century schoolteacher, Balmer, fitted with a formula of startling simplicity, and that Bohr (1913) explained with a mixture of classical orbits and quantum rules that nobody could justify. Schrödinger's equation turns the explanation into a calculation: one electron, one proton, the Coulomb force between them, and nothing else. Out of it come the energy levels `−13.6 eV/n²`, the shapes of the orbitals that chemistry is built on, and a degeneracy so large that it points to a hidden symmetry of the inverse-square force.

This chapter applies the machinery of the previous nine to that problem. The separation into a radial equation and spherical harmonics is the one of [Chapter 9](09-angular-momentum.md); the power-series argument that quantizes the energy is the one that quantized the oscillator in Chapter 5; and the radial equation is solved numerically on a grid, as the box and the oscillator were. After the chapter you will be able to derive the Bohr levels and the radial wave functions, compute expectation values and test them by quadrature, correct the levels for the motion of the nucleus, convert them to the wavelengths an astronomer measures, in vacuum or in air, and build a radial solver accurate to `10⁻¹²` hartree, knowing exactly where its remaining error comes from.

The last sub chapter is also a lesson about numerical methods in general. The hydrogen ground state has a kink at the nucleus, a *cusp*, and a grid that does not respect it gets the energy wrong in an unexpected direction. Understanding why takes a page of calculus, and the answer, Kato's cusp condition, returns in every atom and molecule. Chapter 11 builds on all of this: it uses the `n = 2` degeneracy for the Stark effect and the logarithmic grid of Section 10.4.1 for helium.

Units: atomic units throughout (`ħ = m_e = e = k_e = 1`), so lengths are in Bohr radii `a₀` and energies in hartree `E_h`, unless eV, nm or SI are stated. The course functions are in `qm.py`; the chapter's notebook `notebooks/ch10-hydrogen.ipynb` draws the radial densities, the level diagram and the Balmer series. The program `book/examples/ch10.py` prints and checks every number below.

## 10.1 Scales and the Radial Equation

Before solving anything, it pays to know what sizes and energies to expect. This sub chapter finds the natural units of the atom, uses them to explain why the atom is stable at all, and sets up the radial equation that the rest of the chapter solves.

### 10.1.1 Atomic Units

Three constants describe the electron in the field of a nucleus: its mass `m_e`, the strength of the Coulomb force `k_e e²`, and Planck's constant `ħ`. They fix a length and an energy, and every hydrogen number is a pure number times one of them.

#### The Natural Length and Energy of the Atom

An electron in the field of a nucleus of charge `Ze` has the potential energy

    V(r) = −Z k_e e²/r,        k_e = 1/(4πε₀).

The time-independent Schrödinger equation is `−(ħ²/2m_e)∇²ψ + Vψ = Eψ`. Only one combination of `ħ`, `m_e` and `k_e e²` has the dimension of a length, and only one has the dimension of an energy:

    a₀ = ħ²/(k_e m_e e²),        E_h = k_e e²/a₀ = m_e (k_e e²)²/ħ².

The first is the *Bohr radius*, the second the *hartree*. Measure lengths in `a₀` and energies in `E_h`, and the constants disappear from the equation: it reads `−½∇²ψ − (Z/r)ψ = Eψ`. That is the meaning of the phrase "atomic units, `ħ = m_e = e = k_e = 1`". Nothing is set to one in a physical sense; we simply count in the atom's own currency, the way the guitar maker measures a fret position as a fraction of the string length instead of in millimetres.

The *Rydberg energy* `R∞hc = E_h/2` is the ionization energy of hydrogen with an infinitely heavy nucleus. A third dimensionless number appears when the speed of light is brought in: the *fine-structure constant* `α = k_e e²/(ħc) ≈ 1/137`. In atomic units the electron's typical speed is `αc`, one part in 137 of the speed of light, which is why the non-relativistic Schrödinger equation works so well for hydrogen and why relativity enters only as a small correction of relative size `α²` (Section 10.3.2).

**Example 10.1** (Atomic units from SI constants). The program computes the scales from the SI values of `ħ`, `m_e`, `e` and `ε₀` in `scipy.constants`, and checks each against the CODATA value of the derived constant:

{{OUT 10.1}}

The Bohr radius is about half an ångström, the size of an atom; the hartree is 27 eV, a few times a typical chemical bond energy; and the atomic unit of time, 24 attoseconds, is the time the electron needs to travel one Bohr radius. Every number of this chapter scales from these. A level of `−½` hartree means `−13.605693` eV, and a mean radius of `1.5` means 0.79 Å.

#### Why the Atom Does Not Collapse

Classically the atom should not exist. An electron circling a proton is an accelerating charge, and Larmor's formula of electrodynamics says it radiates the power `P = (2/3)k_e e² a²/c³`. The orbit loses energy, shrinks, and the electron spirals into the nucleus. For a circular orbit the energy is `−k_e e²/(2r)` and the acceleration `k_e e²/(m_e r²)`. Setting the rate of energy loss equal to `P` gives

    dr/dt = −(4/3) r_e² c / r²,        r_e = k_e e²/(m_e c²),

with `r_e` the classical electron radius, 2.8 fm. Integrating from `r = a₀` to `r = 0` gives the lifetime `t = a₀³/(4 r_e² c)`.

Quantum mechanics replaces the orbit by a wave, and the wave cannot be squeezed for free. An electron confined within a radius `r` has a momentum spread of order `ħ/r` (the uncertainty relation of Chapter 3) and so a kinetic energy of order `ħ²/(2m_e r²)`. The potential energy `−k_e e²/r` favours a small `r`; the kinetic energy forbids it. The compromise is the radius that minimizes

    E(r) = ħ²/(2m_e r²) − k_e e²/r.

Setting `dE/dr = 0` gives `r = ħ²/(k_e m_e e²) = a₀` and `E = −k_e e²/(2a₀) = −E_h/2`. The two terms behave like a spring pressed against a wall: the closer the electron is pushed toward the nucleus, the harder its kinetic energy pushes back, and the balance point is the size of the atom.

**Example 10.2** (An uncertainty estimate, and the classical collapse). The program minimizes `E(r)` numerically in SI units and integrates the classical spiral:

{{OUT 10.2}}

The estimate lands exactly on `a₀` and on the true ground-state energy. That exactness is luck: the choice `Δp = ħ/r` is a convention, and a different factor gives a different answer (Exercise 10.3). What is not luck is the *scale*: the uncertainty principle alone predicts an atom of about an ångström bound by about ten electronvolts. The classical atom, by contrast, lives for 16 picoseconds. The stability of matter is a quantum effect.

#### Exercises

**Exercise 10.1.** A classical electron in a circular orbit of radius `a₀` moves at speed `αc`. How long is one orbit? Express it in atomic units of time.

<details><summary>Answer</summary>

`T = 2πa₀/(αc) = 2πħ/E_h = 1.5198 × 10⁻¹⁶ s`, about 152 attoseconds, which is `2π` atomic units of time. Attosecond laser pulses are short enough to follow electron motion on this scale.

</details>

**Exercise 10.2.** For the one-electron ion He⁺ (`Z = 2`), how do the natural length and energy change? Give the mean radius of the ground state in ångström and the ground-state energy in eV.

<details><summary>Answer</summary>

Replacing `k_e e²` by `Z k_e e²` gives the length `a₀/Z` and the energy `Z²E_h`. The ground state of He⁺ is half the size of hydrogen's and four times as deeply bound: `⟨r⟩ = 1.5a₀/2 = 0.75a₀ = 0.3969 Å`, and `E₁ = −4 × 13.6057 = −54.423 eV` (for an infinitely heavy nucleus).

</details>

**Exercise 10.3.** Repeat the uncertainty estimate with `Δp = ħ/(2r)` instead of `ħ/r`. What do you conclude about such estimates?

<details><summary>Answer</summary>

`E(r) = 1/(8r²) − 1/r` in atomic units is least at `r = 1/4`, with `E = −2` hartree `= −54.42 eV`, four times too deep. A factor of 2 in the momentum changes the energy by a factor of 4. Uncertainty estimates fix the scale (an ångström, ten electronvolts) and how it depends on the constants, never the numerical factor.

</details>

### 10.1.2 The Radial Equation for the Coulomb Potential

The Coulomb potential depends only on the distance `r`, so the separation of variables of [Chapter 9](09-angular-momentum.md) applies directly.

#### From Three Dimensions to a Half-Line

For a central potential the wave function separates as `ψ(r, θ, φ) = R(r) Y_l^m(θ, φ)`, with the spherical harmonics `Y_l^m` of Chapter 9 carrying the angular dependence. Writing `u(r) = rR(r)` turns the radial part into a one-dimensional Schrödinger equation on the half-line `r > 0`. For the Coulomb potential in atomic units it reads

    −½ u″ + [l(l + 1)/(2r²) − Z/r] u = E u,        u(0) = 0.

This is the equation of a particle in one dimension in the *effective potential*

    V_eff(r) = l(l + 1)/(2r²) − Z/r,

with a hard wall at `r = 0`. The first term is the centrifugal barrier: angular momentum costs kinetic energy, and the cost grows as the electron approaches the axis of rotation. The second is the Coulomb well. Their sum has a minimum for `l ≥ 1`, at `r = l(l + 1)/Z`, of depth `−Z²/(2l(l + 1))`. For `l = 0` there is no barrier, and the well is bottomless: `V → −∞` at the nucleus.

The substitution `u = rR` deserves a word. The probability of finding the electron in a thin shell between `r` and `r + dr` is `|R|² r² dr = u² dr`, because the shell's volume is `4πr² dr` and the `Y_l^m` are normalized on the sphere. So `u²` is the radial probability density, exactly as `|ψ|²` was in one dimension, and `∫₀^∞ u² dr = 1`. The condition `u(0) = 0` follows from `R` being finite at the origin.

Two features distinguish this problem from the finite well of Chapter 4. The potential tends to zero at infinity, so states with `E < 0` are bound and states with `E > 0` are free, as in the square well; but the well has no flat bottom and no edge, so there is no `z₀` that fixes a finite number of bound states. Indeed, a `1/r` tail binds infinitely many levels, crowding toward `E = 0`.

**Example 10.3** (Effective potentials for l = 1, 2, 3). The program minimizes `V_eff` numerically for each `l` and compares the minimum with the lowest level of that `l`, which (anticipating Section 10.2) is `−1/(2(l + 1)²)`:

{{OUT 10.3}}

Each minimum sits at `r = l(l + 1)`: at 2, 6 and 12 Bohr radii. The lowest level lies above the bottom of its well by `1/(2l(l + 1)²)`, the zero-point energy of the radial motion, as the oscillator ground state lay `½ħω` above the bottom of its parabola in Chapter 5. The gap shrinks relative to the depth as `l` grows: for large `l` the electron sits near the minimum, on what is nearly a classical circular orbit of radius `l(l + 1) ≈ n²`. That is Bohr's orbit, recovered as the limit of large angular momentum.

#### Behaviour at the Nucleus and Far Away

Two limits of the radial equation tell us the form of every solution before we solve it.

*Far away*, both terms of `V_eff` vanish and the equation becomes `u″ = −2Eu`. For a bound state `E < 0`; write `E = −κ²/2` with `κ > 0`. Then `u ~ e^{−κr}` or `e^{+κr}`, and only the decaying one is normalizable. The decay length `1/κ` is set by the binding energy: weakly bound states reach far out.

*Near the nucleus*, the centrifugal term dominates everything else, as `1/r²` beats `1/r` and a constant. The equation becomes `u″ = l(l + 1)u/r²`, which has power solutions `u = r^s` with `s(s − 1) = l(l + 1)`, that is `s = l + 1` or `s = −l`. Only `r^{l+1}` vanishes at the origin, so

    u ~ r^{l+1}  as r → 0,        u ~ e^{−κr}  as r → ∞.

Higher `l` keeps the electron further from the nucleus: the barrier pushes the wave function down like a power `r^{l+1}`, the steeper the larger `l`. Only s states (`l = 0`) have a nonzero density `|R(0)|²` at the nucleus, which is why they alone feel the details of the nucleus, the finite nuclear size, and the contact interaction that produces hyperfine structure.

The simplest function with both limits is `u = r e^{−κr}` for `l = 0`. Is it a solution? Insert it: `u′ = (1 − κr)e^{−κr}` and `u″ = (κ²r − 2κ)e^{−κr}`, so

    (Hu)/u = −½(κ² − 2κ/r) − Z/r = −κ²/2 + (κ − Z)/r.

The ratio `(Hu)/u` is called the *local energy*. For an eigenfunction it is the same constant, `E`, at every point. Here it is constant only if `κ = Z`, and then `E = −Z²/2`. The ground state of hydrogen is `u = 2r e^{−r}` (normalized), with `E = −½` hartree.

**Example 10.4** (The ground state by hand). The program computes the local energy of `u = r e^{−κr}` with a numerical second derivative, for the correct `κ = 1` and for a wrong `κ = 0.8`:

{{OUT 10.4}}

For `κ = 1` the local energy is `−½` everywhere: the function is an eigenfunction. For `κ = 0.8` it wanders from `−0.72` to `−0.37`, exactly as `−0.32 − 0.2/r` predicts: the function is too spread out, so near the nucleus the Coulomb attraction outweighs the curvature and the local energy is too low, while far out the opposite holds. The local energy is a sharp diagnostic. A trial function that is "almost right" shows it as a nearly flat local energy, and the variational method of Chapter 11 turns this observation into a systematic way to approximate the ground states of atoms we cannot solve.

#### Exercises

**Exercise 10.4.** Near the origin the radial equation also has the solution `u ~ r^{−l}`. Why is it rejected, for `l ≥ 1` and for `l = 0`?

<details><summary>Answer</summary>

For `l ≥ 1`, `∫ u² dr = ∫ r^{−2l} dr` diverges at `r = 0`, so the state cannot be normalized. For `l = 0`, `u → const`, so `R ~ 1/r` and `ψ ~ 1/r`, which is square integrable. But `∇²(1/r) = −4πδ³(r)`: inserting `ψ` into the Schrödinger equation leaves a delta function at the origin that nothing else in the equation can cancel. The function solves the equation everywhere except at the nucleus, which is not good enough.

</details>

**Exercise 10.5.** Derive the local energy `−κ²/2 + (κ − Z)/r` of `u = r e^{−κr}` and evaluate it at `r = 1`, `κ = 0.8`, `Z = 1`.

<details><summary>Answer</summary>

With `u′ = (1 − κr)e^{−κr}` and `u″ = κ(κr − 2)e^{−κr}`, the ratio `−½u″/u − Z/r` is `−½κ² + κ/r − Z/r`. At `r = 1`, `κ = 0.8`: `−0.32 − 0.2 = −0.52`, the second column of Example 10.4.

</details>

**Exercise 10.6.** Show that `u = r² e^{−r/2}` solves the radial equation for `l = 1`, `Z = 1`, and find its energy. Which state is it?

<details><summary>Answer</summary>

`u″ = (2 − 2r + r²/4)e^{−r/2}`, so the local energy is `−½(2/r² − 2/r + 1/4) + 1/r² − 1/r = −1/8`, a constant. The energy is `−1/8` hartree, and with no node, the function is the 2p state. The program evaluates the local energy at `r = 0.5, 2, 7` and gets `−0.125000` each time. Note that the `1/r²` and `1/r` terms cancel separately, the first by the centrifugal barrier, the second by the Coulomb potential.

</details>

## 10.2 The Spectrum and the Wave Functions

This sub chapter solves the radial equation exactly. The quantization of the energy comes from the requirement that a power series terminate, the same mechanism that gave the oscillator its ladder. The solutions are polynomials times exponentials, whose shapes and moments we then compute and check by quadrature.

### 10.2.1 Why the Series Must Terminate

The two limits of Section 10.1.2 suggest writing the solution as the product of both, times a correction.

#### The Power-Series Recursion

Write `E = −κ²/2` and factor out both limiting behaviours:

    u(r) = r^{l+1} e^{−κr} f(r).

Inserting this into the radial equation and dividing by `r^l e^{−κr}` leaves an equation for `f`:

    r f″ + 2(l + 1 − κr) f′ + 2[Z − κ(l + 1)] f = 0.

Try a power series `f = Σ c_k r^k`. The terms with `r f″` and `2(l + 1)f′` lower the power by one; the others keep it. Collecting the coefficient of `r^k` gives

    c_{k+1} [(k + 1)k + 2(l + 1)(k + 1)] = c_k [2κk − 2Z + 2κ(l + 1)],

or

    c_{k+1} = 2[κ(k + l + 1) − Z] / [(k + 1)(k + 2l + 2)] · c_k.

The recursion fixes every coefficient from `c₀`. Everything now depends on whether the series stops. If it does not, then for large `k` the ratio `c_{k+1}/c_k → 2κ/k`. That is the ratio of the coefficients of `e^{2κr} = Σ(2κr)^k/k!`, so the series grows like `e^{2κr}` and `u ~ e^{−κr}e^{2κr} = e^{+κr}`: the growing solution we rejected. The only escape is that the numerator vanish at some `k = n_r`:

    κ(n_r + l + 1) = Z,        n_r = 0, 1, 2, …

Then `c_{n_r+1} = 0`, all later coefficients vanish, and `f` is a polynomial of degree `n_r`. Define the *principal quantum number* `n = n_r + l + 1`. Then `κ = Z/n` and

    E_n = −Z²/(2n²) hartree = −13.605693 eV · Z²/n².

`n_r` counts the radial nodes: `f` is a polynomial of degree `n_r` whose roots all lie on the positive axis, a property of orthogonal polynomials. A level with given `n` and `l` therefore has `n − l − 1` radial nodes.

The argument is the one that quantized the oscillator in Chapter 5, where a Hermite series had to terminate or grow like `e^{x²}`. In both problems the quantum number counts nodes, and in both the energy is fixed by what happens at infinity, not by any wall.

**Example 10.5** (The 3s and 3p polynomials from the recursion). The program runs the recursion in exact rational arithmetic for `n = 3` and compares the resulting polynomial with the generalized Laguerre polynomial of Section 10.2.2 at several points:

{{OUT 10.5}}

For 3s the series is `f = 1 − 2r/3 + 2r²/27`, which vanishes at `r = (9 ∓ 3√3)/2`, at 1.90 and 7.10 Bohr radii: two radial nodes. For 3p it is `f = 1 − r/6`, with one node at `r = 6`. The recursion terminates exactly where `n − l − 1` predicts, and the polynomials agree with SciPy's Laguerre polynomials to rounding.

#### What Happens Between the Levels

The termination argument says that between the levels, the solution that is well behaved at the origin blows up at infinity. It is instructive to watch it happen. Start the radial equation at a small `r` with `u ≈ r − r²` (the behaviour near the nucleus for `l = 0`, `Z = 1`), integrate outward at a trial energy, and look at the result far away. This is the *shooting method*: the energy is adjusted until the solution lands on zero at infinity, like a gunner adjusting the elevation until the shell hits the target.

**Example 10.6** (Shooting either side of E = −1/2). The program integrates the `l = 0` equation with SciPy's `solve_ivp` at three energies:

{{OUT 10.6}}

At `E = −0.50` the solution is the decaying `r e^{−r}`, with `u(12) = 12e^{−12} = 7.4 × 10⁻⁵`. Two percent away, the solution swings off to `+42` or `−33`, with opposite signs on the two sides. Between the two signs lies the eigenvalue, which bisection would find to any accuracy. The growth is the `e^{+κr}` of the unterminated series made visible, and the sign change is the node count at work: at `E = −0.49` the solution has acquired a node (it crosses zero between `r = 4` and `r = 8`), the first sign of the 2s state, whose energy lies above.

The comparison with a guitar string is close. A string clamped at both ends sounds only at its harmonics; between them, no standing wave satisfies both clamps. The atom's "clamps" are the origin and infinity, and the harmonics are the Bohr levels. The difference is that the atom's levels crowd together toward `E = 0` instead of spreading apart, because the Coulomb well widens as the energy rises.

#### Energy Levels and Degeneracy

The energy `E_n = −Z²/(2n²)` depends only on `n`, not on `l`. For a given `n` the allowed `l` run from 0 to `n − 1` (since `n_r = n − l − 1 ≥ 0`), and each `l` has `2l + 1` values of `m`. The number of states with energy `E_n` is

    Σ_{l=0}^{n−1} (2l + 1) = n²,

or `2n²` when the two spin states of Chapter 8 are counted. The notation names the states by `n` and a letter for `l`: s, p, d, f for `l = 0, 1, 2, 3`. So the `n = 2` level contains 2s and the three 2p states, and the `n = 3` level contains 3s, 3p and 3d.

**Example 10.7** (The Bohr levels and their degeneracy). `hydrogen_energy_ev(n, z)` returns `−Z²R∞hc/n²` in eV (with an optional nuclear mass, Section 10.3.1):

{{OUT 10.7}}

The levels converge to zero like `1/n²`: the `n = 1 → 2` step is three quarters of the ionization energy, and all higher levels crowd into the last quarter. He⁺ and Li²⁺ have the same ladder, scaled by `Z²`. The degeneracy column, 1, 4, 9, 16, 25, is the structure of the periodic table in embryo: doubled for spin, it gives 2, 8, 18, 32, the lengths of the shells. (Real atoms fill those shells in a different order, because screening splits the `l` levels, as Section 10.2.3 shows.)

#### Exercises

**Exercise 10.7.** Show that if the series does not terminate, `c_{k+1}/c_k → 2κ/k`, and explain why this means `u ~ e^{κr}`.

<details><summary>Answer</summary>

For large `k` the numerator of the recursion is `≈ 2κk` and the denominator `≈ k²`, so the ratio tends to `2κ/k`. The coefficients of `e^{2κr}` are `(2κ)^k/k!`, with ratio `2κ/(k + 1) ≈ 2κ/k`. Two power series whose coefficient ratios agree at large `k` grow at the same rate, so `f ~ e^{2κr}` up to a power of `r`, and `u = r^{l+1}e^{−κr}f ~ e^{+κr}`, which is not normalizable.

</details>

**Exercise 10.8.** Prove `Σ_{l=0}^{n−1}(2l + 1) = n²`. How many states does the `n = 4` level of hydrogen hold, with spin?

<details><summary>Answer</summary>

The sum of the first `n` odd numbers: `2 · n(n − 1)/2 + n = n²`. Geometrically, the odd numbers are the L-shaped layers of an `n × n` square. For `n = 4`: 16 orbital states, 32 with spin.

</details>

**Exercise 10.9.** Find the ground-state energy and ionization energy of Li²⁺ (`Z = 3`), and the wavelength of its `2 → 1` line, for an infinitely heavy nucleus.

<details><summary>Answer</summary>

`E₁ = −9 × 13.6057 = −122.451 eV`, so the ionization energy is 122.451 eV. The `2 → 1` photon has `9 × (3/4) × 13.6057 eV`, and the wavelength is `121.568 nm/9` without the reduced mass, `13.500 nm`, in the extreme ultraviolet.

</details>

### 10.2.2 The Radial Functions

The terminating polynomials have a name, and with them the radial functions have a closed form. This section writes it down, checks it, and reads off what the functions say about where the electron is.

#### Laguerre Polynomials and Normalization

The polynomial `f` of Section 10.2.1, written in the variable `ρ = 2Zr/n`, is a *generalized Laguerre polynomial* `L_{n−l−1}^{2l+1}(ρ)`, one of a classical family of orthogonal polynomials. With the normalization that makes `∫ R² r² dr = 1`, the radial functions are

    R_nl(r) = √((2Z/n)³ (n − l − 1)!/(2n (n + l)!)) e^{−ρ/2} ρ^l L_{n−l−1}^{2l+1}(ρ),        ρ = 2Zr/n.

The first few, for `Z = 1`, are

    R₁₀ = 2e^{−r},    R₂₀ = (1/√2)(1 − r/2)e^{−r/2},    R₂₁ = (1/√24) r e^{−r/2}.

The course evaluates the formula in `hydrogen_radial_function`:

```python
rho = 2 * z * np.asarray(r, dtype=float) / n
norm = np.sqrt((2 * z / n) ** 3 * factorial(n - l - 1) / (2 * n * factorial(n + l)))
return norm * np.exp(-rho / 2) * rho**l * special.eval_genlaguerre(n - l - 1, 2 * l + 1, rho)
```

SciPy's `eval_genlaguerre(k, α, x)` uses the modern convention for `L_k^α`. Older physics texts use a different normalization of the Laguerre polynomials, with an extra factor `(n + l)!`, which is a common source of wrong prefactors when formulas are copied between books. Checking the normalization numerically removes that risk.

Expectation values follow by integration. The mean radius has the closed form

    ⟨r⟩_nl = (a₀/2Z) [3n² − l(l + 1)],

which `hydrogen_mean_radius(n, l)` returns in units of `a₀/Z`: 1.5 for 1s, 6 for 2s, 5 for 2p.

**Example 10.8** (Normalization and mean radius by quadrature). The program integrates `R² r²` and `R² r³` with SciPy's adaptive `quad` from 0 to infinity:

{{OUT 10.8}}

Every norm is 1 to ten digits, and every mean radius matches the closed form. Two trends are worth reading off. The size grows like `n²`: 1.5, about 6, about 13 Bohr radii for `n = 1, 2, 3`, so the `n = 3` electron is nine times further out than the ground state. And within a shell, higher `l` means a *smaller* mean radius: 3d (10.5) is more compact on average than 3s (13.5). The s electron has the widest range, reaching both closest to the nucleus and furthest out.

#### Reading the Radial Densities

The function to look at is not `R` but the radial probability density `P(r) = r² R² = u²`, the probability per unit radius. Its peak is the *most probable radius*. For the states with the largest `l` in each shell, `l = n − 1`, the polynomial is a constant and `P ∝ r^{2n} e^{−2r/n}`, which peaks at `r = n²`: exactly Bohr's orbit radius. These "circular" states are the closest quantum analogue of Bohr's orbits. States with smaller `l` have `n − l − 1` nodes, spheres on which the electron is never found, separating `n − l` humps of probability.

The notebook plots `P(r)` for 1s to 3d. In words: 1s is a single hump peaking at `r = 1` with a long tail; 2s has a small inner hump inside `r = 2` and a large outer one near `r = 5`; 2p is a single hump at `r = 4`; and the `n = 3` states have three, two and one humps for s, p and d.

**Example 10.9** (Peaks and nodes of the radial densities). The program maximizes `P(r)` for the circular states and finds the zeros of `R` with Brent's root finder:

{{OUT 10.9}}

The peaks sit at `n²` = 1, 4, 9 and the nodes where the polynomials of Example 10.5 vanish. The mean radius always lies beyond the peak, because the exponential tail is long and pulls the average outward: 1.5 against 1 for 1s. "The radius of the hydrogen atom" is therefore not one number. The most probable radius is `a₀`, the mean radius `1.5a₀`, and the electron spends a quarter of its time beyond `2a₀` (Exercise 10.10).

#### The Virial Theorem

Two more expectation values have simple closed forms. The mean inverse radius is `⟨1/r⟩ = Z/n²`, so the mean potential energy is `⟨V⟩ = −Z⟨1/r⟩ = −Z²/n² = 2E_n`. The kinetic energy is then `⟨T⟩ = E_n − ⟨V⟩ = −E_n`. These are the statements of the *virial theorem* for the Coulomb potential:

    ⟨T⟩ = −E,        ⟨V⟩ = 2E.

They hold in classical mechanics for time averages over a Kepler orbit, and in quantum mechanics for expectation values in stationary states. For a potential `V ∝ r^s` the general virial theorem reads `2⟨T⟩ = s⟨V⟩`; with `s = −1` it gives the relations above, and with `s = 2` it gives the equal sharing of the oscillator's energy, `⟨T⟩ = ⟨V⟩`, found in Chapter 5.

The theorem has a striking consequence: the more tightly bound the electron (the more negative `E`), the *larger* its kinetic energy. Binding an electron more strongly makes it move faster. The uncertainty argument of Section 10.1.1 said the same thing: confinement costs kinetic energy, and the attraction pays for it twice over.

**Example 10.10** (The virial theorem: ⟨T⟩ = −E, ⟨V⟩ = 2E). The program computes `⟨1/r⟩` by quadrature and the kinetic energy independently as `∫[½u′² + l(l + 1)u²/(2r²)] dr`, with `u′` by central differences:

{{OUT 10.10}}

The kinetic energy equals `−E_n` and the potential energy `2E_n` for every state, s or not. 2s and 2p have different shapes but the same `⟨T⟩` and `⟨V⟩`, as they must, since they have the same energy and the virial theorem fixes the split.

#### Exercises

**Exercise 10.10.** What is the probability of finding the 1s electron farther than `2a₀` from the nucleus?

<details><summary>Answer</summary>

`P = ∫₂^∞ 4r² e^{−2r} dr`. Integrating by parts, `∫_a^∞ 4r² e^{−2r} dr = e^{−2a}(2a² + 2a + 1)`, which for `a = 2` is `13e^{−4} = 0.238103`. The program confirms it by quadrature.

</details>

**Exercise 10.11.** Compute `⟨r⟩` and the most probable radius of the 4f state, and compare them with Bohr's `n²`.

<details><summary>Answer</summary>

`⟨r⟩ = (48 − 12)/2 = 18`, and since `l = n − 1`, `P ∝ r⁸e^{−r/2}` peaks at `r = 16 = n²`. The program finds 18.000000 and 16.000000. The ratio `⟨r⟩/r_peak = 1 + 1/(2n)` tends to 1 for large `n`: the circular states become sharp rings, as the correspondence principle requires.

</details>

**Exercise 10.12.** Compute the probability that the 2s and the 2p electron are inside `r = 1`. What does the ratio suggest about an atom with a core of inner electrons?

<details><summary>Answer</summary>

`P_2s(r < 1) = 1 − (21/8)e^{−1} = 0.03432` and `P_2p(r < 1) = 1 − (65/24)e^{−1} = 0.00366`, a ratio of 9.38. The 2s electron *penetrates* the region near the nucleus far more than 2p, although its mean radius is larger. In an atom whose inner electrons screen the nucleus, 2s sees more of the unscreened charge and is bound more strongly than 2p. Section 10.2.3 shows this in a model of lithium.

</details>

### 10.2.3 Accidental Degeneracy

The `n²` degeneracy is larger than rotational symmetry requires. Rotations alone guarantee only that the `2l + 1` states of one `l` share an energy, as for any central potential in Chapter 9. That 2s and 2p coincide is extra, and physicists call such a coincidence *accidental*, although in this case there is nothing accidental about it.

#### Closed Orbits and the Runge–Lenz Vector

The classical Kepler problem has a peculiarity that almost every other central force lacks: its bound orbits close. A planet returns to the same perihelion orbit after orbit, so the ellipse does not rotate. For a general central force the orbit is a rosette whose perihelion advances each turn. The closing is enforced by a conserved quantity beyond energy and angular momentum, the *Runge–Lenz vector*

    A = p × L − m k r̂        (for V = −k/r),

which points from the force centre to the perihelion and has length `m k e`, with `e` the eccentricity. If `A` is conserved, the perihelion cannot move.

In quantum mechanics a conserved quantity is an operator that commutes with `H`, and more symmetry means more degeneracy. Pauli (1926) used the quantum Runge–Lenz vector to derive the hydrogen spectrum algebraically, within Heisenberg's matrix mechanics and almost simultaneously with Schrödinger's wave equation: the components of `L` and of a rescaled `A` together generate the rotations of a four-dimensional space, and the `n²` degeneracy is the dimension of the representations of that larger group. Raising `L` within a shell (2s to 2p, say) is precisely what `A` does. Among potentials that vanish at infinity, the inverse-square force is the only one with this hidden symmetry. The isotropic oscillator of Chapter 9, whose orbits are also closed ellipses (centred on the origin), is the other famous exception, with its own hidden symmetry and its own extra degeneracy `(N + 1)(N + 2)/2`.

The link between closed orbits and degeneracy can be seen directly by spoiling it. Add a small attractive `−β/r²` term to the Coulomb potential. Classically, the orbit equation keeps its form with the angle rescaled by `γ = √(1 − 2β/L²)`, so the perihelion advances by `2π(1/γ − 1)` per orbit. Quantum mechanically, `−β/r²` simply adds to the centrifugal term: `l(l + 1)/2 − β = l′(l′ + 1)/2` with a non-integer `l′`, and the termination condition gives `E = −1/(2(n_r + l′ + 1)²)`. Since `l′ < l` by an amount that depends on `l`, states of the same `n` but different `l` no longer coincide.

**Example 10.11** (A 1/r² perturbation: orbits precess, levels split). The program integrates a classical orbit (`r = 1`, `v = 0.8` perpendicular, so `L = 0.8`) for six revolutions with and without `β = 0.05`, and solves the quantum radial equation for the same potential with `radial_levels_log` (Section 10.4) and Richardson extrapolation:

{{OUT 10.11}}

Without the perturbation the aphelion does not move to eight digits, and the Runge–Lenz vector stays at `(−0.36, 0)`, its length equal to the eccentricity `√(1 + 2EL²) = 0.36`. With it, the ellipse turns by `0.557080` radian per orbit, 31.92°, as predicted, and `A` swings around. The quantum levels shift by different amounts for different `l`: 3p moves to `−0.05683` and 3d to `−0.05631`, so the `n = 3` level splits. Classical precession and quantum splitting are two faces of one broken symmetry.

The general relativistic perihelion advance of Mercury and the fine structure of hydrogen (Section 10.3.2) are both, in this sense, small `1/r²`-like corrections that spoil the perfect closure of Kepler's ellipse.

#### Screening Splits the Shell

In a real atom with more than one electron, the outer electron does not see a bare `−Z/r`. Near the nucleus it feels the full charge `Z`; far away, the inner electrons screen all but one unit of it, and it feels `−1/r`. A potential that interpolates between the two is not `1/r`, and the `l`-degeneracy breaks. The states that penetrate the inner core, the s states, are bound more strongly than p, and p more than d.

A simple model of lithium (`Z = 3`, two inner electrons) is

    V(r) = −[1 + 2e^{−r/b}]/r,

which is `−3/r` at small `r` and `−1/r` beyond a few `b`. With `b = 0.5 a₀` the core is about the size of the helium-like 1s² shell. The valence electron occupies the second s level, since the first is taken by the core (by the Pauli principle of Chapter 12).

**Example 10.12** (A lithium-like model potential). The program finds the levels with the log-grid solver and checks them with a second method, the uniform-grid `radial_levels_uniform` at two spacings with Richardson extrapolation:

{{OUT 10.12}}

The two solvers agree to `4 × 10⁻⁷` hartree. The `n = 2` shell has split: 2s at `−0.201` hartree, 2p at `−0.134`, while hydrogen has both at `−0.125`. In the `n = 3` shell the order is 3s below 3p below 3d, and 3d is almost exactly hydrogenic, because a d electron hardly enters the core. The 2p → 2s transition of the model has a wavelength of 677 nm, in the red. Real lithium's famous red line, the 2p → 2s resonance line that colours a lithium flame crimson, lies at 670.8 nm. A two-parameter model gets within one percent, because the physics, penetration of the core by the s electron, is right.

This is why the periodic table fills 4s before 3d: screening lifts the d levels above the next s level. The `n²` degeneracy is a property of the pure Coulomb field alone, a delicate symmetry that any departure from `1/r` destroys.

#### Exercises

**Exercise 10.13.** Compare the degeneracy pattern of the isotropic oscillator (`E = ħω(2n_r + l + 3/2)`, Chapter 9) with that of hydrogen. Which values of `l` share a level in each?

<details><summary>Answer</summary>

In the oscillator, level `N = 2n_r + l` contains `l = N, N − 2, …, 1` or `0`: only `l` of the same parity, with degeneracy `(N + 1)(N + 2)/2` (1, 3, 6, 10, …). In hydrogen, level `n` contains every `l = 0 … n − 1`, with degeneracy `n²` (1, 4, 9, 16, …). Both exceed what rotation symmetry alone requires, both have classical orbits that close, and both owe it to a hidden symmetry: SU(3) for the oscillator, four-dimensional rotations for hydrogen. Bertrand's theorem of classical mechanics says these are the only two central forces whose bounded orbits all close.

</details>

**Exercise 10.14.** The notebook suggests replacing `−1/r` by the screened (Yukawa) potential `−e^{−r/3}/r`. Run `radial_levels_log` for `l = 0` and `l = 1`. How many bound states are there? What happens for a screening length of 3.5?

<details><summary>Answer</summary>

With screening length 3 there is only one bound state, the 1s level at `−0.2368` hartree. The second `l = 0` eigenvalue, `+9.8 × 10⁻⁵`, is positive: it is a state of the discretized continuum, confined by the outer wall at `r = 200`, not a bound state. There is no bound p state either. Screening cuts off the `1/r` tail, and with it the infinite ladder of levels. With screening length 3.5 a second s state binds, just barely, at `−5.4 × 10⁻⁴`. To see the `l`-degeneracy break, the screening must be weak enough to leave the `n = 2` shell bound, or the model must keep a `−1/r` tail, as Example 10.12's does.

</details>

**Exercise 10.15.** In Example 10.12 the model 3d level differs from hydrogen's by only `−5.7 × 10⁻⁵` hartree. Explain why, using the small-`r` behaviour of `u`.

<details><summary>Answer</summary>

Near the nucleus `u ~ r^{l+1}`, so the probability inside the core radius `b` scales like `b^{2l+3}`: for hydrogen's 3d it is `6.5 × 10⁻⁶` even within `r < 1`. The 3d electron sees the extra `−2e^{−r/b}/r` only where it barely exists, so its energy is almost the hydrogen value `−1/18`. The program prints the difference as `−5.67 × 10⁻⁵` hartree.

</details>

## 10.3 Real Atoms: Reduced Mass and Spectral Lines

The levels `−13.6 eV/n²` are those of an electron bound to an infinitely heavy point charge. A real spectrometer measures something slightly different, and in spectroscopy "slightly" means the difference between agreement and disagreement in the sixth digit. This sub chapter adds the motion of the nucleus, converts levels into wavelengths, and takes care of the most common error in the subject: comparing a vacuum wavelength with an air wavelength.

### 10.3.1 The Reduced Mass

A proton is 1836 times heavier than an electron, but not infinitely heavy. Both particles orbit their common centre of mass.

#### Separating the Centre of Mass

For two particles with masses `m_e` and `M` interacting through `V(|r_e − r_N|)`, introduce the centre-of-mass coordinate `R = (m_e r_e + M r_N)/(m_e + M)` and the relative coordinate `r = r_e − r_N`. The kinetic energy splits exactly into a part for each:

    p_e²/(2m_e) + p_N²/(2M) = P²/(2(m_e + M)) + p²/(2μ),        μ = m_e M/(m_e + M).

The centre of mass moves freely, like a single particle of mass `m_e + M`, and the relative motion is that of a single particle of the *reduced mass* `μ` in the potential `V(r)`. The hydrogen problem is unchanged except that `m_e → μ`. Since `E_h ∝ m_e`, every level is multiplied by

    μ/m_e = 1/(1 + m_e/M).

A seesaw is a good picture. Two children of unequal weight balance at a point near the heavier one, and both move when the seesaw tips. The heavy nucleus wobbles slightly as the electron moves, and that wobble carries a fraction `m_e/(m_e + M)` of the kinetic energy that would otherwise be the electron's. The Bohr radius grows by the same small factor, `a₀ → a₀ m_e/μ`.

`reduced_mass_factor(nuclear_mass)` returns `μ/m_e` for a nucleus of mass `M` in kg, and 1 for `None` (infinite mass); `hydrogen_energy_ev` applies it.

**Example 10.13** (Hydrogen's reduced mass). With the CODATA masses of the proton and the deuteron:

{{OUT 10.13}}

The correction is half a part in a thousand, 7.4 meV for the hydrogen ground state. That is large by spectroscopic standards: a good grating spectrometer resolves one part in `10⁵`, a laser spectrometer one part in `10¹²` or better. The correction is also different for different isotopes. Deuterium, with a nucleus twice as heavy, is shifted by half as much: 3.7 meV.

#### Isotope Shifts and the Discovery of Deuterium

Because the Rydberg constant depends on the nuclear mass, the lines of hydrogen and deuterium sit at slightly different wavelengths. Since `λ ∝ 1/μ`, the ratio is

    λ_D/λ_H = (1 + m_e/M_D)/(1 + m_e/M_H),

and to first order the shift is `Δλ ≈ λ(m_e/M_H − m_e/M_D)`, about a quarter of a part in a thousand. Urey, Brickwedde and Murphy (1932) used exactly this prediction to discover deuterium. They concentrated the heavy isotope by evaporating liquid hydrogen and looked for faint companions of the Balmer lines on the short-wavelength side, at the computed offsets. The companions were there.

**Example 10.14** (H-alpha of hydrogen and deuterium).

{{OUT 10.14}}

The deuterium line is 0.1786 nm to the blue of the hydrogen line, and the first-order formula gives 0.1787 nm. An offset of almost two ångströms is easily resolved by a grating, which is why the discovery was possible in 1932. Astronomers use the same shift to measure the deuterium-to-hydrogen ratio in interstellar gas, a number fixed in the first minutes after the Big Bang.

#### Exercises

**Exercise 10.16.** Compute the vacuum wavelength of the `2 → 1` line of He⁺, using the α-particle mass for the reduced mass.

<details><summary>Answer</summary>

`1/λ = 4R∞(3/4)/(1 + m_e/m_α)`, which gives `λ = 30.3797 nm`. It is close to a quarter of Lyman α but not equal to it: `121.568/4 = 30.3921 nm`, because the hydrogen value carries the proton's reduced mass and the helium one the α-particle's, four times heavier.

</details>

**Exercise 10.17.** Positronium is a bound electron and positron (the electron's antiparticle, of equal mass). Find its ground-state energy and the wavelength of its `2 → 1` line.

<details><summary>Answer</summary>

`μ = m_e/2`, so every level is halved: `E₁ = −6.8028 eV`, and the `2 → 1` line is at twice the infinite-mass Lyman α wavelength, `243.005 nm`. The reduced mass is no small correction here; it is a factor of 2.

</details>

**Exercise 10.18.** In muonic hydrogen a muon (207 times heavier than the electron) replaces the electron. Find `μ/m_e`, the Bohr radius, the ground-state energy and the `2 → 1` photon energy and wavelength.

<details><summary>Answer</summary>

`μ/m_e = 185.84`, so the radius is `a₀/185.84 = 284.7 fm`, only a few hundred times the radius of the proton, and `E₁ = −2528.5 eV`. The `2 → 1` photon has 1.896 keV, a wavelength of 0.6538 nm, in the X-ray range. Because the muon orbits so close to the proton, its levels are sensitive to the proton's size, and muonic hydrogen spectroscopy measures that size precisely.

</details>

### 10.3.2 Lines in Vacuum and in Air

An atom emits a photon when the electron drops from a higher level to a lower one. The photon carries the energy difference, and its wavelength follows from `E = hc/λ`, as in Chapter 1.

#### The Rydberg Formula and the Series

For a transition from `n₂` to `n₁ < n₂`, the photon energy is `E_{n₂} − E_{n₁}` and

    1/λ = R_H Z² (1/n₁² − 1/n₂²),        R_H = R∞ μ/m_e,

with `R∞ = E_h/(2hc) = 1.0973731568 × 10⁷ m⁻¹` the Rydberg constant. This is the formula Rydberg and Balmer found empirically, now derived. The lines group into *series* by their lower level: the Lyman series ends on `n₁ = 1` and lies in the ultraviolet; the Balmer series ends on `n₁ = 2` and is the only one with lines in the visible; the Paschen series ends on `n₁ = 3`, in the infrared. Each series converges to a *series limit* at `n₂ → ∞`, where the upper electron is just free: `λ_∞ = n₁²/R_H`.

`hydrogen_line_nm(n_lower, n_upper, z, nuclear_mass)` computes the line from the two Bohr energies, with the proton's mass by default:

```python
de = (hydrogen_energy_ev(n_upper, z, nuclear_mass)
      - hydrogen_energy_ev(n_lower, z, nuclear_mass)) * EV
return H_PLANCK * C_LIGHT / de * 1e9
```

**Example 10.15** (Lines and series limits from the Rydberg formula). The program checks each wavelength against the Rydberg formula evaluated directly with SciPy's `R∞`:

{{OUT 10.15}}

Lyman α, the brightest line in the universe, is at 121.568 nm, deep in the ultraviolet, where air absorbs it. Hα, the red line that gives emission nebulae their colour, is at 656.470 nm, and Hβ, blue-green, at 486.274 nm. The Balmer limit at 364.7 nm is the edge of the visible; all Balmer lines crowd toward it.

#### The Refractive Index of Air

The wavelengths above are *vacuum* wavelengths: the length of one cycle of the wave in empty space. A spectrometer in a laboratory measures the wavelength in air, where light travels slower by the refractive index `n_air`, and the wavelength is shorter by the same factor: `λ_air = λ_vac/n_air`. With `n_air − 1 ≈ 2.8 × 10⁻⁴`, the difference is about 0.2 nm in the visible, a thousand times larger than the precision of a spectral table. By a long-standing convention, tables list wavelengths above 200 nm in standard air (15 °C, 101.325 kPa) and below 200 nm in vacuum.

The refractive index of air depends on wavelength, because air's molecules respond differently to different frequencies. Edlén (1966) fitted it with a dispersion formula, later revised and adopted for astronomy (Morton 2000). The course implements the revised form in `air_refractive_index`:

```python
s2 = (1e3 / vacuum_nm) ** 2                                  # (1/μm)²
return 1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2)
```

The function refuses wavelengths below 200 nm with a `ValueError`. That is a design choice worth copying: Lyman α has no conventional air wavelength, since air is opaque to it, and a function that silently returned a number would invite the error the convention exists to prevent.

**Example 10.16** (The Balmer series in standard air). The program converts the first six Balmer lines and the limit, and cross-checks each air wavelength against Edlén's original 1966 coefficients:

{{OUT 10.16}}

The two versions of the formula agree to `10⁻⁴` nm. Hα moves from 656.470 nm in vacuum to 656.288 nm in air. The familiar value 656.28 nm, quoted in every astronomy text, is the measured air wavelength; the vacuum value from the Bohr levels differs from it by 0.19 nm. Comparing a computed vacuum wavelength with a tabulated air wavelength would produce a "discrepancy" of 280 parts per million, ten times larger than the fine-structure corrections that the Bohr levels leave out (Exercise 10.19). The rule is short: always say which medium you mean.

A swimmer's view of the pool floor is a fair analogy. The floor looks closer than it is, because light bends at the surface; nobody concludes that the pool is shallower. An air wavelength is the same wave seen through a slightly denser medium, not a different line.

#### Beyond the Bohr Levels

The Bohr levels are not the end. The electron's speed `αc` is small but not zero, and relativistic kinematics, the spin–orbit coupling of the electron's magnetic moment (Chapter 8) to its orbital motion, and a contact term for s states shift each level by an amount of relative order `α² ≈ 5 × 10⁻⁵`. Together they form the *fine structure*. Dirac's relativistic equation gives, to order `α²`,

    E_nj = −(1/2n²) [1 + (α²/n²)(n/(j + ½) − 3/4)]  hartree,

where `j = l ± ½` is the total angular momentum. The levels now depend on `j`, so the `n = 2` shell splits into `2p₃/₂` above the degenerate pair `2s₁/₂`, `2p₁/₂`. (A still smaller effect of quantum electrodynamics, the Lamb shift, separates those two by about 1 GHz.) The derivation belongs to a second course; here we only measure the size.

**Example 10.17** (The size of fine structure).

{{OUT 10.17}}

The `n = 2` splitting is `α²/32` hartree, 45 μeV or 10.9 GHz, about `2.4 × 10⁻⁵` of the spacing between the `n = 2` and `n = 3` levels. The ground state is lowered by `α²/8` hartree, 0.18 meV. These are small numbers, but they are larger than the precision of the measured lines, and Exercise 10.19 shows that they move the components of Hα by up to 0.017 nm. That is why the measured Hα in air is 656.28 nm and not the 656.288 nm of the Bohr levels.

#### Exercises

**Exercise 10.19.** With the Dirac energies, find how far the five `j`-components of Hα (`3, j′ → 2, j`) move from the Bohr wavelength. Show that, to first order in `α²`, each shift is `−λ(72/5)ΔE_fs`, with `ΔE_fs` the fine-structure change of the transition energy in hartree.

<details><summary>Answer</summary>

Since `λ = hc/ΔE` and the Bohr transition energy is `1/8 − 1/18 = 5/72` hartree, a change `ΔE_fs` gives `δλ = −λ ΔE_fs/(5/72) = −λ(72/5)ΔE_fs`. The five components (`j′, j` = ½ ½, ½ 3/2, 3/2 ½, 3/2 3/2, 5/2 3/2) move by −0.0127, +0.0031, −0.0173, −0.0016 and −0.0032 nm: from `−0.0173 nm` (`3p₃/₂ → 2s₁/₂`) to `+0.0031 nm` (`3s₁/₂ → 2p₃/₂`). Four of the five move to shorter wavelengths, so the observed blend sits slightly below the Bohr value of 656.288 nm in air, and tables round it to 656.28 nm.

</details>

**Exercise 10.20.** The ion He⁺ has a strong line in the spectra of hot stars at 468.6 nm. Identify the transition and compute its wavelength in vacuum and in air.

<details><summary>Answer</summary>

With `Z = 2`, `1/λ = 4R_He(1/9 − 1/16)` for `4 → 3`: vacuum 468.716 nm and, with `air_refractive_index`, 468.585 nm in air. This is the He II line at 468.6 nm that astronomers use to identify the hottest stars.

</details>

**Exercise 10.21.** He⁺ lines ending on `n = 4` (the Pickering series) were once thought to belong to hydrogen. Compare He⁺ `6 → 4` with Hα. Why are they almost, but not exactly, equal?

<details><summary>Answer</summary>

`Z²(1/16 − 1/36) = 4(1/16 − 1/36) = 1/4 − 1/9`, exactly Hα's factor. With infinite nuclear masses the lines would coincide. The reduced masses differ: He⁺ `6 → 4` is at 656.202 nm, Hα at 656.470 nm (vacuum), 0.267 nm apart. Measuring that offset was one of the first triumphs of Bohr's theory: it showed the Pickering lines came from helium.

</details>

## 10.4 Computing Hydrogen on a Grid

Hydrogen has a closed-form solution, so why compute it numerically? Because no other atom does. Helium, lithium, every molecule needs a numerical radial solver, and hydrogen is where such a solver is tested, against a known answer. This sub chapter builds the course's solver, `radial_levels_log`, measures its errors and explains each one, and then shows how a naive grid fails, in a direction that intuition does not expect.

### 10.4.1 The Logarithmic Grid

The finite-difference matrix of the earlier chapters works on a uniform grid. Hydrogen asks it to resolve two very different length scales at once.

#### Two Scales at Once

The 1s function varies on the scale `a₀/Z` at the nucleus, and for heavier atoms the inner electrons are `Z` times more compact still. The `n = 4` states reach 40 `a₀`, and their tails further. A uniform grid that resolves the nucleus would waste most of its points far out; one sized for the tails would see the nucleus as a single point.

The remedy is a grid whose spacing grows with `r`. On a *logarithmic grid*, `r = r_min eˣ` with `x` uniform, the spacing is `dr = r dx`: proportional to the distance from the nucleus. Every factor of `e` in `r` gets the same number of points, as a slide rule gives every factor of 10 the same length. A logarithmic grid is to radius what a decibel scale is to loudness, and for the same reason: the structure of the problem is spread over many orders of magnitude.

`log_grid(n, r_min, r_max)` builds it on top of the core's uniform `grid`:

```python
x, dx = grid(n, np.log(r_max / r_min), centered=False)
return r_min * np.exp(x), dx
```

**Example 10.18** (Where the logarithmic grid puts its points). With the defaults `n = 4000`, `r_min = 10⁻⁸`, `r_max = 200`:

{{OUT 10.18}}

The spacing grows from `6 × 10⁻¹¹ a₀` at the inner end to `0.24 a₀` at `r = 40`. A uniform grid with the same 4000 points would have `h = 0.05` and only 20 points inside one Bohr radius, where the 1s electron spends a third of its time; the log grid has 3107. It may seem extravagant that 1942 points lie below `10⁻³ a₀`, a region where nothing of interest happens. They are the price of a tiny `r_min`, which Section 10.4.2 shows is worth paying: the inner wall at `r_min` shifts the s levels by an amount proportional to `r_min`.

#### The Change of Variables

On the log grid the radial equation must be rewritten in `x`. With `r = eˣ` (up to the factor `r_min`) the chain rule gives `d/dr = r⁻¹ d/dx`, and a first-derivative term appears in `u″`. The substitution `u = √r χ(x)` removes it. A short calculation gives `d²u/dr² = r^{−3/2}(χ″ − χ/4)`, and multiplying the radial equation by `r^{3/2}` yields

    −½ χ″ + [(l + ½)²/2 + r² V(r)] χ = E r² χ.

The centrifugal term `l(l + 1)/2` and the leftover `1/8` from the substitution combine into `(l + ½)²/2`. The equation in `x` has no first derivative, so the core's three-point stencil applies, with spacing `dx`. But the energy now multiplies `r²χ`, not `χ`. The discretized problem is a *generalized* eigenproblem

    A χ = E B χ,        B = diag(r_i²),

with `A` the tridiagonal matrix of the left side. Both matrices are symmetric, and `B` is positive definite, so the eigenvalues are real and the eigenvectors are orthogonal in the inner product weighted by `B`. That weight is the measure `u² dr = χ² r² dx` of the probability: normalization on the grid reads `Σ u_i² r_i dx = 1`.

**Example 10.19** (Log-grid eigenvectors against r R_nl). The solver returns `u_i = √r_i χ_i`, normalized as above. The program compares them with the closed form `r R_nl` at every grid point:

{{OUT 10.19}}

The computed eigenvectors agree with the exact functions to a few millionths everywhere, from `10⁻⁸` to 200 Bohr radii, and are normalized to twelve digits. The change of variables is not an approximation; the only error left is the stencil's `O(dx²)`, which Section 10.4.2 measures.

#### Shift-Invert and Conditioning

The obvious way to solve `Aχ = EBχ` is to turn it into an ordinary symmetric problem: with `y = B^{1/2}χ`, it becomes `My = Ey` with `M = B^{−1/2}AB^{−1/2}`, still tridiagonal. That is a trap. The entries of `M` are those of `A` divided by `r_i r_j`, and near `r_min = 10⁻⁸` that division turns `1/dx² ≈ 3 × 10⁴` into about `3 × 10²⁰`. A symmetric eigensolver guarantees eigenvalues with an absolute error of about `ε‖M‖`, where `ε = 2.2 × 10⁻¹⁶` is the machine precision. With `‖M‖ ≈ 6 × 10²⁰`, that guarantee permits errors of `10⁵` hartree in levels of size `½`.

`radial_levels_log` avoids the trap with *shift-invert*. Pick a shift `σ` below the whole spectrum and solve instead

    (A − σB)⁻¹ B χ = θ χ,        θ = 1/(E − σ).

The levels nearest `σ` become the largest `θ`, which an iterative solver (SciPy's `eigsh`, Lanczos's method) finds first and fast. The huge entries of `A` are now only *factored*, in the matrix `A − σB`, which is positive definite when `σ` lies below every level. They are never subtracted from the small numbers we want. The wanted levels appear as the *largest* eigenvalues `θ` of the inverted problem, and an eigensolver's error of about `ε` times the largest eigenvalue is then a relative error of `ε` in exactly the eigenvalues we care about. The core of the function is short:

```python
diag = 1 / dx**2 + (l + 0.5) ** 2 / 2 + r**2 * potential(r)
off = np.full(n - 1, -0.5 / dx**2)
a = sparse.diags([off, diag, off], [-1, 0, 1], format="csc")
b = sparse.diags(r**2, format="csc")
w, chi = eigsh(a, k, M=b, sigma=shift, which="LM", v0=np.ones(n))
```

The default `shift = −1` lies below the hydrogen ground state; for the lithium model of Example 10.12, whose core level is at `−1.94`, the program passes `shift = −5`.

**Example 10.20** (The naive reduction against shift-invert). The program builds `M` for `l = 0` and asks two LAPACK tridiagonal solvers for its lowest eigenvalues, then compares with shift-invert:

{{OUT 10.20}}

Bisection, which counts eigenvalues below trial values with a tolerance set by `‖M‖`, returns garbage of exactly the size the error bound allows. The QL iteration happens to return the right levels: LAPACK's QL/QR routine orients its sweeps from the large end of a *graded* matrix (one whose entries decrease steadily along the diagonal), a case it is known to handle well. But that is luck of structure, not a guarantee, and a solver that selects a few eigenvalues by bisection, the natural choice for a large matrix, fails. Shift-invert gives the same digits as the lucky QL, by a route whose accuracy does not depend on luck. The general lesson is that the error of an eigenvalue is measured against the norm of the matrix, and a change of variables that inflates the norm can destroy accuracy that the original problem had.

#### Exercises

**Exercise 10.22.** Derive the equation for `χ`. Start from `r = eˣ`, `u = √r χ`, and show that `u″ = r^{−3/2}(χ″ − χ/4)`.

<details><summary>Answer</summary>

`du/dr = r⁻¹ d/dx (e^{x/2}χ) = r⁻¹ e^{x/2}(χ′ + χ/2) = r^{−1/2}(χ′ + χ/2)`. Applying `r⁻¹ d/dx` again to `e^{−x/2}(χ′ + χ/2)`: `r⁻¹ e^{−x/2}(χ″ + χ′/2 − χ′/2 − χ/4) = r^{−3/2}(χ″ − χ/4)`. Insert into `−½u″ + [V + l(l + 1)/(2r²)]u = Eu`, multiply by `r^{3/2}`, and collect: `−½χ″ + [(l(l + 1) + ¼)/2 + r²V]χ = Er²χ`, with `l(l + 1) + ¼ = (l + ½)²`.

</details>

**Exercise 10.23.** What happens if you call `radial_levels_log` for hydrogen with `shift = 0`?

<details><summary>Answer</summary>

The solver returns the levels closest to 0: `−0.00312, −0.00111, +0.00125, +0.00392`. These are high Rydberg states squeezed by the outer wall at `r_max = 200` and states of the discretized continuum, not the 1s to 4s levels. Shift-invert finds the eigenvalues nearest the shift; to get the lowest ones, the shift must lie below them. (Also, `A − 0·B` is then indefinite, so the factorization loses its guaranteed stability.)

</details>

**Exercise 10.24.** Why is the grid normalization `Σ u_i² r_i dx` and not `Σ u_i² dx`?

<details><summary>Answer</summary>

On the log grid, `dr = r dx`, so `∫ u² dr ≈ Σ u_i² r_i dx`. Writing the same sum with `χ` gives `Σ χ_i² r_i² dx = χᵀBχ dx`, the `B`-norm of the generalized problem. Forgetting the factor `r_i` would weight the 1942 points below `10⁻³ a₀` as heavily as the points where the electron actually is.

</details>

### 10.4.2 Convergence, Richardson and the Hard Sphere

A numerical answer is only as useful as our knowledge of its error. This section measures the solver's error, removes most of it, and explains what remains.

#### Second Order and Richardson Extrapolation

The three-point stencil in `x` has an error proportional to `dx²`, so each level should obey `E(dx) = E + C dx² + O(dx⁴)`. Two runs, at `dx` and `dx/2`, test this: the errors should fall by a factor of 4. They also allow the leading error to be cancelled. Since `E(dx) − E ≈ C dx²` and `E(dx/2) − E ≈ C dx²/4`, the combination

    E_R = [4E(dx/2) − E(dx)]/3

has no `dx²` term. This is *Richardson extrapolation* (Richardson 1911). The idea is that of a surveyor who measures a coastline twice with rulers of different lengths and, knowing how the answer depends on the ruler, extrapolates to a ruler of zero length.

**Example 10.21** (p, d and f levels at dx and dx/2). The program solves for `l = 1, 2, 3` with 3999 and 7999 points (`dx` and almost exactly `dx/2`):

{{OUT 10.21}}

Every error ratio is 4.000, the signature of second order. All errors are negative: the grid levels lie *below* the exact ones, as finite-difference levels do for smooth problems (the computational-physics book, §11.2.2, explains why with the lattice dispersion). Richardson extrapolation then leaves errors of `10⁻¹³` to `4 × 10⁻¹²` hartree, five orders of magnitude below the raw errors. With two runs of a few thousand points, the solver gives the hydrogen levels to twelve digits.

#### The Hard Sphere at r_min

The s levels behave differently. The log grid starts at `r_min`, not at 0, and the boundary condition `u(r_min) = 0` puts a tiny hard sphere at the nucleus. For `l ≥ 1` this does not matter, since `u ~ r^{l+1}` is already negligible there. For s states, `u ≈ u′(0) r` near the origin, and the wall pushes on a function that has a nonzero slope.

How much does it push? Consider a wall at `r = a` and move it out by `δ`. Let `u` and `w` be the solutions with walls at `a` and `a + δ`, with energies `E` and `E′`. Multiply the equation for `u` by `w` and that for `w` by `u`, subtract and integrate from `a + δ` to infinity. The potential terms cancel, and the kinetic terms integrate to a boundary term (the same Wronskian manoeuvre that gave the current in Chapter 6):

    (E − E′) ∫ uw dr = −½ u(a + δ) w′(a + δ) ≈ −½ u′(a)² δ.

The level rises at the rate `dE/da = ½u′(a)²`. In SI units this is `(ħ²/2m)u′(a)²`, the force the wave exerts on the wall, like the pressure of a gas on a piston. Pushing the wall in from 0 to `a` therefore raises the level by

    ΔE ≈ ½ u′(0)² a.

For an s state, `u′(0) = R(0)`, and `R_n0(0) = 2(Z/n)^{3/2}`, so `u′(0)² = 4Z³/n³` and the hard-sphere shift is `2Z³r_min/n³`. For hydrogen with `r_min = 10⁻⁸` that is `2 × 10⁻⁸` hartree for 1s and `2.5 × 10⁻⁹` for 2s. The shift does not depend on `dx`, so Richardson extrapolation cannot remove it: it is not a discretization error but a different problem, hydrogen with a hard-sphere nucleus.

**Example 10.22** (The s levels and the wall at r_min).

{{OUT 10.22}}

The raw ratio for 1s is 4.287, not 4: the constant wall shift contaminates the comparison. Removing `2r_min/n³` from both errors restores the ratio 4.0000. After Richardson extrapolation, what is left is the wall shift, 2.000 × 10⁻⁸ for 1s and 2.50 × 10⁻⁹ for 2s, matching the formula to within a few `10⁻¹²`, the Richardson residual seen for the p levels. Every digit of the error is now accounted for: `O(dx²)` from the stencil, removed by Richardson, and `2r_min/n³` from the wall, removed by subtraction or by a smaller `r_min`.

The formula is first order in `r_min`. Moving the wall out shows where it holds and where the next order appears.

**Example 10.23** (Moving the wall out). The program repeats the Richardson pair with `r_min = 10⁻³` and `10⁻⁴` and subtracts the levels at `r_min = 10⁻⁸`:

{{OUT 10.23}}

At `r_min = 10⁻⁴` the 1s shift is within 0.2% of `2r_min/n³`; at `10⁻³` within 1.6%. The relative correction falls about sevenfold for a tenfold smaller `r_min`, roughly in proportion to `r_min` as a next-order term should, so at `10⁻⁸` it is far below anything measurable. The p levels do not notice even a wall at `10⁻³`: since `u ~ r²` there, their shift scales as `r_min³`, and the computed changes are below `10⁻¹⁰`, at the level of the Richardson residual. This is the notebook's "Try this" experiment made quantitative.

#### Nodes and the n² Degeneracy

The eigenvectors carry the quantum numbers that the closed form predicts. `count_radial_nodes` counts the sign changes of a sampled `u`, ignoring the tails where `|u|` is below `10⁻⁸` of its maximum (where round-off could produce spurious sign flips):

```python
big = u[np.abs(u) > tol * np.abs(u).max()]
return int(np.sum(np.sign(big[1:]) != np.sign(big[:-1])))
```

Each computed level has `n − l − 1` nodes, and the degeneracy can be recovered from the computed spectrum by grouping the levels of all `l` by energy and summing `2l + 1`.

**Example 10.24** (Nodes and the n² degeneracy from the computed levels). From the solutions of Examples 10.21 and 10.22:

{{OUT 10.24}}

The levels of different `l` coincide to `10⁻⁵` or better, the nodes count down from `n − 1` to 0 across each shell, and the degeneracies are 1, 4, 9, 16. Nothing in the solver knows about the Runge–Lenz symmetry; the degeneracy emerges from the numbers, which is a strong check on both.

#### Exercises

**Exercise 10.25.** Show that pushing a hard wall in from `r = 0` to `r = a` raises a level by `ΔE ≈ (ħ²/2m) u′(0)² a`.

<details><summary>Answer</summary>

A wall at `r = a` moving outward lowers the energy at the rate `(ħ²/2m)u′(a)²`, the force on the wall, by the Wronskian argument in the text. Pushing it inward from 0 to `a` raises the energy by `∫₀^a (ħ²/2m)u′(s)² ds`. For small `a`, `u′(s) ≈ u′(0)`, which gives `(ħ²/2m)u′(0)²a`. For an s state in atomic units this is `2Z³a/n³`.

</details>

**Exercise 10.26.** Derive the Richardson formula `(4E(dx/2) − E(dx))/3` from `E(dx) = E + C dx² + O(dx⁴)`. Why does it not remove the wall shift?

<details><summary>Answer</summary>

`4E(dx/2) − E(dx) = 4E + C dx² − E − C dx² + O(dx⁴) = 3E + O(dx⁴)`. Divide by 3. The wall shift `2r_min/n³` is the same at both spacings, so it passes through the combination unchanged: `(4s − s)/3 = s`. Richardson removes only errors that depend on the step in the assumed way.

</details>

**Exercise 10.27.** Without Richardson extrapolation, what `dx`, and roughly how many points, would give the 2p level to `10⁻⁹` hartree?

<details><summary>Answer</summary>

From Example 10.21 the 2p error is `C dx²` with `C = −7.16 × 10⁻³`. Setting `|C| dx² = 10⁻⁹` gives `dx = 3.74 × 10⁻⁴`, and with `ln(r_max/r_min) = ln(2 × 10¹⁰) = 23.7`, about 63,000 points. Richardson extrapolation with 4000 and 8000 points does a thousand times better.

</details>

### 10.4.3 Where Intuition Fails: The Cusp on a Uniform Grid

Chapter 9 introduced `radial_levels_uniform`, the core's finite-difference Hamiltonian on a uniform grid from `r = 0`, and used it for the isotropic oscillator. Applied to hydrogen, it produces a surprise.

#### The Uniform Grid from the Origin

On a uniform grid the finite-difference levels of a smooth problem converge as `h²` and lie below the exact ones, as the p levels of Example 10.21 did. One might expect the same of hydrogen, with similar errors for all states of similar size.

**Example 10.25** (1s and 2p on a uniform grid at h = 0.02). `radial_levels_uniform(lambda r: -1/r, l, 30.0, 1499, k=1)` puts 1499 interior points on `(0, 30)`:

{{OUT 10.25}}

Both expectations fail. The 1s energy is too *high*, and its error is 48 times that of 2p, whose error is small and negative as usual. The log grid of Example 10.18 has a 1s error 56 times smaller, and of the usual sign. Something about the 1s state, and not its size (2p is larger and has the smaller error), defeats the uniform grid.

#### The Error Formula

The three-point stencil applied to a smooth `u` gives `u″ + (h²/12)u⁗ + O(h⁴)`. The grid Hamiltonian is therefore the true one plus `−(h²/24) d⁴/dr⁴`, and to first order its levels are shifted by the expectation value of that extra term:

    E(h) − E ≈ −(h²/24) ⟨u|u⁗⟩.

Integrate `⟨u|u⁗⟩ = ∫₀^∞ u u⁗ dr` by parts twice. At infinity everything vanishes; at the origin `u(0) = 0` kills one boundary term but not the other:

    ⟨u|u⁗⟩ = ∫₀^∞ (u″)² dr + u′(0) u″(0).

For `l ≥ 1`, `u ~ r^{l+1}` has `u′(0) = 0`, the boundary term is absent, and the error `−(h²/24)∫(u″)² dr` is negative: the usual result. For `l = 0` the radial equation at small `r` reads `u″ ≈ 2(−Z/r)u ≈ −2Z u′(0)`, so `u″(0) = −2Z u′(0)`, and

    E(h) − E ≈ −(h²/24) [∫ (u″)² dr − 2Z u′(0)²].

The boundary term has the opposite sign. For 1s, `u = 2r e^{−r}`: `∫(u″)² dr = 5` and `2Zu′(0)² = 8`, so `E(h) − E = −(h²/24)(5 − 8) = +h²/8`. The boundary term wins, and the error is positive. For 2p, `∫(u″)² dr = 1/16` and the error is `−h²/384`. The ratio is 48.

**Example 10.26** (The cusp error from two integrals). The program evaluates the two integrals by quadrature, with `u″` taken from the radial equation, and measures `(E(h) − E)/h²` at four spacings:

{{OUT 10.26}}

The predicted coefficients `+1/8` and `−1/384` match the measured ones to a fraction of a percent at every `h`. The 1s column converges toward `+1/8` as `h` shrinks. The 2p column drifts slightly at the smallest `h` for a different reason: the outer wall at `r = 30` raises the 2p level by about `10⁻⁹` hartree, a shift that does not shrink with `h` and so grows when divided by `h²`. With `r_max = 50` the coefficient is `−0.0026042`, which is `−1/384`. The error formula is not a rough estimate but the leading term of an asymptotic expansion, and it explains both surprises: the sign, from the boundary term, and the size, from the factor `2Z u′(0)²`, which is large for compact s states.

#### Kato's Cusp and the Odd Extension

The relation `u″(0) = −2Z u′(0)` is *Kato's cusp condition* (Kato 1957), usually written for the radial function as

    R′(0)/R(0) = −Z.

At a nucleus of charge `Z` the wave function has a kink, a cusp, whose slope is fixed by `Z`: the `1/r` singularity of the potential must be cancelled by a corresponding singularity of the kinetic energy. `e^{−Zr}` has exactly this kink. The condition holds for every s state, and for many-electron atoms and molecules at every nucleus, which makes it a standard test of approximate wave functions in quantum chemistry.

Why does the grid stumble on the cusp? The Dirichlet condition `u₀ = 0` at `r = 0` makes the stencil at the first grid point see `u(−h) = −u(h)` in effect: the grid extends `u` to negative `r` as an *odd* function. For 1s the odd extension of `2r e^{−r}` is `2r e^{−|r|}`, whose second derivative is `−4` just right of the origin and `+4` just left of it. The stencil differentiates across that jump, and its Taylor expansion, which assumes a smooth function, acquires the boundary term. For 2p, `u ~ r²` near 0 and the odd extension is smooth enough; nothing jumps. It is like measuring the bend of a road with three stakes placed across a sharp corner: the curvature you compute belongs to neither side.

The log grid escapes for two reasons. Near the nucleus its spacing `r dx` is tiny, so the kink is resolved; and in the variable `x` the function `χ = u/√r` is smooth, since `r = r_min eˣ` pushes the origin to `x = −∞`. The cusp is still in the wave function, and the computed eigenvector shows it.

**Example 10.27** (Reading Kato's cusp off a computed eigenvector). The program differentiates `R = u/r` from `radial_levels_log` numerically and compares `d ln R/dr` with the closed form, near the nucleus, for two inner walls:

{{OUT 10.27}}

With `r_min = 10⁻¹²` the logarithmic derivative of the computed 1s and 2s functions is `−1` to `10⁻⁴`, and for 2s it follows the closed form `−½ − ½/(1 − r/2)`, which tends to `−Z = −1` at the origin: Kato's condition, read off a numerical eigenvector. With the default `r_min = 10⁻⁸`, the values at `r = 10⁻³` are off by 0.01. That is the hard sphere again: near the wall `u ≈ u′(0)(r − r_min)`, whose logarithmic derivative carries an extra `r_min/r² = 0.01` at `r = 10⁻³`. The wall changes `u` itself only by the relative amount `r_min/r`, a percent at a hundred `r_min`, but the slope of `ln R` by `r_min/r²`, which is still `0.01` at `r = 10⁻³`.

#### Exercises

**Exercise 10.28.** How does the uniform-grid 1s error scale with `Z`? Check with He⁺ at `h = 0.02`.

<details><summary>Answer</summary>

Lengths scale as `1/Z` and energies as `Z²`, so a grid of spacing `h` for charge `Z` is like a grid of spacing `Zh` for hydrogen, with energies times `Z²`: the error is `Z²(Zh)²/8 = Z⁴h²/8`. For He⁺, `Z⁴/8 = 2`; the program measures `error/h² = 1.9984` (with `r_max = 15`). Heavy atoms are much worse: the cusp error grows as `Z⁴`, one reason all-electron atomic codes use logarithmic or similarly graded grids.

</details>

**Exercise 10.29.** Explain in one paragraph why the log grid shows a clean ratio of 4 for s states once the wall shift is removed, while the uniform grid's s errors contain the large cusp term.

<details><summary>Answer</summary>

On the log grid the unknown is `χ(x) = u/√r`, and near the nucleus `u ≈ u′(0)r(1 − Zr + …)` becomes `χ ≈ u′(0) r_min^{1/2} e^{x/2}(1 − Z r_min eˣ + …)`, an analytic function of `x` with no kink anywhere. The stencil's Taylor expansion is valid everywhere, so the error is a clean `C dx²`. The inner boundary at `r_min` contributes only the hard-sphere shift, which is independent of `dx`. On the uniform grid, the kink sits on the boundary of the grid and its odd extension puts a jump in `u″` right where the stencil works.

</details>

**Exercise 10.30.** Use the error formula to predict the uniform-grid error of the `ns` levels. Quadrature gives `∫(u″)² dr = 5, 13/16, 7/27, 29/256` for `n = 1 … 4`. Find the general pattern and check it against the grid.

<details><summary>Answer</summary>

The integrals fit `(8n − 3)/n⁴`, and the boundary term is `2Zu′(0)² = 8/n³` (since `u′(0)² = 4/n³`). The error coefficient is `−(1/24)[(8n − 3)/n⁴ − 8n/n⁴] = 3/(24n⁴) = 1/(8n⁴)`: every s level is too high by `h²/(8n⁴)`. The program checks the integrals for `n = 2, 3, 4` and measures `0.0078124`, `0.0015432` and `0.0004883` against `1/128`, `1/648` and `1/2048`. The cusp term always wins, but its effect fades as `1/n⁴` because higher s states have smaller `u′(0)`.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms*, Springer, 1957.
- N. Bohr, *On the constitution of atoms and molecules*, Philosophical Magazine, 1913.
- W. Pauli, *Über das Wasserstoffspektrum vom Standpunkt der neuen Quantenmechanik*, Zeitschrift für Physik, 1926.
- H. C. Urey, F. G. Brickwedde and G. M. Murphy, *A hydrogen isotope of mass 2*, Physical Review, 1932.
- T. Kato, *On the eigenfunctions of many-particle systems in quantum mechanics*, Communications on Pure and Applied Mathematics, 1957.
- B. Edlén, *The refractive index of air*, Metrologia, 1966.
- D. C. Morton, *Atomic data for resonance absorption lines. II. Wavelengths longward of the Lyman limit for heavy elements*, Astrophysical Journal Supplement Series, 2000.
- L. F. Richardson, *The approximate arithmetical solution by finite differences of physical problems involving differential equations, with an application to the stresses in a masonry dam*, Philosophical Transactions of the Royal Society A, 1911.
