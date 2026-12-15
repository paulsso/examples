# Chapter 10 — The Hydrogen Atom

Hydrogen is the one atom quantum mechanics solves exactly, and the one whose light first gave the theory away. Its visible spectrum is a handful of sharp lines that Balmer, a schoolteacher, fitted with a formula of startling simplicity, and that Bohr (1913) explained with classical orbits and quantum rules nobody could justify. Schrödinger's equation turns the explanation into a calculation: one electron, one proton, the Coulomb force, nothing else. Out of it come the levels `−13.6 eV/n²`, the orbitals that chemistry is built on, and a degeneracy so large that it betrays a hidden symmetry of the inverse-square force.

The chapter applies the machinery of the previous nine. The separation into a radial equation and spherical harmonics is that of [§9.3.1](09-angular-momentum.md#931-separating-the-schrödinger-equation); the energy is quantized by a power series that must terminate, the route that [§5.1.2](05-harmonic-oscillator.md#512-ladder-operators) mentions for the oscillator before taking ladder operators instead; and the radial equation is solved on a grid, as the box and the oscillator were. Afterwards you will be able to derive the Bohr levels and radial functions, compute expectation values and test them by quadrature, correct the levels for the motion of the nucleus, convert them to wavelengths in vacuum or in air, and build a radial solver accurate to `10⁻¹²` hartree whose remaining error you can account for digit by digit.

The last sub chapter is also a lesson about numerical methods. The hydrogen ground state has a kink at the nucleus, a *cusp*, and a grid that ignores it gets the energy wrong in an unexpected direction. The explanation, Kato's cusp condition, returns in every atom and molecule. [Chapter 11](11-approximation-methods.md) builds on this chapter twice: the `n = 2` degeneracy gives the linear Stark effect of [§11.3.2](11-approximation-methods.md#1132-the-linear-stark-effect-in-hydrogen), and the logarithmic grid of [§10.4.1](#1041-the-logarithmic-grid) solves helium in [§11.4.3](11-approximation-methods.md#1143-helium-from-perturbation-theory-to-experiment).

Units: atomic units (`ħ = m_e = e = k_e = 1`), with lengths in Bohr radii `a₀` and energies in hartree, unless eV, nm or SI are stated. The functions are in `qm.py`; the notebook `notebooks/ch10-hydrogen.ipynb` plots the radial densities, the level diagram and the Balmer series; the program `book/examples/ch10.py` prints and checks every number below.

## 10.1 Scales and the Radial Equation

Before solving anything it pays to know what sizes and energies to expect. This sub chapter finds the atom's natural units, uses them to explain why the atom is stable at all, and sets up the radial equation.

### 10.1.1 Atomic Units

Three constants describe an electron near a nucleus: its mass `m_e`, the strength `k_e e²` of the Coulomb force, and `ħ`. They fix a length and an energy, and every hydrogen number is a pure number times one of them.

#### The Natural Length and Energy of the Atom

An electron near a nucleus of charge `Ze` has the potential energy `V(r) = −Z k_e e²/r`, with `k_e = 1/(4πε₀)`. Only one combination of `ħ`, `m_e` and `k_e e²` is a length, and only one is an energy:

    a₀ = ħ²/(k_e m_e e²),        E_h = k_e e²/a₀ = m_e (k_e e²)²/ħ².

The first is the *Bohr radius*, the second the *hartree*. Measured in these units, the constants disappear and the Schrödinger equation reads `−½∇²ψ − (Z/r)ψ = Eψ`. That is all "`ħ = m_e = e = k_e = 1`" means: nothing is set to one physically; we count in the atom's own currency, as a luthier places frets in fractions of the string length rather than in millimetres.

The *Rydberg energy* `R∞hc = E_h/2` is the ionization energy of hydrogen with an infinitely heavy nucleus. Bringing in the speed of light gives the dimensionless *fine-structure constant* `α = k_e e²/(ħc) ≈ 1/137`. The electron's typical speed is `αc`, so relativity enters only as a correction of relative size `α²` ([§10.3.2](#1032-lines-in-vacuum-and-in-air)), and the non-relativistic equation works very well.

**Example 10.1** (Atomic units from SI constants). The program computes the scales from the SI constants in `scipy.constants` and checks each against the CODATA value:

```text
--- Example 10.1: Atomic units from SI constants
k_e = 1/(4 pi eps0) = 8.98755179e+09 N m^2/C^2
a0  = hbar^2/(k_e m_e e^2) = 0.52917721 angstrom
E_h = k_e e^2/a0 = 27.211386 eV,  R_inf hc = E_h/2 = 13.605693 eV
alpha = k_e e^2/(hbar c) = 1/137.03600
speed scale alpha c = 2.1876913e+06 m/s,  time unit hbar/E_h = 2.4188843e-17 s
1s mean radius 1.5 a0 = 0.7938 angstrom
```

The Bohr radius is half an ångström, the size of an atom; the hartree, 27 eV, is a few times a chemical bond energy; and the atomic unit of time, 24 attoseconds, is the time the electron takes to cross one Bohr radius at speed `αc`. Every number in this chapter scales from these: a level of `−½` means `−13.605693` eV, a mean radius of 1.5 means 0.79 Å.

#### Why the Atom Does Not Collapse

Classically the atom should not exist. An orbiting electron accelerates, and by Larmor's formula it radiates the power `P = (2/3)k_e e² a²/c³`. For a circular orbit the energy is `−k_e e²/(2r)` and the acceleration `k_e e²/(m_e r²)`; equating the energy loss to `P` gives

    dr/dt = −(4/3) r_e² c / r²,        r_e = k_e e²/(m_e c²) = 2.8 fm,

so an orbit starting at `a₀` spirals into the nucleus in `t = a₀³/(4 r_e² c)`.

Quantum mechanics replaces the orbit by a wave, and a wave cannot be squeezed for free. Confined within a radius `r`, the electron has a momentum spread of order `ħ/r` (the uncertainty relation of [§3.3.2](03-uncertainty.md#332-robertsons-inequality)) and a kinetic energy of order `ħ²/(2m_e r²)`. The Coulomb energy favours small `r`; the kinetic energy forbids it. The compromise minimizes

    E(r) = ħ²/(2m_e r²) − k_e e²/r,

and `dE/dr = 0` gives `r = a₀`, `E = −E_h/2`. It is a spring pressed against a wall: the harder the electron is pushed toward the nucleus, the harder its kinetic energy pushes back.

**Example 10.2** (An uncertainty estimate, and the classical collapse). The program minimizes `E(r)` in SI units and integrates the classical spiral:

```text
--- Example 10.2: An uncertainty estimate, and the classical collapse
E(r) = hbar^2/(2 m r^2) - k_e e^2/r is least at r = 0.529177 angstrom, E = -13.605693 eV
classical radiating orbit from a0: falls in t = a0^3/(4 r_e^2 c) = 1.5562e-11 s (integrated: 1.5562e-11 s)
classical electron radius r_e = k_e e^2/(m_e c^2) = 2.8179 fm
```

The estimate lands exactly on `a₀` and on the true ground-state energy. That is luck: `Δp = ħ/r` is a convention, and another factor gives another answer (Exercise 10.3). What is not luck is the *scale*. The uncertainty principle alone predicts an atom of an ångström bound by ten electronvolts, while the classical atom lives 16 picoseconds. The stability of matter is a quantum effect.

#### Exercises

**Exercise 10.1.** A classical electron circles at radius `a₀` with speed `αc`. How long is one orbit, in seconds and in atomic units of time?

<details><summary>Answer</summary>

`T = 2πa₀/(αc) = 2πħ/E_h = 1.5198 × 10⁻¹⁶ s`, about 152 attoseconds, or `2π` atomic units. Attosecond laser pulses resolve electron motion on this scale.

</details>

**Exercise 10.2.** How do the natural length and energy change for He⁺ (`Z = 2`)? Give its ground-state mean radius in ångström and its energy in eV.

<details><summary>Answer</summary>

`k_e e² → Z k_e e²` gives the length `a₀/Z` and the energy `Z²E_h`. So `⟨r⟩ = 1.5a₀/2 = 0.3969 Å` and `E₁ = −4 × 13.6057 = −54.423 eV` (infinitely heavy nucleus): half the size, four times the binding.

</details>

**Exercise 10.3.** Repeat the estimate with `Δp = ħ/(2r)`. What do you conclude?

<details><summary>Answer</summary>

`E(r) = 1/(8r²) − 1/r` is least at `r = 1/4`, with `E = −2` hartree `= −54.42 eV`, four times too deep. Uncertainty estimates fix the scale and how it depends on the constants, never the numerical factor.

</details>

### 10.1.2 The Radial Equation for the Coulomb Potential

The Coulomb potential depends only on `r`, so the separation of variables of [§9.3.1](09-angular-momentum.md#931-separating-the-schrödinger-equation) applies directly.

#### From Three Dimensions to a Half-Line

For a central potential `ψ = R(r) Y_l^m(θ, φ)`, with the spherical harmonics of [§9.2.2](09-angular-momentum.md#922-the-spherical-harmonics) carrying the angles. With `u(r) = rR(r)` the radial part becomes a one-dimensional Schrödinger equation on `r > 0`, in atomic units

    −½ u″ + [l(l + 1)/(2r²) − Z/r] u = E u,        u(0) = 0.

It describes a particle in the *effective potential* `V_eff = l(l + 1)/(2r²) − Z/r` with a hard wall at the origin. The first term is the centrifugal barrier of [§9.3.2](09-angular-momentum.md#932-the-centrifugal-barrier): angular momentum costs kinetic energy, the more so the closer the electron comes to the nucleus. For `l ≥ 1` the sum has a minimum at `r = l(l + 1)/Z`, of depth `−Z²/(2l(l + 1))`; for `l = 0` the well is bottomless.

The substitution `u = rR` makes `u²` the radial probability density: a shell between `r` and `r + dr` has volume `4πr² dr`, and the `Y_l^m` are normalized on the sphere, so the probability is `R²r² dr = u² dr` and `∫ u² dr = 1`. The condition `u(0) = 0` keeps `R` finite at the origin. Unlike the finite well of [§4.2.2](04-square-wells.md#422-the-dimensionless-problem-and-its-graphical-solution), the `1/r` well has no edge and no `z₀` limiting the number of bound states: its long tail binds infinitely many levels, crowding toward `E = 0`.

**Example 10.3** (Effective potentials for l = 1, 2, 3). The program minimizes `V_eff` numerically and compares the minimum with the lowest level of each `l`, which (anticipating [§10.2](#102-the-spectrum-and-the-wave-functions)) is `−1/(2(l + 1)²)`:

```text
--- Example 10.3: Effective potentials for l = 1, 2, 3
 l   r at minimum   V_eff minimum   lowest level (n = l + 1)   level - minimum
 1     2.000000     -0.25000000     -0.12500000               +0.12500000
 2     6.000000     -0.08333333     -0.05555556               +0.02777778
 3    12.000000     -0.04166667     -0.03125000               +0.01041667
```

The minima sit at `r = l(l + 1)` = 2, 6 and 12. The lowest level lies above the bottom by `1/(2l(l + 1)²)`, a radial zero-point energy, as the oscillator's ground state lay `½ħω` above its parabola in [§5.1.3](05-harmonic-oscillator.md#513-zero-point-energy). Relative to the depth, the gap shrinks as `l` grows: the electron settles near the minimum, on a nearly classical circular orbit of radius `l(l + 1) ≈ n²`, which is Bohr's orbit recovered in the limit of large angular momentum.

#### Behaviour at the Nucleus and Far Away

Two limits fix the form of every solution before we solve it. *Far away* `V_eff → 0`, and for a bound state, `E = −κ²/2`, the equation `u″ = κ²u` gives `u ~ e^{−κr}`; the growing `e^{+κr}` is not normalizable. Weakly bound states reach far out. *Near the nucleus* the centrifugal term dominates, `u″ = l(l + 1)u/r²`, with power solutions `r^{l+1}` and `r^{−l}`; only the first vanishes at the origin. So

    u ~ r^{l+1}  as r → 0,        u ~ e^{−κr}  as r → ∞.

The barrier pushes the function down like `r^{l+1}`, so only s states have a nonzero density `|R(0)|²` at the nucleus, and only they feel the nucleus's size and the contact interaction behind hyperfine structure.

The simplest function with both limits is `u = r e^{−κr}`. Inserting it, with `u″ = (κ²r − 2κ)e^{−κr}`, gives

    (Hu)/u = −κ²/2 + (κ − Z)/r.

The ratio `(Hu)/u` is the *local energy*. For an eigenfunction it equals `E` at every point; here that happens only for `κ = Z`, with `E = −Z²/2`. The hydrogen ground state is `u = 2r e^{−r}` (normalized), at `−½` hartree.

**Example 10.4** (The ground state by hand). The local energy of `u = r e^{−κr}`, with a numerical second derivative:

```text
--- Example 10.4: The ground state by hand
 kappa   E_L(0.5)     E_L(1)       E_L(2)       E_L(4)      [E_L = (H u)/u for u = r e^{-kappa r}]
 1.0   -0.5000000   -0.5000000   -0.5000000   -0.5000000
 0.8   -0.7200000   -0.5200000   -0.4200000   -0.3700000
```

For `κ = 1` the local energy is flat at `−½`. For `κ = 0.8` it wanders from `−0.72` to `−0.37`, as `−0.32 − 0.2/r` predicts: the function is too spread out, so the attraction wins near the nucleus and the curvature far out. A nearly flat local energy marks a nearly exact function, and the variational method of [§11.4.1](11-approximation-methods.md#1141-an-upper-bound-from-any-trial-state) turns this into a way to approximate atoms we cannot solve.

#### Exercises

**Exercise 10.4.** Why is the solution `u ~ r^{−l}` rejected, for `l ≥ 1` and for `l = 0`?

<details><summary>Answer</summary>

For `l ≥ 1`, `∫ r^{−2l} dr` diverges at 0. For `l = 0`, `u → const` and `ψ ~ 1/r`, which is square integrable, but `∇²(1/r) = −4πδ³(r)`: the Schrödinger equation is violated by a delta function at the nucleus that nothing can cancel.

</details>

**Exercise 10.5.** Derive the local energy of `u = r e^{−κr}` and evaluate it at `r = 1`, `κ = 0.8`, `Z = 1`.

<details><summary>Answer</summary>

`u″ = κ(κr − 2)e^{−κr}`, so `−½u″/u − Z/r = −κ²/2 + κ/r − Z/r`. At `r = 1`, `κ = 0.8`: `−0.32 − 0.2 = −0.52`, as in Example 10.4.

</details>

**Exercise 10.6.** Show that `u = r² e^{−r/2}` solves the `l = 1` equation for `Z = 1`. What is its energy, and which state is it?

<details><summary>Answer</summary>

`u″ = (2 − 2r + r²/4)e^{−r/2}`, so the local energy is `−½(2/r² − 2/r + 1/4) + 1/r² − 1/r = −1/8`: the `1/r²` terms cancel against the barrier, the `1/r` terms against the Coulomb potential. With no node it is 2p, at `−1/8` hartree; the program finds `−0.125000` at `r = 0.5, 2, 7`.

</details>

## 10.2 The Spectrum and the Wave Functions

This sub chapter solves the radial equation exactly. The energy is quantized because a power series must terminate, and the solutions are polynomials times exponentials whose shapes and moments we compute and check by quadrature.

### 10.2.1 Why the Series Must Terminate

The two limits of [§10.1.2](#1012-the-radial-equation-for-the-coulomb-potential) suggest factoring both out and solving for what remains.

#### The Power-Series Recursion

Write `E = −κ²/2` and `u = r^{l+1} e^{−κr} f(r)`. Inserting this into the radial equation leaves

    r f″ + 2(l + 1 − κr) f′ + 2[Z − κ(l + 1)] f = 0.

With `f = Σ c_k r^k`, the terms `r f″` and `2(l + 1)f′` lower the power by one and the others keep it, so the coefficient of `r^k` gives the recursion

    c_{k+1} = 2[κ(k + l + 1) − Z] / [(k + 1)(k + 2l + 2)] · c_k.

If the series runs forever, `c_{k+1}/c_k → 2κ/k`, the coefficient ratio of `e^{2κr}`, so `f ~ e^{2κr}` and `u ~ e^{+κr}`: the growing solution. The only escape is that the numerator vanish at some `k = n_r`:

    κ(n_r + l + 1) = Z,        n_r = 0, 1, 2, …

Then `f` is a polynomial of degree `n_r`. With the *principal quantum number* `n = n_r + l + 1`, `κ = Z/n` and

    E_n = −Z²/(2n²) hartree = −13.605693 eV · Z²/n².

The roots of `f` all lie on the positive axis (a property of orthogonal polynomials), so `n_r = n − l − 1` counts the radial nodes. The oscillator yields to the same argument, a series that must stop or grow like `e^{x²}`, although [§5.1.2](05-harmonic-oscillator.md#512-ladder-operators) prefers the shorter road of ladder operators. In both problems the energy is fixed by the behaviour at infinity, and the quantum number counts nodes.

**Example 10.5** (The 3s and 3p polynomials from the recursion). The program runs the recursion in exact rational arithmetic and compares with SciPy's Laguerre polynomials ([§10.2.2](#1022-the-radial-functions)) at several points:

```text
--- Example 10.5: The 3s and 3p polynomials from the recursion
  3s: c_0..c_3 = 1, -2/3, 2/27, 0
  3p: c_0..c_3 = 1, -1/6, 0, 0
```

For 3s, `f = 1 − 2r/3 + 2r²/27`, with nodes at `r = (9 ∓ 3√3)/2`, at 1.90 and 7.10; for 3p, `f = 1 − r/6`, with one node at 6. The series stops after exactly `n − l − 1` steps.

#### What Happens Between the Levels

Between the levels, the solution that behaves at the origin blows up at infinity. To watch it, start at small `r` with `u ≈ r − r²` (the `l = 0` behaviour), integrate outward at a trial energy and look far away. This is the *shooting method*: adjust the energy until the solution lands on zero at infinity, as a gunner adjusts the elevation until the shell hits the target.

**Example 10.6** (Shooting either side of E = −1/2). The `l = 0` equation integrated with SciPy's `solve_ivp`:

```text
--- Example 10.6: Shooting either side of E = -1/2
    E       u(4)          u(8)          u(12)
  -0.51  +1.19963e-01  +1.16347e+00  +4.18734e+01
  -0.50  +7.32626e-02  +2.68370e-03  +7.37300e-05
  -0.49  +2.87616e-02  -9.97571e-01  -3.29307e+01
```

At `E = −0.50` the solution is `r e^{−r}`, with `u(12) = 12e^{−12} = 7.4 × 10⁻⁵`. Two percent away it swings off to `+42` or `−33`, with opposite signs on the two sides, so bisection could pin the eigenvalue down to any accuracy. At `E = −0.49` the solution has also acquired a node between `r = 4` and 8, the first sign of the 2s state above. As a string clamped at both ends sounds only at its harmonics, the atom, "clamped" at the origin and at infinity, has only the Bohr levels. Unlike a string's, they crowd together as the energy rises, because the Coulomb well widens.

#### Energy Levels and Degeneracy

`E_n` depends only on `n`. For each `n`, `l` runs from 0 to `n − 1`, and each `l` has `2l + 1` values of `m`, so the level holds

    Σ_{l=0}^{n−1} (2l + 1) = n²

states, `2n²` with the two spin states of [§8.1.2](08-spin.md#812-spinors-and-the-pauli-matrices). States are named by `n` and a letter for `l` (s, p, d, f for 0, 1, 2, 3): the `n = 2` level holds 2s and three 2p states.

**Example 10.7** (The Bohr levels and their degeneracy). `hydrogen_energy_ev(n, z)` returns `−Z²R∞hc/n²` in eV:

```text
--- Example 10.7: The Bohr levels and their degeneracy
 n   E_n (hartree)   E_n (eV)      l values   n^2   with spin 2n^2
 1   -0.50000000     -13.605693    0..0        1     2
 2   -0.12500000     -3.401423    0..1        4     8
 3   -0.05555556     -1.511744    0..2        9    18
 4   -0.03125000     -0.850356    0..3       16    32
 5   -0.02000000     -0.544228    0..4       25    50
He+ (Z = 2): E_1 = -54.42277 eV;  Li2+ (Z = 3): E_1 = -122.45124 eV  (infinite nuclear mass)
```

The `n = 1 → 2` step is three quarters of the ionization energy; all higher levels crowd into the last quarter. He⁺ and Li²⁺ have the same ladder scaled by `Z²`. The degeneracies doubled for spin, 2, 8, 18, 32, are the lengths of the periods of the periodic table, although real atoms fill the shells in another order because screening splits the `l` levels ([§10.2.3](#1023-accidental-degeneracy)).

#### Exercises

**Exercise 10.7.** Show that an unterminated series has `c_{k+1}/c_k → 2κ/k`, and why this means `u ~ e^{κr}`.

<details><summary>Answer</summary>

At large `k` the numerator is `≈ 2κk` and the denominator `≈ k²`. The coefficients `(2κ)^k/k!` of `e^{2κr}` have the ratio `2κ/(k + 1)`, the same at large `k`, so the two series grow alike: `f ~ e^{2κr}` up to a power of `r`, and `u ~ e^{+κr}`.

</details>

**Exercise 10.8.** Prove `Σ_{l=0}^{n−1}(2l + 1) = n²`. How many states does `n = 4` hold, with spin?

<details><summary>Answer</summary>

`2 · n(n − 1)/2 + n = n²`; the odd numbers are the L-shaped layers of an `n × n` square. For `n = 4`: 16 orbital states, 32 with spin.

</details>

**Exercise 10.9.** Find the ground-state energy of Li²⁺ (`Z = 3`) and the wavelength of its `2 → 1` line, for an infinitely heavy nucleus.

<details><summary>Answer</summary>

`E₁ = −9 × 13.6057 = −122.451 eV`, so the ionization energy is 122.451 eV, and the `2 → 1` line is at `121.502/9 = 13.500 nm`, in the extreme ultraviolet: 121.502 nm is Lyman α for an infinitely heavy nucleus, while hydrogen's 121.568 nm includes the proton's reduced mass and would give 13.508 nm.

</details>

### 10.2.2 The Radial Functions

The terminating polynomials are classical ones, and with them the radial functions have a closed form. This section checks it and reads off where the electron is.

#### Laguerre Polynomials and Normalization

In the variable `ρ = 2Zr/n` the polynomial `f` is a *generalized Laguerre polynomial* `L_{n−l−1}^{2l+1}(ρ)`. Normalized so that `∫ R² r² dr = 1`,

    R_nl(r) = √((2Z/n)³ (n − l − 1)!/(2n (n + l)!)) e^{−ρ/2} ρ^l L_{n−l−1}^{2l+1}(ρ).

For `Z = 1`: `R₁₀ = 2e^{−r}`, `R₂₀ = (1/√2)(1 − r/2)e^{−r/2}`, `R₂₁ = (1/√24) r e^{−r/2}`. The course's `hydrogen_radial_function` evaluates the formula:

```python
rho = 2 * z * np.asarray(r, dtype=float) / n
norm = np.sqrt((2 * z / n) ** 3 * factorial(n - l - 1) / (2 * n * factorial(n + l)))
return norm * np.exp(-rho / 2) * rho**l * special.eval_genlaguerre(n - l - 1, 2 * l + 1, rho)
```

SciPy's `eval_genlaguerre` uses the modern convention; older texts normalize Laguerre polynomials differently, a classic source of wrong prefactors that a numerical check of the norm removes. The mean radius has the closed form

    ⟨r⟩_nl = (a₀/2Z) [3n² − l(l + 1)],

returned by `hydrogen_mean_radius(n, l)` in units of `a₀/Z`.

**Example 10.8** (Normalization and mean radius by quadrature). SciPy's adaptive `quad` integrates `R²r²` and `R²r³` from 0 to infinity:

```text
--- Example 10.8: Normalization and mean radius by quadrature
  1s: norm 1.0000000000, <r> = 1.50000000 a0 (closed form 1.5)
  2s: norm 1.0000000000, <r> = 6.00000000 a0 (closed form 6)
  2p: norm 1.0000000000, <r> = 5.00000000 a0 (closed form 5)
  3s: norm 1.0000000000, <r> = 13.50000000 a0 (closed form 13.5)
  3p: norm 1.0000000000, <r> = 12.50000000 a0 (closed form 12.5)
  3d: norm 1.0000000000, <r> = 10.50000000 a0 (closed form 10.5)
```

Every norm is 1 to ten digits and every mean radius matches. The size grows like `n²`: the 3s electron is nine times further out than 1s. Within a shell, higher `l` means a *smaller* mean radius (3d at 10.5, 3s at 13.5): the s electron ranges widest, both closest to the nucleus and furthest out.

#### Reading the Radial Densities

The function to look at is the radial density `P(r) = r²R² = u²`, the probability per unit radius. For `l = n − 1` the polynomial is constant and `P ∝ r^{2n}e^{−2r/n}`, which peaks at `r = n²`, exactly Bohr's radius: these "circular" states are the closest quantum analogue of Bohr's orbits. Smaller `l` gives `n − l − 1` nodal spheres separating `n − l` humps. The notebook plots them: 1s is one hump at `r = 1`; 2s a small inner hump inside `r = 2` and a large one near 5; 2p one hump at 4.

**Example 10.9** (Peaks and nodes of the radial densities). The program maximizes `P(r)` for the circular states and finds the zeros of `R` with Brent's method:

```text
--- Example 10.9: Peaks and nodes of the radial densities
  1s: most probable radius 1.000000 a0 (n^2 = 1), <r> = 1.5 a0
  2p: most probable radius 4.000000 a0 (n^2 = 4), <r> = 5 a0
  3d: most probable radius 9.000000 a0 (n^2 = 9), <r> = 10.5 a0
  2s: nodes at r = 2.0000000 a0
  3s: nodes at r = 1.9019238, 7.0980762 a0
  3p: nodes at r = 6.0000000 a0
```

The peaks sit at `n²` and the nodes where the polynomials of Example 10.5 vanish. The mean always lies beyond the peak, pulled out by the long exponential tail. "The radius of hydrogen" is therefore not one number: the most probable radius is `a₀`, the mean `1.5a₀`, and the electron spends about a quarter of its time beyond `2a₀` (Exercise 10.10).

#### The Virial Theorem

The mean inverse radius is `⟨1/r⟩ = Z/n²`, so `⟨V⟩ = −Z²/n² = 2E_n` and `⟨T⟩ = E_n − ⟨V⟩ = −E_n`:

    ⟨T⟩ = −E,        ⟨V⟩ = 2E.

This is the *virial theorem* for the Coulomb potential, true for time averages on a Kepler orbit and for expectation values in stationary states. For `V ∝ r^s` it reads `2⟨T⟩ = s⟨V⟩`; with `s = 2` it gives the oscillator's equal sharing of [§5.2.2](05-harmonic-oscillator.md#522-position-and-momentum-as-matrices). Its consequence is counterintuitive: the more tightly bound the electron, the *faster* it moves. Confinement costs kinetic energy, and the attraction pays for it twice over.

**Example 10.10** (The virial theorem: ⟨T⟩ = −E, ⟨V⟩ = 2E). `⟨1/r⟩` by quadrature, and the kinetic energy independently as `∫[½u′² + l(l + 1)u²/(2r²)] dr`:

```text
--- Example 10.10: The virial theorem: <T> = -E, <V> = 2E
 state   <1/r>         <V>           <T>          E_n
  1s    1.00000000   -1.00000000   0.50000000   -0.50000000
  2s    0.25000000   -0.25000000   0.12500000   -0.12500000
  2p    0.25000000   -0.25000000   0.12500000   -0.12500000
  3d    0.11111111   -0.11111111   0.05555556   -0.05555556
```

2s and 2p have different shapes but the same `⟨T⟩` and `⟨V⟩`, as they must: equal energies, and the virial theorem fixes the split.

#### Exercises

**Exercise 10.10.** What is the probability of finding the 1s electron farther than `2a₀` from the nucleus?

<details><summary>Answer</summary>

By parts, `∫_a^∞ 4r² e^{−2r} dr = e^{−2a}(2a² + 2a + 1)`, which for `a = 2` is `13e^{−4} = 0.238103`, as the program's quadrature confirms.

</details>

**Exercise 10.11.** Compute `⟨r⟩` and the most probable radius of 4f and compare with `n²`.

<details><summary>Answer</summary>

`⟨r⟩ = (48 − 12)/2 = 18`, and `P ∝ r⁸e^{−r/2}` peaks at `16 = n²`; the program finds 18.000000 and 16.000000. For `l = n − 1` the ratio is `1 + 1/(2n)`, which tends to 1: the circular states become sharp rings, as the correspondence principle demands.

</details>

**Exercise 10.12.** Compute the probabilities that the 2s and 2p electrons are inside `r = 1`. What does the ratio suggest for an atom with inner electrons?

<details><summary>Answer</summary>

`P_2s = 1 − (21/8)e^{−1} = 0.03432` and `P_2p = 1 − (65/24)e^{−1} = 0.00366`, a ratio of 9.38. Although its mean radius is larger, 2s *penetrates* to the nucleus far more. Where inner electrons screen the nucleus, 2s sees more of the bare charge and is bound more strongly than 2p ([§10.2.3](#1023-accidental-degeneracy)).

</details>

### 10.2.3 Accidental Degeneracy

Rotational symmetry guarantees only that the `2l + 1` states of one `l` share an energy, as for any central potential in [§9.3.1](09-angular-momentum.md#931-separating-the-schrödinger-equation). That 2s and 2p coincide is extra, a degeneracy physicists call *accidental*, although here it is nothing of the kind.

#### Closed Orbits and the Runge–Lenz Vector

The classical Kepler problem is peculiar: its bound orbits close, so the ellipse does not turn. For almost any other central force the orbit is a rosette whose perihelion advances each turn. The closing is enforced by an extra conserved quantity, the *Runge–Lenz vector*

    A = p × L − m k r̂        (for V = −k/r),

which points to the perihelion and has length `m k e`, with `e` the eccentricity. A conserved operator commutes with `H`, and more symmetry means more degeneracy. Pauli (1926) used the quantum Runge–Lenz vector to derive the hydrogen spectrum algebraically, in Heisenberg's matrix mechanics and almost simultaneously with Schrödinger's wave equation: `L` and a rescaled `A` together generate rotations in four dimensions, and `n²` is the size of that larger group's representations. Only two central forces have bound orbits that all close (Bertrand's theorem of classical mechanics): `1/r` and the isotropic oscillator of [§9.3.3](09-angular-momentum.md#933-the-isotropic-oscillator), whose ellipses are centred on the origin and whose levels have the extra degeneracy `(N + 1)(N + 2)/2`.

The link between closure and degeneracy shows when it is spoiled. Add a small `−β/r²`. Classically the orbit equation keeps its form with the angle rescaled by `γ = √(1 − 2β/L²)`, so the perihelion advances by `2π(1/γ − 1)` per orbit. Quantum mechanically, `−β/r²` joins the centrifugal term: `l(l + 1)/2 − β = l′(l′ + 1)/2` with non-integer `l′`, and the termination condition gives `E = −1/(2(n_r + l′ + 1)²)`. Since `l − l′` depends on `l`, a shell's states no longer coincide.

**Example 10.11** (A 1/r² perturbation: orbits precess, levels split). A classical orbit from `r = 1` with speed 0.8 perpendicular (`L = 0.8`) for six revolutions, and the quantum levels with `radial_levels_log` ([§10.4](#104-computing-hydrogen-on-a-grid)) and Richardson extrapolation:

```text
--- Example 10.11: A 1/r^2 perturbation: orbits precess, levels split
  classical, beta = 0.00: aphelion advance +0.000000 rad/orbit, A (-0.3600, +0.0000) -> (-0.3600, +0.0000)
  classical, beta = 0.05: aphelion advance +0.557080 rad/orbit, A (-0.3600, +0.0000) -> (+0.3374, -0.1255)
      predicted 2 pi (1/gamma - 1) = 0.557080 rad = 31.92 deg
  quantum, beta = 0.05 (log grid + Richardson) vs closed form:
    2p: -0.12932302  closed form -0.12932302  (Coulomb -0.12500000)
    3p: -0.05682552  closed form -0.05682552  (Coulomb -0.05555556)
    3d: -0.05630682  closed form -0.05630682  (Coulomb -0.05555556)
```

Without the perturbation the aphelion does not move to eight digits, and `A` stays at `(−0.36, 0)`, its length the eccentricity `√(1 + 2EL²) = 0.36`. With it, the ellipse turns by 0.557080 radian, 31.92°, per orbit, as predicted, and `A` swings round. The quantum `n = 3` level splits: 3p to `−0.05683`, 3d to `−0.05631`. Precession and splitting are two faces of one broken symmetry, and so, in a small way, are Mercury's perihelion advance and hydrogen's fine structure.

#### Screening Splits the Shell

In an atom with several electrons the outer one sees the full charge `Z` near the nucleus but only one unit far away, where the inner electrons screen the rest. That potential is not `1/r`, and the `l`-degeneracy breaks: s states, which penetrate the core, are bound more strongly than p, and p more than d. A model of lithium (`Z = 3`, two inner electrons) is

    V(r) = −[1 + 2e^{−r/b}]/r,

`−3/r` near the nucleus and `−1/r` beyond a few `b`; `b = 0.5 a₀` is about the size of the 1s² core. The valence electron takes the second s level, the first being the core's (the Pauli principle of [§12.1.2](12-entanglement-and-bell.md#1212-slater-determinants-and-pauli-exclusion)).

**Example 10.12** (A lithium-like model potential). The levels from the log-grid solver, checked against a second method, the uniform-grid `radial_levels_uniform` at two spacings with Richardson extrapolation:

```text
--- Example 10.12: A lithium-like model potential
  V(r) = -[1 + 2 exp(-r/b)]/r, b = 0.5 a0: Z = 3 at the nucleus, 1 far away
  state   model (hartree)   uniform grid    hydrogen
   1s    -1.943933         -1.943934       -0.500000
   2s    -0.201004         -0.201004       -0.125000
   2p    -0.133747         -0.133747       -0.125000
   3s    -0.074903         -0.074903       -0.055556
   3p    -0.058345         -0.058345       -0.055556
   3d    -0.055612         -0.055612       -0.055556
  largest difference between the two solvers: 4.0e-07 hartree
  2p -> 2s: 0.067257 hartree = 1.8302 eV, wavelength 677.4 nm
```

The solvers agree to `4 × 10⁻⁷` hartree. The `n = 2` shell has split, 2s at `−0.201`, 2p at `−0.134`, both at `−0.125` in hydrogen; in `n = 3` the order is s, p, d, with 3d almost hydrogenic because a d electron hardly enters the core. The model's 2p → 2s line is at 677 nm. Lithium's crimson flame colour, the 2p → 2s resonance line, is at 670.8 nm: a two-parameter model lands within one percent, because the physics, core penetration, is right. The same physics fills 4s before 3d in the periodic table. The `n²` degeneracy belongs to the pure Coulomb field alone.

#### Exercises

**Exercise 10.13.** Compare the degeneracy pattern of the isotropic oscillator, `E = ħω(2n_r + l + 3/2)` ([§9.3.3](09-angular-momentum.md#933-the-isotropic-oscillator)), with hydrogen's.

<details><summary>Answer</summary>

Oscillator level `N = 2n_r + l` holds `l = N, N − 2, …` (one parity only), `(N + 1)(N + 2)/2` states. Hydrogen level `n` holds every `l < n`, `n²` states. Both exceed rotation symmetry, both have closed classical orbits, and both owe it to a hidden symmetry: SU(3) for the oscillator, four-dimensional rotations for hydrogen.

</details>

**Exercise 10.14.** Take the screened (Yukawa) potential `−e^{−r/3}/r` and run `radial_levels_log` for `l = 0` and `l = 1`. How many bound states are there? And with screening length 3.5? (The notebook's "Try this" uses screening length 10, which binds the `n = 2` and `n = 3` shells and shows them split.)

<details><summary>Answer</summary>

Only one: 1s at `−0.2368` hartree. The second `l = 0` eigenvalue, `+9.8 × 10⁻⁵`, is positive, a continuum state confined by the wall at `r = 200`, and there is no bound p state. Screening cuts off the `1/r` tail and with it the infinite ladder, so this potential shows no `n = 2` shell to split. With screening length 3.5 a second s state binds, barely, at `−5.4 × 10⁻⁴`.

</details>

**Exercise 10.15.** Why does the model 3d level of Example 10.12 differ from hydrogen's by only `−5.7 × 10⁻⁵` hartree?

<details><summary>Answer</summary>

Near the nucleus `u ~ r^{l+1}`, so the probability inside a core of radius `b` scales like `b^{2l+3}`; for hydrogen's 3d it is `6.5 × 10⁻⁶` even inside `r = 1`. The 3d electron meets the extra `−2e^{−r/b}/r` only where it hardly exists.

</details>

## 10.3 Real Atoms: Reduced Mass and Spectral Lines

The levels `−13.6 eV/n²` belong to an electron bound to an infinitely heavy point charge. A spectrometer measures something slightly different, and in spectroscopy "slightly" decides agreement in the sixth digit. This sub chapter adds the motion of the nucleus, turns levels into wavelengths, and guards against the commonest error in the subject: comparing a vacuum wavelength with an air wavelength.

### 10.3.1 The Reduced Mass

A proton is 1836 times heavier than an electron, but not infinitely heavy: both orbit their common centre of mass.

#### Separating the Centre of Mass

For masses `m_e` and `M` with interaction `V(|r_e − r_N|)`, the centre of mass `R = (m_e r_e + M r_N)/(m_e + M)` and the relative coordinate `r = r_e − r_N` split the kinetic energy exactly:

    p_e²/(2m_e) + p_N²/(2M) = P²/(2(m_e + M)) + p²/(2μ),        μ = m_e M/(m_e + M).

The centre of mass moves freely, and the relative motion is that of one particle of *reduced mass* `μ` in `V(r)`. So `m_e → μ`, and since `E_h ∝ m_e` every level is multiplied by `μ/m_e = 1/(1 + m_e/M)`, while the Bohr radius grows by `m_e/μ`. Two children on a seesaw balance near the heavier one, and both move when it tips; the nucleus likewise wobbles, carrying a fraction `m_e/(m_e + M)` of the kinetic energy. `reduced_mass_factor(nuclear_mass)` returns `μ/m_e` (1 for `None`), and `hydrogen_energy_ev` applies it.

**Example 10.13** (Hydrogen's reduced mass). With the CODATA proton and deuteron masses:

```text
--- Example 10.13: Hydrogen's reduced mass
m_p/m_e = 1836.15;  infinite mass: E_1 = -13.605693 eV
hydrogen:  mu/m_e = 0.999455679, E_1 = -13.598287 eV (shift +0.007406 eV)
deuterium: mu/m_e = 0.999727630, E_1 = -13.601987 eV (shift +0.003706 eV)
```

The correction is half a part in a thousand, 7.4 meV for the ground state: large by spectroscopic standards, since a grating spectrograph resolves parts in `10⁵` and laser spectroscopy far better. It also differs between isotopes: deuterium's heavier nucleus halves it, to 3.7 meV.

#### Isotope Shifts and the Discovery of Deuterium

Since `λ ∝ 1/μ`, the lines of deuterium and hydrogen stand in the ratio

    λ_D/λ_H = (1 + m_e/M_D)/(1 + m_e/M_H),

a shift `Δλ ≈ λ(m_e/M_H − m_e/M_D)` of about a quarter of a part in a thousand. Urey, Brickwedde and Murphy (1932) discovered deuterium this way: they enriched the heavy isotope by evaporating liquid hydrogen and found faint companions of the Balmer lines on the short-wavelength side, at the predicted offsets.

**Example 10.14** (H-alpha of hydrogen and deuterium).

```text
--- Example 10.14: H-alpha of hydrogen and deuterium
vacuum: H 656.470 nm, D 656.291 nm, separation 0.1786 nm
first-order estimate lambda (m_e/m_p - m_e/m_d) = 0.1787 nm
standard air: H 656.288 nm, D 656.110 nm
```

The deuterium line lies 0.1786 nm to the blue, and the first-order formula gives 0.1787 nm. An offset of almost two ångströms is easily resolved by a grating. Astronomers use it to measure the deuterium abundance of interstellar gas, a relic of the first minutes after the Big Bang.

#### Exercises

**Exercise 10.16.** Compute the vacuum wavelength of the He⁺ `2 → 1` line, with the α-particle mass for the reduced mass.

<details><summary>Answer</summary>

`1/λ = 4R∞(3/4)/(1 + m_e/m_α)` gives `λ = 30.3797 nm`, close to but not equal to `121.568/4 = 30.3921 nm`: the hydrogen value carries the proton's reduced-mass factor, the helium one the four times heavier α-particle's.

</details>

**Exercise 10.17.** Positronium binds an electron to a positron of equal mass. Find its ground-state energy and `2 → 1` wavelength.

<details><summary>Answer</summary>

`μ = m_e/2` halves every level: `E₁ = −6.8028 eV`, and the `2 → 1` line is at twice the infinite-mass Lyman α wavelength, `243.005 nm`. Here the reduced mass is a factor of 2, not a correction.

</details>

**Exercise 10.18.** In muonic hydrogen a muon, 207 times heavier than the electron, replaces it. Find `μ/m_e`, the radius, `E₁` and the `2 → 1` photon.

<details><summary>Answer</summary>

`μ/m_e = 185.84`, so the radius is `284.7 fm`, only a few hundred times the proton's own radius, and `E₁ = −2528.5 eV`. The `2 → 1` photon has 1.896 keV (0.6538 nm), an X-ray. Orbiting so close, the muon feels the proton's size, and muonic hydrogen spectroscopy measures it.

</details>

### 10.3.2 Lines in Vacuum and in Air

A transition from a higher level to a lower one emits a photon carrying the difference, with wavelength `λ = hc/ΔE` as in [§1.2.2](01-planck-and-photons.md#122-energy-number-and-momentum-of-photons).

#### The Rydberg Formula and the Series

For `n₂ → n₁`,

    1/λ = R_H Z² (1/n₁² − 1/n₂²),        R_H = R∞ μ/m_e,

with the Rydberg constant `R∞ = E_h/(2hc)`. This is Rydberg's and Balmer's empirical formula, derived. Lines group into *series* by their lower level: Lyman (`n₁ = 1`, ultraviolet), Balmer (`n₁ = 2`, the only visible series) and Paschen (`n₁ = 3`, infrared). Each converges to a *series limit* `λ_∞ = n₁²/R_H`, where the upper electron is just free. `hydrogen_line_nm` computes a line from two Bohr energies, with the proton's mass by default:

```python
de = (hydrogen_energy_ev(n_upper, z, nuclear_mass)
      - hydrogen_energy_ev(n_lower, z, nuclear_mass)) * EV
return H_PLANCK * C_LIGHT / de * 1e9
```

**Example 10.15** (Lines and series limits from the Rydberg formula). Each wavelength is checked against the Rydberg formula evaluated with SciPy's `R∞`:

```text
--- Example 10.15: Lines and series limits from the Rydberg formula
  R_inf = E_h/(2hc) = 1.0973731568e+07 1/m
  Lyman alpha     2->1: vacuum 121.568 nm   (R_H formula 121.568 nm)
  Balmer H-alpha  3->2: vacuum 656.470 nm   (R_H formula 656.470 nm)
  Balmer H-beta   4->2: vacuum 486.274 nm   (R_H formula 486.274 nm)
  Lyman    series limit (n -> infinity): 91.176 nm = 1 / R_H
  Balmer   series limit (n -> infinity): 364.705 nm = 4 / R_H
  Paschen  series limit (n -> infinity): 820.587 nm = 9 / R_H
```

Lyman α, the brightest line in the universe, is at 121.568 nm, where air is opaque. Hα, which colours emission nebulae red, is at 656.470 nm, and Hβ at 486.274 nm. The Balmer lines crowd toward their limit at 364.7 nm, the edge of the visible.

#### The Refractive Index of Air

These are *vacuum* wavelengths. In air light is slower by the refractive index `n_air`, and the wavelength shorter: `λ_air = λ_vac/n_air`. With `n_air − 1 ≈ 2.8 × 10⁻⁴` the difference is about 0.2 nm, far above the precision of a spectral table. By convention, tables give wavelengths above 200 nm in standard air (15 °C, 101.325 kPa) and below it in vacuum. The index depends on wavelength; Edlén (1966) fitted it, and a revised fit was adopted for astronomy (Morton 2000). `air_refractive_index` implements the revised form:

```python
s2 = (1e3 / vacuum_nm) ** 2                                  # (1/μm)²
return 1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2)
```

Below 200 nm it raises `ValueError`. Lyman α has no conventional air wavelength, and a function that silently returned one would invite exactly the error the convention prevents: a design worth copying.

**Example 10.16** (The Balmer series in standard air). Each air wavelength is cross-checked against Edlén's original 1966 coefficients:

```text
--- Example 10.16: The Balmer series in standard air
  line    vacuum (nm)   air (nm)    n - 1
  3->2     656.470       656.288   2.7625e-04
  4->2     486.274       486.138   2.7935e-04
  5->2     434.173       434.051   2.8115e-04
  6->2     410.294       410.178   2.8223e-04
  7->2     397.124       397.011   2.8292e-04
  8->2     389.019       388.909   2.8338e-04
  limit     364.705       364.601
  Lyman alpha 121.568 nm: air_refractive_index raises ValueError: True
```

The two formulas agree to `10⁻⁴` nm. Hα moves from 656.470 nm in vacuum to 656.288 nm in air; the familiar 656.28 nm of every astronomy text is the measured air wavelength. Comparing a computed vacuum wavelength with a tabulated air one would give a "discrepancy" of 280 parts per million, ten times the fine-structure corrections the Bohr levels leave out (Exercise 10.19). A pool looks shallower than it is because light bends at the surface, and nobody concludes the pool has changed; an air wavelength is the same line seen through a denser medium. Always say which medium you mean.

#### Beyond the Bohr Levels

The electron's speed `αc` is small but not zero. Relativistic kinematics, the spin–orbit coupling of the electron's magnetic moment ([§8.4.1](08-spin.md#841-larmor-precession)) to its orbit, and a contact term for s states shift each level by a relative amount of order `α² ≈ 5 × 10⁻⁵`: the *fine structure*. Dirac's relativistic equation gives, to order `α²`,

    E_nj = −(1/2n²) [1 + (α²/n²)(n/(j + ½) − 3/4)]  hartree,

with `j = l ± ½` the total angular momentum. The `n = 2` level splits into `2p₃/₂` above the pair `2s₁/₂`, `2p₁/₂`, which quantum electrodynamics separates by a further 1 GHz, the Lamb shift. The derivations belong to a second course; here we measure the size.

**Example 10.17** (The size of fine structure).

```text
--- Example 10.17: The size of fine structure
n = 2: E(2p3/2) - E(2p1/2) = 1.66410e-06 hartree = 4.5283e-05 eV = 10.949 GHz
       alpha^2/32 = 1.66410e-06 hartree; ratio to the n = 2 -> 3 gap: 2.40e-05
1s: Dirac - Bohr = -1.8113e-04 eV (-alpha^2/8 hartree)
```

The `n = 2` splitting is `α²/32` hartree, 45 μeV or 10.9 GHz, `2.4 × 10⁻⁵` of the `n = 2 → 3` spacing, and the ground state is lowered by `α²/8`, 0.18 meV. Small, but larger than the precision of measured lines: Exercise 10.19 finds the Hα components moved by up to 0.017 nm, which is why the measured Hα in air is 656.28 nm and not the Bohr value 656.288 nm.

#### Exercises

**Exercise 10.19.** With the Dirac energies, find how far the five `j`-components of Hα (`3, j′ → 2, j`) move from the Bohr wavelength. Show that to first order in `α²` each shift is `−λ(72/5)ΔE_fs`, with `ΔE_fs` the fine-structure change of the transition energy in hartree.

<details><summary>Answer</summary>

The Bohr transition energy is `1/8 − 1/18 = 5/72` hartree, so `δλ = −λ ΔE_fs/(5/72) = −λ(72/5)ΔE_fs`. The components (`j′, j` = ½ ½, ½ 3/2, 3/2 ½, 3/2 3/2, 5/2 3/2) move by −0.0127, +0.0031, −0.0173, −0.0016 and −0.0032 nm, from `−0.0173 nm` (`3p₃/₂ → 2s₁/₂`) to `+0.0031 nm` (`3s₁/₂ → 2p₃/₂`). Four of five move to shorter wavelengths, so the observed blend sits slightly below the Bohr value of 656.288 nm in air; tables round it to 656.28 nm.

</details>

**Exercise 10.20.** He⁺ shows a strong line at 468.6 nm in the spectra of hot stars. Identify it and compute its vacuum and air wavelengths.

<details><summary>Answer</summary>

`4 → 3` with `Z = 2`: `1/λ = 4R_He(1/9 − 1/16)` gives 468.716 nm in vacuum and 468.585 nm in air, the He II 468.6 nm line that marks the hottest stars.

</details>

**Exercise 10.21.** The He⁺ lines ending on `n = 4` (the Pickering series) were once ascribed to hydrogen. Compare `6 → 4` with Hα.

<details><summary>Answer</summary>

`4(1/16 − 1/36) = 1/4 − 1/9`, Hα's factor exactly, so with infinite nuclear masses the lines would coincide. The reduced masses separate them: 656.202 nm against 656.470 nm in vacuum, 0.267 nm apart. Accounting for such offsets helped establish that the Pickering lines come from helium.

</details>

## 10.4 Computing Hydrogen on a Grid

Why compute numerically what has a closed form? Because no other atom has one. Helium, lithium and every molecule need a radial solver, and hydrogen is where it is tested against a known answer. This sub chapter builds the course's solver, `radial_levels_log`, explains every digit of its error, and then shows a naive grid failing in a direction intuition does not expect.

### 10.4.1 The Logarithmic Grid

The finite-difference matrix of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) lives on a uniform grid. Hydrogen asks it to resolve two very different length scales at once.

#### Two Scales at Once

1s varies on the scale `a₀/Z` at the nucleus, while `n = 4` reaches 40 `a₀`. A uniform grid fine enough for the nucleus wastes most of its points far out; one sized for the tails sees the nucleus as a single point. On a *logarithmic grid*, `r = r_min eˣ` with `x` uniform, the spacing `dr = r dx` is proportional to `r`: every factor of `e` in radius gets the same number of points, as every factor of 10 gets the same length on a slide rule. `log_grid(n, r_min, r_max)` builds it on the core's uniform `grid`:

```python
x, dx = grid(n, np.log(r_max / r_min), centered=False)
return r_min * np.exp(x), dx
```

**Example 10.18** (Where the logarithmic grid puts its points). With the defaults `n = 4000`, `r_min = 10⁻⁸`, `r_max = 200`:

```text
--- Example 10.18: Where the logarithmic grid puts its points
n = 4000, r in [1e-8, 200] a0: dx = 0.00592827
  local spacing r dx near r = 1e-8, 1e-3, 1, 40: 5.928e-11, 5.928e-06, 5.928e-03, 2.371e-01 a0
  points below 1 a0: 3107 of 4000; below 1e-3 a0: 1942
  a uniform grid of 4000 points on [0, 200] has h = 0.0500 and 20 points below 1 a0
  probability that the 1s electron is inside 1 a0: 0.3233
```

The spacing grows from `6 × 10⁻¹¹` to 0.24 at `r = 40`. A uniform grid with the same points has only 20 inside one Bohr radius, where the 1s electron spends a third of its time; the log grid has 3107. The 1942 points below `10⁻³ a₀` look extravagant, but they are the price of a tiny `r_min`, whose inner wall shifts the s levels in proportion to `r_min` ([§10.4.2](#1042-convergence-richardson-and-the-hard-sphere)).

#### The Change of Variables

In `x` the chain rule puts a first derivative into `u″`; the substitution `u = √r χ(x)` removes it. One finds `d²u/dr² = r^{−3/2}(χ″ − χ/4)` (Exercise 10.22), and multiplying the radial equation by `r^{3/2}` gives

    −½ χ″ + [(l + ½)²/2 + r² V(r)] χ = E r² χ.

With no first derivative, the core's three-point stencil applies in `x`. But `E` now multiplies `r²χ`, so the discrete problem is a *generalized* eigenproblem

    A χ = E B χ,        B = diag(r_i²),

with `A` tridiagonal. Both matrices are symmetric and `B` is positive definite, so the levels are real and the eigenvectors orthogonal with weight `B`, which is the probability measure `u² dr = χ²r² dx`: on the grid, `Σ u_i² r_i dx = 1`.

**Example 10.19** (Log-grid eigenvectors against r R_nl). `radial_levels_log` returns `u_i = √r_i χ_i`, normalized as above; the program compares them with `r R_nl` at every point:

```text
--- Example 10.19: Log-grid eigenvectors against r R_nl
  1s: max |u - r R| = 2.0e-06 (peak 0.7358), sum u^2 r dx = 1.000000000000
  2s: max |u - r R| = 4.4e-06 (peak 0.4370), sum u^2 r dx = 1.000000000000
  2p: max |u - r R| = 2.1e-06 (peak 0.4420), sum u^2 r dx = 1.000000000000
  3d: max |u - r R| = 2.1e-06 (peak 0.3272), sum u^2 r dx = 1.000000000000
```

The eigenvectors match the exact functions to a few millionths from `10⁻⁸` to 200 Bohr radii and are normalized to twelve digits. The change of variables is exact; only the stencil's `O(dx²)` remains.

#### Shift-Invert and Conditioning

The obvious reduction `y = B^{1/2}χ` gives the ordinary problem `My = Ey` with `M = B^{−1/2}AB^{−1/2}`, still tridiagonal. It is a trap. Dividing by `r_i r_j` near `r_min` turns `1/dx² ≈ 3 × 10⁴` into about `3 × 10²⁰`, and a symmetric eigensolver guarantees eigenvalues only to about `ε‖M‖`, with `ε = 2.2 × 10⁻¹⁶`: here `10⁵` hartree, for levels of size `½`.

`radial_levels_log` uses *shift-invert* instead. With a shift `σ` below the spectrum it solves

    (A − σB)⁻¹ B χ = θ χ,        θ = 1/(E − σ).

The levels nearest `σ` become the largest `θ`, which the Lanczos solver `eigsh` finds first. The huge entries are only factored, in `A − σB`, which is positive definite for `σ` below every level, and never subtracted from the small numbers we want; since the wanted `θ` are the largest, an error of `ε` times the largest eigenvalue is a relative error `ε` in exactly those. The core of the function:

```python
diag = 1 / dx**2 + (l + 0.5) ** 2 / 2 + r**2 * potential(r)
off = np.full(n - 1, -0.5 / dx**2)
a = sparse.diags([off, diag, off], [-1, 0, 1], format="csc")
b = sparse.diags(r**2, format="csc")
w, chi = eigsh(a, k, M=b, sigma=shift, which="LM", v0=np.ones(n))
```

The default `shift = −1` lies below hydrogen's ground state; for the lithium model, whose core level is at `−1.94`, the program passes `shift = −5`.

**Example 10.20** (The naive reduction against shift-invert). `M` for `l = 0` given to two LAPACK tridiagonal solvers, and shift-invert:

```text
--- Example 10.20: The naive reduction against shift-invert
largest entry of M = 2.81e+20, ||M|| ~ 5.61e+20 hartree, eps ||M|| ~ 1.2e+05 hartree
  bisection on M:      1s and 2s both off by more than 1 hartree (garbage)
  QL iteration on M:   1s -0.50000090   2s -0.12500075
  shift-invert (A, B): 1s -0.50000090   2s -0.12500075
```

Bisection, which counts eigenvalues below trial values with a tolerance set by `‖M‖`, returns garbage, wrong by more than a hartree yet within the error `ε‖M‖` it is allowed. The QL iteration happens to succeed: LAPACK orients its sweeps from the large end of a *graded* matrix (entries decreasing steadily along the diagonal), a case it handles well. That is luck of structure, not a guarantee, and bisection, the natural way to pick a few levels of a large matrix, fails. Shift-invert gives the same digits by a route that needs no luck. The lesson is general: eigenvalue errors are measured against the norm of the matrix, and a change of variables that inflates the norm can destroy accuracy the original problem had.

#### Exercises

**Exercise 10.22.** Derive the equation for `χ` from `r = eˣ` and `u = √r χ`.

<details><summary>Answer</summary>

`du/dr = r⁻¹ d/dx(e^{x/2}χ) = r^{−1/2}(χ′ + χ/2)`, and applying `r⁻¹ d/dx` again to `e^{−x/2}(χ′ + χ/2)` gives `r^{−3/2}(χ″ − χ/4)`. Insert, multiply by `r^{3/2}` and collect: `−½χ″ + [(l(l + 1) + ¼)/2 + r²V]χ = Er²χ`, with `l(l + 1) + ¼ = (l + ½)²`.

</details>

**Exercise 10.23.** What does `radial_levels_log` return for hydrogen with `shift = 0`?

<details><summary>Answer</summary>

The levels nearest 0: `−0.00312, −0.00111, +0.00125, +0.00392`, high Rydberg states squeezed by the wall at `r_max = 200` and continuum states, not 1s to 4s. Shift-invert finds eigenvalues near the shift, and `A − 0·B` is no longer positive definite.

</details>

**Exercise 10.24.** Why is the grid normalization `Σ u_i² r_i dx` and not `Σ u_i² dx`?

<details><summary>Answer</summary>

`dr = r dx`, so `∫ u² dr ≈ Σ u_i² r_i dx = Σ χ_i² r_i² dx`, the `B`-norm. Without the factor `r_i` the 1942 points below `10⁻³ a₀` would weigh as much as the points where the electron is.

</details>

### 10.4.2 Convergence, Richardson and the Hard Sphere

A numerical answer is only as useful as our knowledge of its error. This section measures the solver's error, removes most of it, and explains the rest.

#### Second Order and Richardson Extrapolation

The three-point stencil errs by `O(dx²)`, so `E(dx) = E + C dx² + O(dx⁴)`, and halving `dx` should divide the error by 4. Two runs also cancel the leading term:

    E_R = [4E(dx/2) − E(dx)]/3

has no `dx²` term. This is *Richardson extrapolation* (Richardson 1911), used on the oscillator in [§5.4.2](05-harmonic-oscillator.md#542-not-variational-and-what-comes-next): the trick of a surveyor who measures a coastline with two rulers and, knowing how the answer depends on the ruler, extrapolates to a ruler of zero length.

**Example 10.21** (p, d and f levels at dx and dx/2). With 3999 and 7999 points:

```text
--- Example 10.21: p, d and f levels at dx and dx/2
  errors E_nl + 1/(2n^2) in hartree, dx = 0.00593 and dx/2
  2p: dx -2.518e-07  dx/2 -6.295e-08  ratio 4.000  Richardson +3.6e-13
  3p: dx -4.273e-07  dx/2 -1.068e-07  ratio 4.000  Richardson +1.5e-12
  4p: dx -5.351e-07  dx/2 -1.338e-07  ratio 4.000  Richardson +3.6e-12
  3d: dx -1.153e-07  dx/2 -2.883e-08  ratio 4.000  Richardson +2.2e-13
  4d: dx -2.661e-07  dx/2 -6.653e-08  ratio 4.000  Richardson +1.2e-12
  4f: dx -6.581e-08  dx/2 -1.645e-08  ratio 4.000  Richardson +1.6e-13
```

Every ratio is 4.000, the signature of second order, and every error is negative: finite-difference levels of smooth problems lie below the exact ones, as for the oscillator in [§5.4.2](05-harmonic-oscillator.md#542-not-variational-and-what-comes-next) (the computational-physics book, §11.2.2, explains why through the lattice dispersion). Richardson then leaves `10⁻¹³` to `4 × 10⁻¹²` hartree, five orders below the raw errors: twelve digits from two runs of a few thousand points.

#### The Hard Sphere at r_min

The s levels differ. The grid starts at `r_min`, and `u(r_min) = 0` puts a tiny hard sphere at the nucleus. For `l ≥ 1` it does not matter, since `u ~ r^{l+1}` is negligible there; an s function, `u ≈ u′(0)r`, has a slope for the wall to push against.

How hard? Let `u` and `w` solve the equation with walls at `a` and `a + δ`, with energies `E` and `E′`. Multiply each equation by the other function, subtract and integrate from `a + δ` to infinity. The potential terms cancel and the kinetic terms leave a boundary term (the Wronskian argument of [§4.2.1](04-square-wells.md#421-inside-outside-and-the-matching-conditions)):

    (E − E′) ∫ uw dr = −½ u(a + δ) w′(a + δ) ≈ −½ u′(a)² δ.

The level rises at the rate `dE/da = ½u′(a)²`, in SI `(ħ²/2m)u′(a)²`: the force of the wave on the wall, like a gas pressing on a piston. Growing the hard sphere from radius 0 to `a` raises the level by `ΔE ≈ ½u′(0)²a`. For s states `u′(0) = R(0) = 2(Z/n)^{3/2}`, so the shift is `2Z³r_min/n³`: `2 × 10⁻⁸` hartree for 1s at `r_min = 10⁻⁸`. It does not depend on `dx`, so Richardson cannot remove it; it is not a discretization error but a different problem, hydrogen with a hard-sphere nucleus.

**Example 10.22** (The s levels and the wall at r_min).

```text
--- Example 10.22: The s levels and the wall at r_min
  1s: dx -8.957e-07  dx/2 -2.089e-07  ratio 4.287  wall removed 4.0000  Richardson +2.000e-08 (2r_min/n^3 2.000e-08)
  2s: dx -7.529e-07  dx/2 -1.864e-07  ratio 4.040  wall removed 4.0000  Richardson +2.502e-09 (2r_min/n^3 2.500e-09)
  3s: dx -7.386e-07  dx/2 -1.841e-07  ratio 4.012  wall removed 4.0001  Richardson +7.441e-10 (2r_min/n^3 7.407e-10)
  4s: dx -7.351e-07  dx/2 -1.835e-07  ratio 4.005  wall removed 4.0001  Richardson +3.183e-10 (2r_min/n^3 3.125e-10)
```

The raw 1s ratio is 4.287, because the constant wall shift contaminates both errors; removing `2r_min/n³` restores 4.0000. After Richardson, what is left is the wall shift, matching the formula to a few `10⁻¹²`, the residual seen for the p levels. Every digit is accounted for: `O(dx²)` from the stencil, removed by Richardson, and `2r_min/n³` from the wall.

**Example 10.23** (Moving the wall out). The formula is first order in `r_min`. The program repeats the Richardson pair with `r_min = 10⁻³` and `10⁻⁴` and subtracts the levels at `10⁻⁸`:

```text
--- Example 10.23: Moving the wall out
  r_min = 0.001:
    1s: shift 1.9679e-03   2 r_min/n^3 = 2.0000e-03   ratio 0.9840
    2s: shift 2.4638e-04   2 r_min/n^3 = 2.5000e-04   ratio 0.9855
    2p: shift +6.2e-11
    3p: shift +2.1e-11
  r_min = 0.0001:
    1s: shift 1.9956e-04   2 r_min/n^3 = 2.0000e-04   ratio 0.9978
    2s: shift 2.4949e-05   2 r_min/n^3 = 2.5000e-05   ratio 0.9980
    2p: shift -2.8e-13
    3p: shift -1.3e-12
  1s: relative correction falls 7.3-fold when r_min falls tenfold
```

At `r_min = 10⁻⁴` the 1s shift is within 0.2% of `2r_min/n³`, at `10⁻³` within 1.6%. The relative correction falls sevenfold for a tenfold smaller `r_min`, roughly in proportion as a next-order term should, so at `10⁻⁸` it is unmeasurable. The p levels ignore even a wall at `10⁻³`: with `u ~ r²` their shift scales as `r_min³`, and the computed changes stay below `10⁻¹⁰`. This is the notebook's "Try this" experiment, made quantitative.

#### Nodes and the n² Degeneracy

The eigenvectors carry the predicted quantum numbers. `count_radial_nodes` counts sign changes, ignoring the tails where `|u|` is below `10⁻⁸` of its maximum and round-off could fake a sign flip. Grouping the levels of all `l` by energy and summing `2l + 1` recovers the degeneracy.

**Example 10.24** (Nodes and the n² degeneracy from the computed levels). From the solutions of Examples 10.21 and 10.22:

```text
--- Example 10.24: Nodes and the n^2 degeneracy from the computed levels
  n   levels within 1e-5 of -1/(2n^2)    radial nodes    sum of (2l + 1)
  1   1s                                0               1
  2   2s 2p                             1 0             4
  3   3s 3p 3d                          2 1 0           9
  4   4s 4p 4d 4f                       3 2 1 0         16
```

Levels of different `l` coincide to `10⁻⁵` or better, the nodes count down from `n − 1` to 0 across each shell, and the degeneracies are 1, 4, 9, 16. The solver knows nothing of the Runge–Lenz symmetry; the degeneracy emerges from the numbers, a strong check on both.

#### Exercises

**Exercise 10.25.** Show that growing a hard sphere at the nucleus from radius `0` to `a` raises a level by `ΔE ≈ (ħ²/2m) u′(0)² a`.

<details><summary>Answer</summary>

Moving the hard sphere's surface outward, from `a` to `a + δ`, raises the energy at the rate `(ħ²/2m)u′(a)²`, the force of the wave on the wall, by the Wronskian argument above. Growing the sphere from radius 0 to `a` raises it by `∫₀^a (ħ²/2m)u′(s)² ds ≈ (ħ²/2m)u′(0)²a` for small `a`, which is `2Z³a/n³` for s states in atomic units.

</details>

**Exercise 10.26.** Derive the Richardson formula from `E(dx) = E + C dx² + O(dx⁴)`. Why does it leave the wall shift?

<details><summary>Answer</summary>

`4E(dx/2) − E(dx) = 4E + C dx² − E − C dx² + O(dx⁴) = 3E + O(dx⁴)`; divide by 3. A shift `s` that is the same at both spacings passes through unchanged, `(4s − s)/3 = s`: Richardson removes only errors that depend on the step as assumed.

</details>

**Exercise 10.27.** Without Richardson, what `dx`, and how many points, would give 2p to `10⁻⁹` hartree?

<details><summary>Answer</summary>

From Example 10.21, the error is `C dx²` with `C = −7.16 × 10⁻³`. `|C| dx² = 10⁻⁹` gives `dx = 3.74 × 10⁻⁴`, and with `ln(r_max/r_min) = 23.7` about 63,000 points. Richardson with 4000 and 8000 points does a thousand times better.

</details>

### 10.4.3 Where Intuition Fails: The Cusp on a Uniform Grid

[§9.3.1](09-angular-momentum.md#931-separating-the-schrödinger-equation) introduced `radial_levels_uniform`, the core's finite-difference Hamiltonian on a uniform grid from `r = 0`, and [§9.3.3](09-angular-momentum.md#933-the-isotropic-oscillator) solved the isotropic oscillator with it. On hydrogen it gives a surprise.

#### The Uniform Grid from the Origin

On a uniform grid, finite-difference levels of smooth problems converge as `h²` from below, like the p levels of Example 10.21, and one would expect similar errors for states of similar size.

**Example 10.25** (1s and 2p on a uniform grid at h = 0.02). `radial_levels_uniform(lambda r: -1/r, l, 30.0, 1499, k=1)`:

```text
--- Example 10.25: 1s and 2p on a uniform grid at h = 0.02
  1s: E(h) = -0.49995001, error +4.9990e-05, error/h^2 = +0.12498
  2p: E(h) = -0.12500104, error -1.0404e-06, error/h^2 = -0.00260
  |1s error| / |2p error| = 48.1
  log grid, 4000 points: 1s error -8.95e-07, 56 times smaller
```

Both expectations fail. The 1s level is too *high*, by 48 times the 2p error, which is small and negative as usual, and the log grid's 1s error is 56 times smaller still and of the usual sign. Something about 1s, and not its size (2p is larger and better), defeats the uniform grid.

#### The Error Formula

On a smooth `u` the three-point stencil gives `u″ + (h²/12)u⁗ + O(h⁴)`, so the grid Hamiltonian is the true one plus `−(h²/24)d⁴/dr⁴`, and to first order

    E(h) − E ≈ −(h²/24) ⟨u|u⁗⟩.

Integrating by parts twice, everything vanishes at infinity, and at the origin `u(0) = 0` kills one boundary term but not the other:

    ⟨u|u⁗⟩ = ∫₀^∞ (u″)² dr + u′(0) u″(0).

For `l ≥ 1`, `u′(0) = 0` and the error `−(h²/24)∫(u″)² dr` is negative, the usual result. For `l = 0` the radial equation near the origin gives `u″ ≈ −(2Z/r)u ≈ −2Z u′(0)`, so

    E(h) − E ≈ −(h²/24) [∫ (u″)² dr − 2Z u′(0)²].

The boundary term has the opposite sign. For 1s, `u = 2r e^{−r}`: `∫(u″)² dr = 5` and `2Zu′(0)² = 8`, so `E(h) − E = −(h²/24)(5 − 8) = +h²/8`; the boundary term wins. For 2p, `∫(u″)² dr = 1/16` and the error is `−h²/384`. The ratio is 48.

**Example 10.26** (The cusp error from two integrals). The integrals by quadrature, with `u″` from the radial equation, and `(E(h) − E)/h²` measured at four spacings:

```text
--- Example 10.26: The cusp error from two integrals
  state   int (u'')^2 dr   2Z u'(0)^2   predicted error/h^2
   1s     5.000000         8.000000     +0.125000
   2p     0.062500         0.000000     -0.002604
   h       1s error/h^2   2p error/h^2
   0.08    +0.12460       -0.002607
   0.04    +0.12490       -0.002604
   0.02    +0.12498       -0.002601
   0.01    +0.12499       -0.002591
   2p with r_max = 50 at h = 0.01: -0.0026042
```

The predicted `+1/8` and `−1/384` match to a fraction of a percent at every `h`, and the 1s column converges to `1/8`. The 2p column drifts at the smallest `h` for another reason: the outer wall at `r = 30` raises 2p by about `10⁻⁹` hartree, a shift that does not shrink with `h` and so grows when divided by `h²`. With `r_max = 50` the coefficient is `−0.0026042 = −1/384`. The formula is the leading term of an asymptotic expansion, and it explains both surprises: the sign, from the boundary term, and the size, from `2Zu′(0)²`, large for compact s states.

#### Kato's Cusp and the Odd Extension

`u″(0) = −2Z u′(0)` is *Kato's cusp condition* (Kato 1957), usually written

    R′(0)/R(0) = −Z.

The wave function has a kink at a nucleus of charge `Z`, with a slope fixed by `Z`: the `1/r` singularity of the potential must be cancelled by one in the kinetic energy, and `e^{−Zr}` does exactly that. It holds for every s state, and at every nucleus of every atom and molecule, a standard test of approximate wave functions in quantum chemistry.

Why does the grid stumble? With `u₀ = 0` at `r = 0`, the stencil at the first point effectively sees `u(−h) = −u(h)`: the grid extends `u` as an *odd* function. The odd extension of `2r e^{−r}` is `2r e^{−|r|}`, whose second derivative jumps from `−4` just right of the origin to `+4` just left of it, and the stencil differentiates across that jump. For 2p, `u ~ r²` and nothing jumps. It is like measuring the bend of a road with three stakes straddling a sharp corner: the curvature belongs to neither side.

The log grid escapes twice over: its spacing `r dx` near the nucleus is tiny, and in `x` the function `χ = u/√r` is smooth, since `r = r_min eˣ` sends the origin to `x = −∞`. The cusp is still in the wave function, and the computed eigenvector shows it.

**Example 10.27** (Reading Kato's cusp off a computed eigenvector). `d ln R/dr` of `R = u/r` from `radial_levels_log`, by differences, against the closed form, for two inner walls:

```text
--- Example 10.27: Reading Kato's cusp off a computed eigenvector
  d ln R/dr of the log-grid eigenvectors (n = 8000) against the closed form
  r_min    r        1s grid     1s exact    2s grid     2s exact
  1e-08  0.0010   -0.990048   -1.000000   -0.990298   -1.000250
  1e-08  0.0100   -0.999901   -1.000000   -1.002411   -1.002510
  1e-12  0.0010   -1.000084   -1.000000   -1.000334   -1.000250
  1e-12  0.0100   -1.000005   -1.000000   -1.002521   -1.002516
```

With `r_min = 10⁻¹²` the logarithmic derivative is `−1` to `10⁻⁴` for 1s, and for 2s it follows `−½ − ½/(1 − r/2)`, which tends to `−Z = −1` at the origin: Kato's condition read off a numerical eigenvector. With the default `r_min = 10⁻⁸` the values at `r = 10⁻³` are off by 0.01. That is the hard sphere again: near the wall `u ≈ u′(0)(r − r_min)`, which changes `u` by the relative amount `r_min/r` but the slope of `ln R` by `r_min/r²`, still `0.01` at `r = 10⁻³`.

#### Exercises

**Exercise 10.28.** How does the uniform-grid 1s error scale with `Z`? Check with He⁺ at `h = 0.02`.

<details><summary>Answer</summary>

Lengths scale as `1/Z` and energies as `Z²`, so spacing `h` at charge `Z` is spacing `Zh` for hydrogen with energies times `Z²`: the error is `Z²(Zh)²/8 = Z⁴h²/8`. For He⁺, `Z⁴/8 = 2`; the program measures 1.9984 (with `r_max = 15`). The `Z⁴` growth is one reason all-electron atomic codes use logarithmic or similarly graded grids.

</details>

**Exercise 10.29.** Explain why the log grid shows a clean ratio of 4 for s states once the wall shift is removed.

<details><summary>Answer</summary>

Near the nucleus `u ≈ u′(0)r(1 − Zr + …)`, so `χ = u/√r ≈ u′(0) r_min^{1/2} e^{x/2}(1 − Z r_min eˣ + …)`, analytic in `x` with no kink. The stencil's Taylor expansion holds everywhere and the error is a clean `C dx²`; the inner wall adds only the `dx`-independent hard-sphere shift. On the uniform grid the kink sits on the boundary, and its odd extension puts a jump in `u″` right where the stencil works.

</details>

**Exercise 10.30.** Quadrature gives `∫(u″)² dr = 5, 13/16, 7/27, 29/256` for `ns`, `n = 1 … 4`. Find the pattern and predict the uniform-grid error of every s level.

<details><summary>Answer</summary>

The integrals fit `(8n − 3)/n⁴`, and `2Zu′(0)² = 8/n³`. The error coefficient is `−(1/24)[(8n − 3)/n⁴ − 8n/n⁴] = 1/(8n⁴)`: every s level is too high by `h²/(8n⁴)`. The program checks the integrals for `n = 2, 3, 4` and measures `0.0078124`, `0.0015432` and `0.0004883` against `1/128`, `1/648` and `1/2048`. The cusp term always wins, fading as `1/n⁴` with the shrinking slope `u′(0)`.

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
