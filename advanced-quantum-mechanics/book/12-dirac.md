# Chapter 12 — Relativistic Quantum Mechanics: Klein–Gordon and Dirac

The Schrödinger equation is built on the Newtonian energy `E = p²/2m + V`. The electron in hydrogen moves at about `v/c ≈ α ≈ 1/137`, so relativity changes its energy by a part in `10⁵`. But that is exactly the size of the fine structure of [Chapter 9](09-atomic-structure.md#91-the-fine-structure-of-hydrogen), and that chapter had to borrow three corrections, the relativistic kinetic energy, the spin–orbit coupling with its Thomas factor ½, and the Darwin term, from an equation it never wrote down. It also put in the electron's magnetic moment, `g = 2`, by hand. This chapter writes that equation down. It is the Dirac equation, and it delivers all four items from one line.

The road passes through the Klein–Gordon equation, the most obvious relativistic wave equation, whose density is not positive and so cannot be a probability. Dirac's cure was to take a square root of the operator `p² + m²`, which forces the wave function to have four components and makes spin ½ appear unasked. The cure predicts `g = 2` and the exact hydrogen spectrum up to the Lamb shift. It keeps one problem it cannot solve by itself: states of negative energy. The last sub chapter shows three places where they make a one-particle reading impossible, the Klein paradox, the trembling motion called *Zitterbewegung*, and the collapse of the 1s level for `Zα > 1`. All three point to the Compton wavelength `ħ/mc` and to the same way out, a theory of fields.

After this chapter you will be able to derive the Klein–Gordon current, construct the Dirac matrices and prove that they must be 4×4, find the free spinors and their conserved spin operators, derive `g = 2`, compute and expand the exact Dirac and Klein–Gordon hydrogen levels, and compute the Klein step and the Zitterbewegung with the course module `aqm.py`. This last chapter closes the loop with [Chapter 9](09-atomic-structure.md) and opens the door to a course in quantum field theory.

The chapter uses natural units, `ħ = c = 1`, with the metric `g = diag(1, −1, −1, −1)` and the conventions of Bjorken and Drell (1964). Energies and momenta inside the Dirac matrices are in units of the mass `m`; hydrogen energies are fractions of `mc²` or eV; the electron scales of [Sub chapter 12.4](#124-where-the-one-particle-picture-breaks) are in SI. The program `book/examples/ch12.py` checks every number quoted below, and the notebook `notebooks/ch12-dirac.ipynb` draws the figures described in words.

## 12.1 The Klein–Gordon Equation

The obvious relativistic recipe keeps `E → i∂_t`, `p → −i∇` and applies it to the relativistic energy. It works for the spectrum and fails for the probability.

### 12.1.1 Quantizing E² = p² + m²

First the units and notation, then the wave equation.

#### Natural Units and Four-Vectors

With `ħ = c = 1` only one unit is left, an energy. A mass is measured by its rest energy, a length by an inverse energy through

    ħc = 197.327 MeV fm.

The natural length of the electron is the reduced Compton wavelength `ƛ_C = ħ/mc`, at which the energy needed to confine it, about `ħc/ƛ_C`, equals its rest energy. Confining it more tightly can make a pair, so `ħ/mc` is where a one-particle theory ends.

Relativity bundles time and space into four-vectors: `x^μ = (t, x)` and `p^μ = (E, p)`, `μ = 0, 1, 2, 3`. Indices are lowered with the metric, `x_μ = (t, −x)`, and a repeated upper and lower index is summed, so `p_μx^μ = Et − p·x` and the mass shell is `p_μp^μ = E² − p² = m²`. The derivative `∂_μ = (∂_t, ∇)` has a lower index, and the quantization rule is `p^μ → i∂^μ`. The Bohr radius is `ƛ_C/α`, the Rydberg energy `α²mc²/2`, and the 1s speed `αc`, so relativity enters atoms through powers of `Zα`.

**Example 12.1** (Natural units for the electron). The program computes the rest energy, the Compton length and the Bohr radius from the constants in `aqm.py`, and checks each against CODATA's tabulated value:

```text
--- Example 12.1: Natural units for the electron
mc^2 = 0.51099895 MeV, hbar c = 197.326980 MeV fm, 1/alpha = 137.035999
hbar/mc = hbar c/mc^2 = 386.15927 fm;  a0 = (hbar/mc)/alpha = 52917.7 fm
Ry = alpha^2 mc^2/2 = 13.6056931 eV;  v/c in the 1s orbit ~ alpha = 0.0072974
```

The Bohr radius is 137 Compton lengths, which is why non-relativistic atomic physics works. In a hydrogen-like ion the radius shrinks and the speed grows by `Z`: in uranium the 1s electron moves at `0.67c` within one and a half Compton lengths of the nucleus ([Sub chapter 12.3](#123-the-non-relativistic-limit-g--2-and-hydrogen)).

#### From the Energy–Momentum Relation to a Wave Equation

Applying `E → i∂_t`, `p → −i∇` to `E² = p² + m²` gives

    (∂_t² − ∇² + m²) φ = 0,    or    (∂_μ∂^μ + m²) φ = 0.

This is the Klein–Gordon equation. Schrödinger tried it first and set it aside because its hydrogen fine structure disagreed with experiment ([§12.1.3](#1213-spin-0-hydrogen) shows why); Klein, Gordon and others published it in 1926. It is Lorentz invariant, since `∂_μ∂^μ` is a scalar, and a plane wave `e^{−i(Et − p·x)}` solves it whenever `E² = p² + m²`. Squaring avoids the operator `√(−∇² + m²)`, which is non-local over a Compton length, at the price of a second time derivative that returns in the next section.

The non-relativistic limit is inside the equation. The energy of a slow particle is

    E = √(p² + m²) = m + p²/2m − p⁴/8m³ + p⁶/16m⁵ − …,

a rest energy, the Newtonian kinetic energy, and corrections in powers of `(v/c)²`. The `−p⁴/8m³` term is the relativistic kinetic correction of [§9.1.2](09-atomic-structure.md#912-the-relativistic-kinetic-energy-and-the-darwin-term). Writing `φ = e^{−imt}χ` peels off the rest energy and turns the equation into Schrödinger's for slow `χ` (Exercise 12.1).

**Example 12.2** (The relativistic kinetic energy and its expansion). The program compares the exact kinetic energy with one and two terms of its expansion, and checks with finite differences in `t` and `x` that a plane wave solves the Klein–Gordon equation:

```text
--- Example 12.2: The relativistic kinetic energy and its expansion
   p/m    E - m (exact)   p^2/2m      p^2/2m - p^4/8m^3
   0.1   0.00498756    0.00500000  0.00498750
   0.5   0.11803399    0.12500000  0.11718750
   1.0   0.41421356    0.50000000  0.37500000
   3.0   2.16227766    4.50000000  -5.62500000
(exact - two terms)/p^6 at p = 0.01: 0.062496  (next term +p^6/16m^5)
plane wave p = 0.75, E = +-1.25: |(d_t^2 - d_x^2 + m^2) phi| = 1.8e-07 (finite differences, h = 1e-3)
```

At `p = 0.1m`, a 2.5 keV electron, two terms are good to five significant digits, and the remainder over `p⁶` is the next coefficient, `1/16`. At `p = 3m` the series is useless: it converges only for `p < m`, because `√(1 + x²)` has branch points at `x = ±i`. The exact form `E − m = p²/(E + m)`, the program's independent check, returns in [§12.2.2](#1222-free-particles). The residual `1.8 × 10⁻⁷` is the `O(h²)` finite-difference error.

#### Exercises

**Exercise 12.1.** Substitute `φ = e^{−imt}χ` into the Klein–Gordon equation with a potential, `((i∂_t − V)² + ∇² − m²)φ = 0`. Show that if `i∂_tχ` and `Vχ` are small compared with `mχ`, then `χ` obeys the Schrödinger equation.

<details><summary>Answer</summary>

`i∂_tφ = e^{−imt}(m + i∂_t)χ`, so `(i∂_t − V)²φ = e^{−imt}[m² + 2m(i∂_t − V) + (i∂_t − V)²]χ`. The `m²` cancels the mass term, and dividing by `2m` gives

    i∂_tχ = −∇²χ/2m + Vχ − (i∂_t − V)²χ/2m.

The last term is smaller than the others by the ratio of the kinetic or potential energy to `m`, of order `(v/c)²`. Dropping it leaves the Schrödinger equation; keeping it to first order gives the `−p⁴/8m³` correction.

</details>

**Exercise 12.2.** At what momentum does `p²/2m` overestimate the exact `E − m` by 1%? What kinetic energy does an electron have there?

<details><summary>Answer</summary>

With `s = (p/m)²`, require `√(1 + s) − 1 = 0.99 s/2`. Squaring `1 + s = (1 + 0.495s)²` gives `0.01 s = 0.245025 s²`, so `s = 0.040812`, `p = 0.20202 m`, and the kinetic energy is `mc²(√(1 + s) − 1) = 10.32 keV`. The quick estimate, relative correction `(p⁴/8m³)/(p²/2m) = s/4 = 0.01`, gives `s = 0.04`. The quantum mechanics book found a similar threshold, about 20 keV, for a 1% change in the de Broglie wavelength (its Exercise 1.18).

</details>

### 12.1.2 The Conserved Current and Its Sign

A one-particle equation needs a conserved, positive density to serve as a probability. The Klein–Gordon density is conserved but not positive.

#### The Continuity Equation

The quantum mechanics book derived `∂_tρ + ∇·j = 0` for the Schrödinger equation (its §2.4.1). The same trick works here: multiply the Klein–Gordon equation by `φ*`, its conjugate by `φ`, and subtract. The mass terms cancel and a divergence is left, `∂_μ(φ*∂^μφ − φ∂^μφ*) = 0`. So

    j^μ = (i/2m)(φ*∂^μφ − φ∂^μφ*),    ∂_μj^μ = 0.

The factor `i/2m` makes the spatial part the Schrödinger current. The time component is new,

    ρ = (i/2m)(φ*∂_tφ − φ∂_tφ*),

and contains a time derivative because the equation is second order in time. For a plane wave `e^{−i(Et − p·x)}` it gives `ρ = (E/m)|φ|²`, and the equation admits both `E = ±√(p² + m²)`. For the minus sign the density is negative.

**Example 12.3** (The Klein–Gordon density of both signs of energy). The program builds the plane wave with `p = 0.75`, `m = 1` for `E = ±1.25`, and evaluates `ρ` and `j` with central differences:

```text
--- Example 12.3: The Klein-Gordon density of both signs of energy
E = +1.25: rho = +1.250000  (E/m = +1.25),  j = +0.750000  (p/m = 0.75),  j/rho = +0.600000
E = -1.25: rho = -1.250000  (E/m = -1.25),  j = +0.750000  (p/m = 0.75),  j/rho = -0.600000
```

Both waves carry the current `p/m`, but their densities have opposite signs. The ratio `j/ρ` is the group velocity `dE/dp = p/E` of each branch, `+0.6` and `−0.6`, since the negative branch slopes downward. Negative density moving left is a current to the right, the first hint of an antiparticle.

#### Charge, Not Probability

Could the negative energies simply be forbidden? Not in general. A second-order equation takes `φ` and `∂_tφ` at `t = 0` as independent initial data, and expanding them in plane waves fixes a positive- and a negative-energy amplitude for every momentum. Only special data avoid the negative energies, and any potential that varies over a Compton length mixes the two kinds.

Think of a bank statement. Each mode is an account holding a deposit or a debt; `Q = ∫ρ d³x` is the balance, conserved by the continuity equation. A negative balance is legitimate, but nobody would call it a probability. Field theory takes exactly this reading: `qρ` is a charge density, with positive-energy modes carrying charge `+q` and negative-energy modes `−q`. For a neutral spin-0 particle such as the `π⁰` the field is real and the charge vanishes identically.

**Example 12.4** (A Klein–Gordon state with negative total charge). On a periodic interval of length `2π` the program superposes a positive-energy wave with `p₁ = 1` and a negative-energy wave with `p₂ = 2`, weights `|a|² = |b|² = ½`, and integrates `ρ` at three times:

```text
--- Example 12.4: A Klein-Gordon state with negative total charge
t = 0: charge per unit length = -0.410927;  rho ranges over [-0.8219, +0.0000]
t = 1: charge per unit length = -0.410927;  rho ranges over [-0.8218, -0.0000]
t = 2: charge per unit length = -0.410927;  rho ranges over [-0.8218, -0.0000]
closed form |a|^2 E1/m - |b|^2 E2/m = 0.5 sqrt2 - 0.5 sqrt5 = -0.410927
```

The total is negative and constant. Cross terms integrate to zero, so the balance is `½√2 − ½√5`, and here the density is `≤ 0` everywhere. No probability reading survives that.

#### Exercises

**Exercise 12.3.** Show that for `φ = e^{−i(Et − p·x)}` the current is `j = (p/m)|φ|²` for either sign of `E`, and that `j/ρ` is the group velocity of the branch.

<details><summary>Answer</summary>

`∇φ = ipφ`, so `j = (−i/2m)(2ip)|φ|² = (p/m)|φ|²`, independent of `E`. With `ρ = (E/m)|φ|²`, `j/ρ = p/E`, and on `E = ±√(p² + m²)` the slope is `dE/dp = ±p/√(p² + m²) = p/E`, as Example 12.3 found.

</details>

**Exercise 12.4.** Take real initial data, `φ(x, 0) = e^{−x²}` and `∂_tφ(x, 0) = 0`. What is the total charge, and what does it say about the mode content?

<details><summary>Answer</summary>

`ρ` vanishes at every point at `t = 0` because `∂_tφ = 0` (the program confirms it), and `Q` is conserved, so `Q = 0` forever. Each mode contributes `(E_p/m)(|a_p|² − |b_p|²)`, so the positive- and negative-energy weights are equal mode by mode: a real field with zero initial velocity is particle and antiparticle in equal measure, the natural state of a neutral field and nothing like one particle.

</details>

### 12.1.3 Spin-0 Hydrogen

The Coulomb problem maps exactly onto non-relativistic hydrogen. The answer is wrong for the electron, instructively.

#### The Coulomb Problem Solved Exactly

A potential enters through `i∂_t → i∂_t − V`, so a stationary state obeys `(E − V)²φ = (−∇² + m²)φ`. With `V = −Zα/r` and `φ = (u/r)Y_lm`, as in the quantum mechanics book's §9.3.1, expanding the square gives

    −u″ + [l(l + 1) − Z²α²]u/r² − (2EZα/r)u = (E² − m²)u.

Non-relativistic hydrogen, multiplied by `2m`, reads

    −u″ + l(l + 1)u/r² − (2mZα/r)u = 2mε u,    2mε = −m²Z²α²/N²,  N = n_r + l + 1.

The forms match under the dictionary `m → E` in the Coulomb term, `2mε → E² − m²`, and `l(l + 1) → λ(λ + 1) = l(l + 1) − Z²α²`, whose regular root is `λ = −½ + √((l + ½)² − Z²α²)`. Translating the known answer, `E² − m² = −E²Z²α²/(n_r + λ + 1)²`, so

    E_nl = m [1 + Z²α²/ν²]^{−1/2},    ν = n − l − ½ + √((l + ½)² − Z²α²).

The extra `−Z²α²/r²`, an attractive inverse-square term, pulls the effective angular momentum `λ` slightly below `l` and the levels down with it.

The course's `klein_gordon_hydrogen_energy(n, l, Z, binding=True)` returns the binding `1 − E/mc²`. Binding energies are `10⁻⁵` of `mc²` and fine structure `10⁻⁹`, so computing `1 − E` naively would lose half the digits. The module writes `1 − (1 + x)^{−1/2} = −expm1(−½ log1p(x))`, accurate for small `x`:

```python
nu = n - l - 0.5 + np.sqrt((l + 0.5) ** 2 - za**2)
b = -np.expm1(-0.5 * np.log1p(za**2 / nu**2))
```

**Example 12.5** (Klein–Gordon hydrogen). The program evaluates the three lowest levels against the Bohr energies `Ry/n²`:

```text
--- Example 12.5: Klein-Gordon hydrogen
level  binding (eV)    Bohr Ry/n^2 (eV)  binding - Bohr (micro-eV)
  1s   13.6065989      13.6056931         905.753
  2s   3.4015705      3.4014233         147.182
  2p   3.4014497      3.4014233          26.415
```

The levels lie below Bohr's by tens to hundreds of micro-electronvolts, of order `α²Ry`. Each agrees with the closed form to `10⁻¹⁰` and with its `α⁴` expansion (next topic) to order `α⁶mc²`.

#### Fine Structure That Depends on l

To order `(Zα)⁴` (Exercise 12.6),

    E_nl − m = −(Z²Ry/n²) [1 + (Z²α²/n²)(n/(l + ½) − ¾)].

The fine-structure formula of [§9.1.3](09-atomic-structure.md#913-spinorbit-coupling-and-the-j-only-formula) is the same with `j` in place of `l`. A spin-0 particle feels the relativistic kinetic correction but has no spin–orbit or Darwin term, so its levels depend on `l`. For `n = 2` Klein–Gordon splits `2s` from `2p`, while Dirac's equation, and nature up to the Lamb shift, keep `2s₁/₂` and `2p₁/₂` together.

**Example 12.6** (The Klein–Gordon 2p − 2s splitting). For `n = 2` the bracket gives `13/4` for `2s` and `7/12` for `2p`, so `E(2p) − E(2s) = (Ry/4)(α²/4)(13/4 − 7/12) = α²Ry/6`. The program computes the exact difference:

```text
--- Example 12.6: The Klein-Gordon 2p - 2s splitting
Klein-Gordon: E(2p) - E(2s) = 120.7669 micro-eV = 29.201 GHz (2s lower)
alpha^2 Ry/6 = 29.198 GHz;  Dirac: 2s1/2 and 2p1/2 degenerate, 0 GHz
```

The leading formula is off by a relative `10⁻⁴`, the size of the next order. Real hydrogen looks nothing like this: `2p₃/₂` lies 10.9 GHz above `2p₁/₂`, and `2s₁/₂` lies 1.06 GHz above `2p₁/₂` (the Lamb shift). A spin-0 electron would put `2s` 29 GHz *below* `2p`. The Klein–Gordon equation is the right one for pionic atoms, in which a spin-0 `π⁻` replaces the electron, and the wrong one for the electron.

#### Exercises

**Exercise 12.5.** For what `Z` does the Klein–Gordon 1s level cease to exist? What is its binding energy at the edge, and at `Z = 68`?

<details><summary>Answer</summary>

For `l = 0`, `√(¼ − Z²α²)` is real only for `Zα ≤ ½`, `Z ≤ 68.5`. At `Zα = ½`, `ν = ½` and `E = m/√2`, a binding of `1 − 1/√2 = 0.292893 mc²`. At `Z = 68` the program gives `0.250757 mc²`. Beyond the edge the `−Z²α²/r²` attraction beats the centrifugal barrier, `λ` turns complex and the particle "falls to the centre". The Dirac 1s level survives twice as far ([§12.3.3](#1233-heavy-ions-and-the-collapse-at-zα--1)).

</details>

**Exercise 12.6.** Expand `E_nl` to order `(Zα)⁴` and check the result numerically for `n = 3`.

<details><summary>Answer</summary>

With `x = Zα`, `√((l + ½)² − x²) = (l + ½) − x²/(2l + 1) + O(x⁴)`, so `1/ν² = (1/n²)(1 + 2x²/(n(2l + 1)))`. With `y = x²/ν²` and `(1 + y)^{−1/2} = 1 − y/2 + 3y²/8`,

    E/m = 1 − x²/2n² − x⁴/(n³(2l + 1)) + 3x⁴/8n⁴ = 1 − (x²/2n²)[1 + (x²/n²)(n/(l + ½) − ¾)].

For `n = 3`, `l = 0, 1, 2` the program finds `|exact − expansion| ≤ 0.05α⁶mc²`.

</details>

## 12.2 The Dirac Equation

Dirac (1928) traced the trouble to the second time derivative and asked for an equation of first order in time whose solutions still obey `E² = p² + m²`.

### 12.2.1 Factoring the Square Root

The task is to write `p² + m²` as the square of something linear in `p`. Real numbers cannot factor `x² + y²` either; complex numbers can, `(x + iy)(x − iy)`, and matrices factor `p² + m²`.

#### Why Four Components

Dirac's ansatz is a Hamiltonian linear in momentum,

    i∂_tψ = Hψ,    H = α·p + βm,

with four constant coefficients `α₁, α₂, α₃, β`. Squaring it while keeping the order of products,

    H² = ½ Σ_ij {α_i, α_j} p_ip_j + m Σ_i {α_i, β} p_i + β²m²,

so `H² = p² + m²` for every `p` requires

    {α_i, α_j} = 2δ_ij,    {α_i, β} = 0,    β² = 1.

Numbers cannot anticommute, so these are matrices and `ψ` has several components. `H` is Hermitian, so each matrix is Hermitian with square 1 and eigenvalues `±1`. Each is also traceless: `Tr α_i = Tr(α_iββ) = −Tr(βα_iβ) = −Tr α_i`, by anticommuting and then using cyclicity. Equal numbers of `+1`s and `−1`s make the dimension even.

Could it be 2? The quantum mechanics book showed (its §8.2.2) that `{a·σ, b·σ} = 2(a·b)`. Every traceless Hermitian 2×2 matrix is some `c·σ`, so four mutually anticommuting ones would need four mutually perpendicular vectors in three dimensions. There is no room, and the smallest choice is 4×4.

**Example 12.7** (No 2×2 matrices will do). The program checks the anticommutator identity for random vectors, and then asks the question as linear algebra: what is the dimension of the space of matrices `M` with `{M, σ_i} = 0` for all three `σ_i`, and of 4×4 matrices with `{M, α_i} = 0`?

```text
--- Example 12.7: No 2x2 matrices will do
20 random pairs: max |{a.sigma, b.sigma} - 2(a.b) I| < 2e-15: True
2x2 matrices anticommuting with sigma_x, sigma_y, sigma_z: dimension 0
4x4 matrices anticommuting with alpha_x, alpha_y, alpha_z: dimension 2 (beta is one)
trace of alpha_i and beta: 0 0 0 0
```

In 2×2 only `M = 0` works. In 4×4 there is a two-dimensional family, spanned by `β` and `βγ⁵` (with the `γ⁵` defined below). All the matrices are traceless.

#### The Gamma Matrices and the Clifford Algebra

The *Dirac representation* puts Pauli matrices into blocks:

    β = [[I, 0], [0, −I]],    α_i = [[0, σ_i], [σ_i, 0]].

`{α_i, α_j}` is block-diagonal with entries `{σ_i, σ_j} = 2δ_ij`, and `β` flips the sign of the lower row, so `βα_i = −α_iβ`. Any other solution is related to this one by a unitary change of basis (Pauli's fundamental theorem), so nothing physical depends on the choice.

To show the relativistic symmetry, multiply `i∂_tψ = (−iα·∇ + βm)ψ` by `β` and define `γ⁰ = β`, `γ^i = βα_i`:

    (iγ^μ∂_μ − m)ψ = 0,    {γ^μ, γ^ν} = 2g^{μν}.

This rule, the *Clifford algebra*, packs the three conditions on `α` and `β` into one line. `γ⁰` is Hermitian and the `γ^i` anti-Hermitian, summarized as `γ^μ† = γ⁰γ^μγ⁰`. The course builds the matrices with `dirac_gammas`, in the Dirac representation, `γ^i = [[0, σ_i], [−σ_i, 0]]`, or the Weyl one:

```python
gi = [np.block([[z2, s], [-s, z2]]) for s in PAULI]
if representation == "dirac":
    g0 = np.block([[SIGMA_0, z2], [z2, -SIGMA_0]])
elif representation == "weyl":
    g0 = np.block([[z2, SIGMA_0], [SIGMA_0, z2]])
```

and `dirac_hamiltonian(p, m)` assembles `α·p + βm` from them.

**Example 12.8** (The Clifford algebra in two representations). The program forms all 16 anticommutators in each representation and prints `β` and `α_z` row by row:

```text
--- Example 12.8: The Clifford algebra in two representations
dirac: 16 anticommutators, max deviation 0.0e+00; gamma^0 Hermitian, gamma^i anti-Hermitian: True
weyl : 16 anticommutators, max deviation 0.0e+00; gamma^0 Hermitian, gamma^i anti-Hermitian: True
beta (Dirac):    rows +1 +0 +0 +0; +0 +1 +0 +0; +0 +0 -1 +0; +0 +0 +0 -1
alpha_z (Dirac): rows +0 +0 +1 +0; +0 +0 +0 -1; +1 +0 +0 +0; +0 -1 +0 +0
```

The entries are 0, ±1 and ±i, so the arithmetic is exact. `α_z` couples component 1 to 3 and 2 to 4 with the signs of `σ_z`. That pattern, upper spin-up to lower spin-up, makes the spin-up sector of a particle moving along `z` a 2×2 problem in [Sub chapter 12.4](#124-where-the-one-particle-picture-breaks).

#### Traces, γ⁵ and the Change of Representation

Calculations with the Dirac equation reduce to traces of gamma matrices, which follow from the Clifford algebra alone. A fifth matrix is useful,

    γ⁵ = iγ⁰γ¹γ²γ³.

In the *Weyl* (chiral) representation it is diagonal, and its eigenvalues `±1` split the spinor into two two-component *Weyl spinors* of opposite chirality, which decouple for a massless particle. The Dirac representation suits slow particles, where it separates large and small components. Changing representation is changing coordinates in the same room; the furniture, the algebra, stays put.

**Example 12.9** (Traces, γ⁵ and the change of representation). This is Exercise 1 of the course's theory companion: show `Tr(γ^μγ^ν) = 4g^{μν}`, `(γ⁵)² = 1`, `{γ⁵, γ^μ} = 0` and `Tr γ⁵ = 0`, and find the unitary from the Dirac to the Weyl representation.

By cyclicity `Tr(γ^μγ^ν) = ½Tr{γ^μ, γ^ν} = g^{μν}Tr I = 4g^{μν}`. For `(γ⁵)²`, sort the eight factors `γ⁰γ¹γ²γ³γ⁰γ¹γ²γ³` into pairs: the second `γ⁰` passes three gammas, the second `γ¹` two and the second `γ²` one, six swaps, so `(γ⁵)² = i²(γ⁰)²(γ¹)²(γ²)²(γ³)² = (−1)(1)(−1)³ = 1`. Each `γ^μ` anticommutes with three of the four factors of `γ⁵` and commutes with one, so `γ^μγ⁵ = −γ⁵γ^μ`. Finally `Tr γ⁵ = Tr(γ⁵γ⁰γ⁰) = −Tr(γ⁰γ⁵γ⁰) = −Tr γ⁵`, so `Tr γ⁵ = 0`. The map is

    U = (1/√2)[[I, −I], [I, I]],    γ_W^μ = Uγ_D^μU†.

The program checks each statement:

```text
--- Example 12.9: Traces, gamma5 and the change of representation
Tr(g^mu g^nu) diagonal: +4 -4 -4 -4 ; off-diagonal max 0
gamma5^2 = 1, {gamma5, gamma^mu} = 0, Tr gamma5 = 0: True
U = [[I, -I], [I, I]]/sqrt2 maps Dirac to Weyl for all four gammas: True
gamma5 (Dirac) = [[0, I], [I, 0]]: True ; gamma5 (Weyl) diagonal: -1 -1 +1 +1
```

In the Dirac representation `γ⁵` is off-diagonal and swaps large and small components; after the change of basis it is `diag(−1, −1, 1, 1)`. `U` carries `γ⁵` along, since it is built from the `γ^μ`.

#### Exercises

**Exercise 12.7.** Prove that `β` is traceless, using only the anticommutation relations.

<details><summary>Answer</summary>

`Tr β = Tr(βα₁α₁) = Tr(α₁βα₁)` by cyclicity, and `α₁β = −βα₁` gives `Tr(α₁βα₁) = −Tr(βα₁α₁) = −Tr β`. So `Tr β = 0`: the argument for `α_i` with the roles of the matrices exchanged.

</details>

**Exercise 12.8.** Derive `(iγ^μ∂_μ − m)ψ = 0` from `i∂_tψ = (α·p + βm)ψ`, and show `γ^μ† = γ⁰γ^μγ⁰`.

<details><summary>Answer</summary>

With `p = −i∇`, `i∂_tψ + iα·∇ψ − βmψ = 0`. Multiplying by `β` and using `β² = 1` gives `iγ⁰∂₀ψ + iγ^i∂_iψ − mψ = 0`. For the adjoint, `γ⁰γ⁰γ⁰ = γ⁰ = γ⁰†`; and `γ^i† = α_iβ = −βα_i = −γ^i`, while `γ⁰γ^iγ⁰ = ββα_iβ = α_iβ = −γ^i`. The program checks `βα_i = γ^i`.

</details>

**Exercise 12.9.** Show that `Tr(γ^μγ^νγ^ργ^σ) = 4(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ})`.

<details><summary>Answer</summary>

Move `γ^μ` to the right with `γ^μγ^ν = 2g^{μν} − γ^νγ^μ` three times:

    γ^μγ^νγ^ργ^σ = 2g^{μν}γ^ργ^σ − 2g^{μρ}γ^νγ^σ + 2g^{μσ}γ^νγ^ρ − γ^νγ^ργ^σγ^μ.

By cyclicity the last term has the same trace as the left side, so `2 Tr(γ^μγ^νγ^ργ^σ) = 8(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ})`. The program checks all 256 index combinations exactly.

</details>

### 12.2.2 Free Particles

For a free particle the equation is a 4×4 eigenvalue problem at each momentum.

#### The Spectrum ±√(p² + m²)

A plane wave `u e^{−i(Et − p·x)}` needs `H(p)u = Eu` with

    H(p) = [[m, σ·p], [σ·p, −m]].

By construction `H(p)² = (p² + m²)I`, so every eigenvalue is `±E_p = ±√(p² + m²)`, and `Tr H = 0` makes two of each: two bands separated by a gap `2m`, each doubly degenerate. The Dirac equation keeps the Klein–Gordon dispersion, and with it the negative energies; what it removes is the negative density.

**Example 12.10** (The free Dirac spectrum). The program diagonalizes `dirac_hamiltonian` for `p = 0.75 ẑ`, `m = 1`, then for 100 random momenta and masses (seeded), and checks `H² = E²` for `p = (0.3, −0.4, 1.2)`:

```text
--- Example 12.10: The free Dirac spectrum
p = (0, 0, 0.75), m = 1: eigenvalues -1.250000 -1.250000 +1.250000 +1.250000
100 random (p, m): max |eigenvalue - (-E, -E, +E, +E)| < 1e-12: True
H(p)^2 = (p^2 + m^2) I for p = (0.3, -0.4, 1.2): True
```

Every spectrum is `−E, −E, +E, +E` to `10⁻¹²`.

#### Large and Small Components

Write `u = (φ, χ)` in two-component blocks. The lower row of `Hu = Eu` gives `χ = σ·p φ/(E + m)`, so the positive-energy spinors are

    u₊ = (φ, σ·p φ/(E + m))

for any two-component `φ`. The lower block is smaller by `|p|/(E + m)`, the ratio in Example 12.2's `E − m = p²/(E + m)`. For a slow particle it is `p/2m = v/2`, so the lower components are a relativistic correction, the *small components*, and the upper ones the *large components*. For an ultrarelativistic particle the ratio tends to 1. A slow Dirac particle is a Pauli spinor with a faint shadow.

**Example 12.11** (Large and small components). The program diagonalizes the spin-up sector of `H` for `p` along `z` and prints the ratio of the third component to the first, against `p/(E + m)` and `v/2 = p/2E`:

```text
--- Example 12.11: Large and small components
  p/m     E/m        small/large  p/(E+m)     v/2 = p/2E
  0.0072974 1.0000266  0.0036486    0.0036486   0.0036486
  0.1     1.0049876  0.0498756    0.0498756   0.0497519
  0.75    1.2500000  0.3333333    0.3333333   0.3000000
  10      10.0498756 0.9049876    0.9049876   0.4975186
```

At the hydrogen speed `p = αm` the small component is `α/2 = 0.0036` of the large one, which is why the two-component Pauli equation of [Chapter 9](09-atomic-structure.md#91-the-fine-structure-of-hydrogen) describes the atom so well. At `p = 0.75m` the ratio is exactly `1/3`, at `p = 10m` it is 0.905, and the slow-particle estimate `v/2` is then off by almost a factor 2.

#### A Positive Density

Multiply the Dirac equation by `ψ†`, its adjoint by `ψ`, and add. Because `α` and `β` are Hermitian the mass terms cancel and

    ∂_t(ψ†ψ) + ∇·(ψ†αψ) = 0.

The density `ρ = ψ†ψ = Σ|ψ_a|²` is positive for every state, of either sign of energy, and the Klein–Gordon problem is gone. The current is `j = ψ†αψ`, so `α` plays the role of velocity; covariantly `j^μ = ψ̄γ^μψ` with the *Dirac adjoint* `ψ̄ = ψ†γ⁰`. Inside the positive band, with projector `P₊ = (1 + H/E)/2` (Exercise 12.11), a short calculation gives `P₊αP₊ = (p/E)P₊`: there `α` acts as the classical velocity `p/E`. In the negative band it acts as `−p/E`.

**Example 12.12** (A positive density and the velocity of free states). For `p = (0.3, −0.4, 1.2)` the program prints the density and mean velocity of the four normalized eigenvectors, and checks `P₊αP₊ = (p/E)P₊` as a matrix identity:

```text
--- Example 12.12: A positive density and the velocity of free states
E = -1.640122: rho = psi^dag psi = 1.000000, <alpha> = (-0.182913, +0.243884, -0.731653)
E = -1.640122: rho = psi^dag psi = 1.000000, <alpha> = (-0.182913, +0.243884, -0.731653)
E = +1.640122: rho = psi^dag psi = 1.000000, <alpha> = (+0.182913, -0.243884, +0.731653)
E = +1.640122: rho = psi^dag psi = 1.000000, <alpha> = (+0.182913, -0.243884, +0.731653)
p/E = (+0.182913, -0.243884, +0.731653);  max |P+ alpha_i P+ - (p_i/E) P+| = 5.6e-17
```

All four states have `ρ = 1`, including the negative-energy ones. Positive-energy states move at the group velocity `p/E`; negative-energy states move against their momentum, like the Klein–Gordon waves of Example 12.3. The identity says nothing about `α` *between* the bands, and those matrix elements produce the Zitterbewegung of Example 12.26.

#### Exercises

**Exercise 12.10.** Find the negative-energy spinor for momentum `p ẑ` in the spin-up sector and check that it is orthogonal to `u₊`.

<details><summary>Answer</summary>

The upper row of `Hv = −Ev` gives `φ = −σ·pχ/(E + m)`, so `v = (−σ·pχ/(E + m), χ)`, with the *lower* block large. For spin up, `u₊ = (1, 0, p/(E + m), 0)` and `v = (−p/(E + m), 0, 1, 0)`, with inner product `−p/(E + m) + p/(E + m) = 0`. For `p = 0.75`, `p/(E + m) = 1/3`; the program confirms `Hv = −Ev` and `u·v = 0`.

</details>

**Exercise 12.11.** Show that `P± = (1 ± H/E)/2` are complementary orthogonal projectors of rank 2.

<details><summary>Answer</summary>

`P±² = (1 ± 2H/E + H²/E²)/4 = P±` since `H² = E²`; `P₊P₋ = (1 − H²/E²)/4 = 0`; `P₊ + P₋ = 1`. The rank is `Tr P± = (4 ± Tr H/E)/2 = 2`. The program checks `P₊P₋ = 0` and `Tr P₊ = 2`.

</details>

### 12.2.3 Spin, Helicity and Total Angular Momentum

Each band is doubly degenerate, but not by spin along a fixed axis, which is not conserved.

#### Spin Alone Is Not Conserved

The spin operator is `S = Σ/2` with `Σ_i = diag(σ_i, σ_i)`. It commutes with `β` but not with `α·p`: from `[α_x, Σ_z] = −2iα_y` and `[α_y, Σ_z] = 2iα_x`,

    [H, Σ_z] = 2i(p_yα_x − p_xα_y),

which vanishes only for `p` along `z`. The *helicity* `Σ·p̂`, spin along the motion, does commute with `H`: in block form `α·p = [[0, σ·p], [σ·p, 0]]` and `Σ·p = diag(σ·p, σ·p)` obviously commute. Its eigenvalues `±1` label the two states of each band.

**Example 12.13** (Spin is not conserved, helicity is). This is Exercise 3 of the course's theory companion: diagonalize `H(p)` for `p = (0.3, −0.4, 1.2)`, `m = 1`, and find which spin operators commute with `H`. Here `p² = 1.69`, so `E = ±√2.69 = ±1.640122`, each twice. Since `(p_yα_x − p_xα_y)² = p_⊥²I` with `p_⊥² = 0.25`, the Frobenius norm of the commutator, `√Tr(C†C)`, is `2√(4p_⊥²) = 4|p_⊥| = 2`:

```text
--- Example 12.13: Spin is not conserved, helicity is
eigenvalues -1.640122 -1.640122 +1.640122 +1.640122 (sqrt 2.69 = 1.640122)
||[H, Sigma.p/|p|]|| = 2.3e-16;  ||[H, Sigma_z]|| = 2.000000 = 4|p_perp|
[H, Sigma_z] = 2i(p_y alpha_x - p_x alpha_y): True
helicity eigenvalues in the positive-energy pair: -1.000000 +1.000000
```

Within the positive pair, helicity takes the values `−1` and `+1`. Spin along a fixed axis is not a good quantum number for a moving Dirac particle; spin along its motion is.

#### Rotations and J = L + Σ/2

`L = x × p` does not commute with `H` either: `[H, L_z] = −i(p_yα_x − p_xα_y)` (Exercise 12.12), exactly minus half of `[H, Σ_z]`. So

    [H, J] = 0,    J = L + Σ/2.

Nobody put spin into the Dirac equation. First order in time forced four components, and rotational invariance then forced `Σ/2` into the generator of rotations. Equivalently, a rotation by `θ` about `z` turns the momentum and multiplies the spinor by `exp(−iθΣ_z/2)`:

    U(θ) H(p) U(θ)† = H(R_z(θ)p),    U(θ) = exp(−iθΣ_z/2).

**Example 12.14** (Rotations act on momentum and spinor together). The program checks the identity for `θ = 0.7` and `p = (0.3, −0.4, 1.2)`, and evaluates `U` at `2π` and `4π`:

```text
--- Example 12.14: Rotations act on momentum and spinor together
theta = 0.7: max |U H(p) U^dag - H(R p)| = 7.9e-17
U(2 pi) = -1: True;  U(4 pi) = +1: True
```

A rotation by `2π` multiplies every Dirac spinor by `−1`, the sign the quantum mechanics book met for Pauli spinors (its §8.4.3), and the reason time reversal squares to `−1` on spin ½ ([§2.3.2](02-time-reversal.md#232-time-reversal-with-spin)): the film must run backwards twice before a spinor returns to itself. In hydrogen, `J` and parity label the Dirac levels by `j` and by whether the large components have `l = j − ½` or `l = j + ½`, coupled with the Clebsch–Gordan coefficients of [§3.2.2](03-clebsch-gordan.md#322-racahs-closed-form).

#### Exercises

**Exercise 12.12.** Derive `[H, L_z] = −i(p_yα_x − p_xα_y)` and hence `[H, L_z + Σ_z/2] = 0`.

<details><summary>Answer</summary>

The matrices commute with `L_z = xp_y − yp_x`, so `[H, L_z] = α_x[p_x, L_z] + α_y[p_y, L_z]`. With `[p_x, x] = [p_y, y] = −i`, `[p_x, L_z] = −ip_y` and `[p_y, L_z] = ip_x`, so `[H, L_z] = −i(p_yα_x − p_xα_y)`. Adding `[H, Σ_z/2] = i(p_yα_x − p_xα_y)` gives zero.

</details>

**Exercise 12.13.** Show that for `p` along `z`, `Σ_z` commutes with `H`. Why does this not contradict Example 12.13?

<details><summary>Answer</summary>

With `p_x = p_y = 0` the commutator vanishes; the program finds `‖[H, Σ_z]‖ = 0` for `p = (0, 0, 1.3)`. Along the momentum, `Σ_z` *is* the helicity. Example 12.13 concerns spin along a fixed axis that is not the direction of motion; the commutator is proportional to the momentum component `p_⊥` perpendicular to that axis. For `p` along `z`, as in [Sub chapter 12.4](#124-where-the-one-particle-picture-breaks), spin-up stays spin-up and the problem splits into two 2×2 blocks.

</details>

## 12.3 The Non-Relativistic Limit: g = 2 and Hydrogen

The Dirac equation reproduces the Pauli equation of slow electrons and, exactly, the hydrogen fine structure.

### 12.3.1 The Pauli Equation and g = 2

The quantum mechanics book (its §8.4.1) took the electron's `g` from experiment, writing the spin term as `−μ·B` with `μ = γS` ([§3.3.3](03-clebsch-gordan.md#333-the-projection-theorem-and-the-landé-factor) compares the sign conventions). With the charge `q` explicit the term is `−g(q/2m)S·B` with `g ≈ 2`. Here `g = 2` comes out.

#### Eliminating the Small Component

Couple the Dirac equation to the potential `A^μ = (A⁰, A)` by minimal substitution, `p → π = p − qA` and `i∂_t → i∂_t − qA⁰`, and remove the rest energy with `ψ = e^{−imt}(φ, χ)`:

    i∂_tφ = σ·π χ + qA⁰ φ,
    (2m + i∂_t − qA⁰) χ = σ·π φ.

For a slow electron in a weak potential, `i∂_t` and `qA⁰` acting on `χ` are small compared with `2m`, so `χ ≈ σ·πφ/2m`, the small component again, and

    i∂_tφ = [(σ·π)²/2m + qA⁰] φ.

The magnetic moment hides in `(σ·π)²`. The identity `(σ·a)(σ·b) = a·b + iσ·(a × b)` of the quantum mechanics book's §8.2.2 needs commuting components, and the components of `π` do not commute: `[π_x, π_y] = −q([p_x, A_y] + [A_x, p_y]) = iq(∂_xA_y − ∂_yA_x) = iqB_z`, so `π × π = iqB`. Keeping the order of factors,

    (σ·π)² = π² + iσ·(π × π) = π² − qσ·B,

and the result is the Pauli Hamiltonian

    H = π²/2m + qA⁰ − (q/2m)σ·B = π²/2m + qA⁰ − g(q/2m)S·B,    g = 2.

The orbital moment inside `π²/2m` is `(q/2m)L`, with `g_l = 1`, as for a classical spinning ball; the spin carries twice that per unit of angular momentum. In the Pauli equation the 2 was a fit to the anomalous Zeeman effect; in the Dirac equation it is a prediction whose only input is minimal coupling. (An extra "Pauli term" added by hand describes the proton's `g_p = 5.586`.)

**Example 12.15** (`(σ·π)² = π² − qσ·B` on a Fock space). In a uniform field `B ẑ`, `[π_x, π_y] = iqB` is the commutator of a position and a momentum scaled by `qB`. The course writes `π_x = √(qB/2)(a + a†)`, `π_y = i√(qB/2)(a† − a)` with ladder operators on 40 Fock levels. The program checks the commutator and the identity away from the top of the truncated space:

```text
--- Example 12.15: (sigma.pi)^2 = pi^2 - q sigma.B on a Fock space
[pi_x, pi_y] = i qB on the lowest 39 Fock states: True
max |(sigma.pi)^2 - (pi^2 - qB sigma_z)| away from the truncation edge: 1.8e-15
lowest eigenvalues of pi^2/qB: 1.000000 3.000000 5.000000 7.000000 = 2 n_L + 1
```

`π_x² + π_y² = qB(2a†a + 1)` is the Landau ladder `qB(2n_L + 1)`, whose rungs, divided by `2m`, are spaced by `ω_c = qB/m`. The spin term `−qBσ_z` moves spin-up (along `qB`) down and spin-down up by `qB`, together exactly one rung.

#### Landau Levels and the Pairing That Is g = 2

The uniform field is solvable exactly. With `p_z = 0`, `H = α_xπ_x + α_yπ_y + βm`, and since the `α`s anticommute with `β`,

    H² = (α·π)² + m² = (σ·π)² + m² = qB(2n_L + 1) − qBσ + m²

on each block, with `σ = ±1` the spin along `qB`. The positive levels are

    E_n = √(m² + 2n|qB|),    n = n_L + ½ − σ/2.

Spin-up in `n_L` has `n = n_L`, spin-down has `n = n_L + 1`, so spin-down in `n_L` is degenerate with spin-up in `n_L + 1`, and only the lowest level is single. Picture two identical staircases, one per spin, offset by exactly one step so that their treads line up. The offset is the spin splitting `g(q/2m)B`, the step is the cyclotron spacing `qB/m`, and they are equal because `g = 2`.

The course's `dirac_landau_levels(m, qb, n_fock)` diagonalizes `α_xπ_x + α_yπ_y + βm` on the truncated Fock space and drops eigenvectors with most of their weight on the top Fock level, where the truncation produces artefacts (Exercise 12.14).

**Example 12.16** (Dirac Landau levels and g = 2). This is worked example (c) of the course's theory companion. For `m = 1`, `qB = 0.1` the program prints the lowest seven positive levels against `√(1 + 0.2n)`:

```text
--- Example 12.16: Dirac Landau levels and g = 2
lowest positive levels: 1.00000000 1.09544512 1.09544512 1.18321596 1.18321596 1.26491106 1.26491106
sqrt(1 + 0.2 n), n = 0, 1, 1, 2, 2, 3, 3: 1.00000000 1.09544512 1.09544512 1.18321596 1.18321596 1.26491106 1.26491106
E_1 - m = 0.09544512; non-relativistic n qB/m = 0.1
```

A 320×320 diagonalization that knows nothing of Landau levels or spin gives `√(1 + 0.2n)` with `n = 0` once and every other `n` twice, to `10⁻¹⁰`. That pairing is the statement `g = 2`. For `qB ≪ m²`, `E_n − m = nqB/m − (nqB)²/2m³ + …`: the Pauli ladder `(n_L + ½)ω_c − σω_c/2`, then the `−p⁴/8m³` of Example 12.2 on the cyclotron orbit, which is why `E_1 − m = 0.0954` falls short of `0.1`. In the real electron `g = 2(1 + a_e)` with `a_e ≈ 0.00116` (Example 12.29), so each pair splits by `a_e ω_c`; Penning-trap experiments measure the anomaly from exactly this splitting in a single trapped electron.

#### Exercises

**Exercise 12.14.** Run `dirac_landau_levels(1.0, 0.1, n_fock=20)`. How many levels survive the truncation, and are they still paired?

<details><summary>Answer</summary>

38 levels survive, each equal to `√(1 + 0.2n)` to `10⁻⁹`, with multiplicity 1 for `n = 0`, 2 for `n = 1, …, 18` and 1 for `n = 19`. Each exact eigenvector lives on two adjacent Fock levels: upper-spin-up `|n⟩` with lower-spin-down `|n − 1⟩`, or upper-spin-down `|n − 1⟩` with lower-spin-up `|n⟩`. For `n = 19` both are exact, but the first has 73% of its weight on the top level and is dropped by the module's rule. The real artefact is built on upper-spin-down `|19⟩`, whose partner `|20⟩` is missing. It sits at `E = m` and, if kept, would counterfeit a second `n = 0` level and hide the signature of `g = 2`.

</details>

**Exercise 12.15.** For an electron in `B = 1 T`, compare the cyclotron energy `ħeB/m` with `2μ_B B` and `mc²`. At what field is the relativistic correction to the `n = 1` level 1% of its Newtonian value?

<details><summary>Answer</summary>

`ħeB/m = 1.157676 × 10⁻⁴ eV = 2μ_B B`, since `μ_B = eħ/2m`: a spin flip costs exactly one cyclotron quantum. The ratio to `mc²` is `2.266 × 10⁻¹⁰ = B/B_c`, with `B_c = m²c²/eħ = 4.414 × 10⁹ T` (Example 12.28). The relative correction `nqB/2m² = n(B/B_c)/2` reaches 1% for `n = 1` at `B = 0.02B_c = 8.8 × 10⁷ T`, far beyond the laboratory; only magnetars come near `B_c`.

</details>

### 12.3.2 Hydrogen from the Dirac Equation

Darwin (1928) and Gordon (1928) solved the Dirac–Coulomb problem within months of Dirac's paper.

#### The Exact Dirac–Coulomb Levels

With `V = −Zα/r`, the conserved `J` and parity let the spinor be written as radial functions times two-component spherical spinors, built from `Y_lm` and spin ½ with the Clebsch–Gordan coefficients of [§3.2.2](03-clebsch-gordan.md#322-racahs-closed-form); large and small components carry `l = j ∓ ½` and `l = j ± ½`. Near the origin the coupled first-order radial equations give `r^{γ−1}` with `γ = √((j + ½)² − Z²α²)`, the analogue of the `λ` of [§12.1.3](#1213-spin-0-hydrogen), and the bound-state condition gives

    E_nj = mc² [1 + (Zα/(n − δ_j))²]^{−1/2},    δ_j = j + ½ − √((j + ½)² − Z²α²).

The levels depend on `n` and `j` only. `δ_j` is a *quantum defect*, as for a valence electron that penetrates a core; here what the electron penetrates is the region near the nucleus where its speed approaches `c`. Sommerfeld had found the same formula in 1916 from the old quantum theory, a famous lucky accident.

The course's `dirac_hydrogen_energy(n, j, Z, binding=True)` returns `1 − E/mc²` with the same `log1p`/`expm1` care as the Klein–Gordon function; the differences below are `10⁻¹⁴` of `mc²`, at the rounding level of `E` itself.

**Example 12.17** (The exact 1s level of hydrogen). This is Exercise 4 of the course's theory companion. For 1s, `n − δ_j = √(1 − α²)`, the bracket is `1/(1 − α²)`, and `E_1s = mc²√(1 − α²)`. The binding `mc²(1 − √(1 − α²)) = α²mc²/2 + α⁴mc²/8 + α⁶mc²/16 + …` is `Ry` plus a correction:

```text
--- Example 12.17: The exact 1s level of hydrogen
E_1s/mc^2 = 0.9999733740 = sqrt(1 - alpha^2) = 0.9999733740
binding mc^2 (1 - sqrt(1 - alpha^2)) = 13.6058743 eV;  Ry = 13.6056931 eV
binding - Ry = 181.14 micro-eV;  alpha^4 mc^2/8 + alpha^6 mc^2/16 = 181.14 micro-eV
alpha^2 Ry/4 = 181.13 micro-eV (the fine-structure formula, n = 1, j = 1/2)
```

The exact binding, 13.605874 eV, exceeds `Ry` by 181.14 μeV, which is `α²Ry/4`, the fine-structure formula with `n = 1`, `j = ½`, plus an `α⁶` term too small to see here.

#### Expanding in Zα: Chapter 9 Recovered

To order `(Zα)⁴` (Exercise 12.17),

    E_nj = mc² − (Z²Ry/n²) [1 + (Z²α²/n²)(n/(j + ½) − ¾)] + O((Zα)⁶ mc²):

rest energy, Bohr levels, and exactly the fine-structure formula of [§9.1.3](09-atomic-structure.md#913-spinorbit-coupling-and-the-j-only-formula). [Chapter 9](09-atomic-structure.md)'s three perturbations are one term of a Taylor series.

**Example 12.18** (Dirac levels against the fine-structure formula). This is worked example (b) of the course's theory companion. The program compares the three `n ≤ 2` levels with the `α⁴` formula, finds the `α⁶` coefficient for 1s, and computes the `2p` interval:

```text
--- Example 12.18: Dirac levels against the fine-structure formula
H 1s1/2        : binding 13.6058743 eV, Dirac - formula = -4.8229 neV
H 2s1/2 = 2p1/2: binding 3.4014799 eV, Dirac - formula = -1.5825 neV
H 2p3/2        : binding 3.4014346 eV, Dirac - formula = -0.0754 neV
1s: (Dirac - formula)/(Z alpha)^6 = -0.062502 (Z = 1), -0.062709 (Z = 10)
2p3/2 - 2p1/2 (Dirac): 10.94965 GHz;  alpha^4 mc^2/32 = 10.94928 GHz
```

The formula is good to nano-electronvolts. For 1s the difference over `(Zα)⁶` tends to `−1/16`, the next term of `√(1 − x²) = 1 − x²/2 − x⁴/8 − x⁶/16 − …`. The `2p₃/₂–2p₁/₂` interval is 10.94965 GHz exactly, 10.94928 GHz to leading order; the measured value, about 10.97 GHz, is larger mainly because of the anomalous moment of Example 12.29. `2s₁/₂` and `2p₁/₂` are degenerate to the last digit.

#### Three Corrections from One Equation

Eliminating the small component to one more order in `v/c` (systematically, the Foldy–Wouthuysen transformation in Bjorken and Drell (1964)) gives, for an electrostatic `V(r)`,

    H = m + p²/2m + V − p⁴/8m³ + (1/2m²)(1/r)(dV/dr) L·S + (1/8m²)∇²V.

These are the three corrections of [§9.1.2](09-atomic-structure.md#912-the-relativistic-kinetic-energy-and-the-darwin-term) and [§9.1.3](09-atomic-structure.md#913-spinorbit-coupling-and-the-j-only-formula). The spin–orbit coefficient is half the naive rest-frame estimate, because that frame rotates (Thomas precession), and the Dirac equation knows the ½ without being told. The Darwin term, `(πZα/2m²)δ³(r)` for the Coulomb potential and so felt only by `s` states, is what remains of the electron's trembling over a Compton wavelength ([§12.4.2](#1242-zitterbewegung)): an electron smeared over a region of size `ħ/mc` samples the potential averaged over it, which differs from its central value by a term in `∇²V`.

**Example 12.19** (Three corrections from one equation). The [Chapter 9](09-atomic-structure.md) function `fine_structure_terms(n, l, j)` returns the three first-order shifts in eV. The program adds them and compares with the exact Dirac level minus Bohr:

```text
--- Example 12.19: Three corrections from one equation
level    relativistic  spin-orbit  Darwin    sum (micro-eV)  Dirac - Bohr (micro-eV)
2s1/2   -147.1684      0.0000   90.5652    -56.6032        -56.6048
2p1/2    -26.4148    -30.1884    0.0000    -56.6032        -56.6048
2p3/2    -26.4148     15.0942    0.0000    -11.3206        -11.3207
```

For `2s₁/₂` the shift is kinetic plus Darwin; for `2p₁/₂` kinetic plus spin–orbit. Different pieces, the same sum, `−(5/128)α⁴mc²`, which agrees with the exact shift to 1.6 neV, order `α⁶mc²`. What [Chapter 9](09-atomic-structure.md#913-spinorbit-coupling-and-the-j-only-formula) traced to the Dirac equation is, more precisely, a symmetry: the Dirac–Coulomb Hamiltonian commutes with a relativistic relative of the Runge–Lenz vector behind hydrogen's `l`-degeneracy (the quantum mechanics book's §10.2.3), which links the two `j = ½` states of opposite parity. Nature breaks the degeneracy by the Lamb shift ([§9.4.2](09-atomic-structure.md#942-the-lamb-shift)), measured by Lamb and Retherford (1947), today 1057.8 MHz, which comes from the quantized radiation field that no one-particle equation contains.

#### Exercises

**Exercise 12.16.** Compute the `n = 2` interval `2p₃/₂ − 2s₁/₂` of hydrogen and compare it with the Lamb shift of 1057.8 MHz.

<details><summary>Answer</summary>

The exact Dirac interval is 45.284 μeV, or 10.94965 GHz, `α⁴mc²/32` to leading order. The Lamb shift is 4.3747 μeV, 9.7% of it: small against the fine structure, but enormous against the nano-eV accuracy of the Dirac formula's own expansion. The limit of the Dirac equation is physics, not mathematics.

</details>

**Exercise 12.17.** Expand `E_nj` to order `(Zα)⁴` and check numerically for `n = 3`.

<details><summary>Answer</summary>

With `x = Zα`, `δ_j = x²/(2j + 1) + O(x⁴)`, so `(n − δ_j)^{−2} = n^{−2}(1 + 2x²/(n(2j + 1)))`. With `y = x²/(n − δ_j)²` and `(1 + y)^{−1/2} = 1 − y/2 + 3y²/8`,

    E/m = 1 − x²/2n² − x⁴/(n³(2j + 1)) + 3x⁴/8n⁴ = 1 − (x²/2n²)[1 + (x²/n²)(n/(j + ½) − ¾)],

the calculation of Exercise 12.6 with `l → j`. For `n = 3` the program finds `|Dirac − formula| ≤ 0.007α⁶mc²`.

</details>

### 12.3.3 Heavy Ions and the Collapse at Zα = 1

For heavy hydrogen-like ions, made by stripping all electrons but one, `Zα` is not small.

#### Hydrogen-like Uranium

**Example 12.20** (Hydrogen-like uranium in three approximations). This is Exercise 5 of the course's theory companion. The program computes the 1s binding of `U⁹¹⁺` from Bohr, `Z²Ry`, from the `α⁴` formula, and from the exact `mc²(1 − √(1 − (Zα)²))`:

```text
--- Example 12.20: Hydrogen-like uranium in three approximations
Z alpha = 0.6714
Bohr Z^2 Ry = 115.159 keV;  alpha^4 formula = 128.135 keV;  Dirac = 132.280 keV
```

The `α⁴` formula adds 13 keV to Bohr's 115 keV, and the exact level another 4 keV: at `Zα = 0.67` successive terms of `1 − √(1 − x²) = x²/2 + x⁴/8 + x⁶/16 + …` shrink by factors growing from `x²/4 ≈ 0.11` towards `x² ≈ 0.45`, too slowly for the first correction to suffice. The measured binding differs from the Dirac value by less than one percent (finite nuclear size and QED), so the Dirac equation, not the `α⁴` formula, is the right starting point.

#### Where the Level Disappears

For `Zα > j + ½` the square root in `δ_j` is imaginary and there is no real energy. For 1s this happens at `Z = 1/α = 137.036`, and on the way `E_1s = mc²√(1 − Z²α²)` falls from `mc²` to zero: the binding approaches the whole rest energy. The physics is a fall to the centre. Classically, a relativistic orbit with angular momentum below `Zα` (in units of `ħ`) spirals into the nucleus, since the speed cannot exceed `c`. The 1s state has effective angular momentum `j + ½ = 1`; for `Zα > 1`, `γ` turns complex and the wave function oscillates infinitely often as `r → 0`, with nothing left to fix the energy.

**Example 12.21** (Where the 1s level disappears). The program evaluates the 1s level for `Z = 1, …, 140` for Dirac and for Klein–Gordon:

```text
--- Example 12.21: Where the 1s level disappears
Dirac 1s exists up to Z = 137: E/mc^2 = 0.022920 (1/alpha = 137.036)
Klein-Gordon 1s exists up to Z = 68: E/mc^2 = 0.749243 (1/2alpha = 68.518)
Z = 138: Dirac E/mc^2 = nan
```

The Dirac level lasts to `Z = 137`, at `E = 0.0229mc²`; the Klein–Gordon level ends at `Z = 68`, still at `0.749mc²`. Spin ½ doubles the critical charge. Real nuclei are not points: with a finite radius the potential is regular, the level continues past `Zα = 1`, and calculations find it reaching the bottom of the gap, `E = −mc²`, near `Z ≈ 170`. There a bound state meets the negative-energy continuum and the one-particle theory gives up: field theory predicts that an empty 1s level of such a supercritical nucleus fills spontaneously by creating an electron–positron pair.

#### Exercises

**Exercise 12.18.** For `Z = 137`, compute the 1s binding energy in MeV and compare it with the Bohr value.

<details><summary>Answer</summary>

`E/mc² = √(1 − (137α)²) = 0.022920`, a binding of `0.9771mc² = 0.4993 MeV`. Bohr gives `137²Ry = 0.2554 MeV`, about half, and notices nothing special as `Zα → 1`.

</details>

**Exercise 12.19.** Compute the `n = 2` levels of `U⁹¹⁺` and the charge at which `2p₃/₂` ceases to exist.

<details><summary>Answer</summary>

`2s₁/₂` and `2p₁/₂` are bound by 34.215 keV and `2p₃/₂` by 29.650 keV, against Bohr's `Z²Ry/4 = 28.790 keV`. The `j = ½` levels are pulled down more because one of their components is an `s` wave that reaches the nucleus. `2p₃/₂` has `j + ½ = 2` and survives to `Zα = 2`, `Z = 274` (`2/α = 274.07`).

</details>

## 12.4 Where the One-Particle Picture Breaks

The Dirac equation fixed the density but kept the negative energies, which for slow electrons only show up as small corrections such as the Darwin term. This sub chapter finds three places where they cannot be ignored.

### 12.4.1 The Klein Paradox

The quantum mechanics book (its §6.2.1 and §6.2.2) found partial reflection above a potential step and total reflection below it. Klein (1929) redid the calculation with the Dirac equation and found something new for a step higher than `E + m`.

#### Matching Spinors at a Step

A spin-up electron of energy `E` moves along `z` towards `V(z) = V₀θ(z)`. By Exercise 12.13 the spin stays up, and only components 1 and 3 are involved. On the left, with `k = √(E² − m²)`, the incident and reflected spinors are `(1, 0, ±k/(E + m), 0)`. On the right the kinetic energy is `E − V₀`, the momentum `q` obeys `q² = (E − V₀)² − m²`, and the spinor is `(1, 0, q/(E − V₀ + m), 0)`.

The Dirac equation is first order in `z`, so at a finite step `ψ` is continuous but its derivative is not: one condition per component instead of Schrödinger's "`ψ` and `ψ′`". With reflected amplitude `b` and transmitted amplitude `c`,

    1 + b = c,    (k/(E + m))(1 − b) = c q/(E − V₀ + m).

With `r = (q/k)(E + m)/(E − V₀ + m)` these give `c = 2/(1 + r)` and `b = (1 − r)/(1 + r)`. The current `ψ†α_zψ` of a spinor `(1, 0, a, 0)` is `2 Re a`, so

    R = ((1 − r)/(1 + r))²,    T = 4r/(1 + r)²,    R + T = 1.

This is the Schrödinger step `R = ((k − q)/(k + q))²` with `q/k` replaced by `r`; the extra factor comes from the small components. The sign of `q²` gives three regimes. For `V₀ < E − m` the wave propagates on the right. For `E − m < V₀ < E + m` the energy lies in the right-hand gap, the wave is evanescent and `R = 1`. For `V₀ > E + m`, `q` is real again with `E − V₀ < −m`: the energy lies in the right-hand *negative-energy continuum*. This is the *Klein zone*.

The course's `dirac_step_coefficients(energy, v0, m, branch)` instead takes the spinors as eigenvectors of the 4×4 Hamiltonian on each side and solves the matching numerically, so the closed form is an independent check.

**Example 12.22** (Matching spinors at a low step). This is Exercise 6 of the course's theory companion. With `m = 1`, `E = 2`, `k = √3`. For `V₀ = 0.5`, `q = √1.25` and `r = (q/k)(3/2.5)`; for `V₀ = 2`, `(E − V₀)² < m²`. The program computes both and compares a Schrödinger step of the same kinetic energy and height:

```text
--- Example 12.22: Matching spinors at a low step
E = 2, m = 1, V0 = 0.5: R = 0.016133, T = 0.983867
E = 2, m = 1, V0 = 2.0: R = 1.000000, T = 0.000000
closed form at V0 = 0.5: r = (q/k)(E + m)/(E - V0 + m) = 0.774597, R = 0.016133
Schrodinger step with the same kinetic energy 1 and V0 = 0.5: R = 0.029437
q/k = 0.645497 (Newtonian 0.707107), (E + m)/(E - V0 + m) = 1.2
```

Below the gap the Dirac particle reflects less, 1.6% against 2.9%. Its momentum ratio alone, `q/k = 0.645`, is further from 1 than the Newtonian `0.707`, but the spinor factor `1.2` brings `r` to `0.775`: the small components soften the step. At `V₀ = 2` the reflection is total.

#### The Klein Zone

In the Klein zone the sign of `q` is not obvious. A phase moving right means `q > 0`. But in the negative-energy continuum the group velocity `d(E − V₀)/dq = −q/√(q² + m²)` is opposite to `q`, as for the negative-energy waves of Example 12.3, so a packet leaving the step has `q < 0`. Since `E − V₀ + m < 0`, the two choices give opposite signs of `r`:

- *phase-velocity choice*, `q > 0`: `r < 0`, so `R > 1` and `T < 0`;
- *group-velocity choice*, `q < 0`: `r > 0`, so `0 < R < 1` and `T > 0`.

Both satisfy `R + T = 1`, which only says that current is conserved.

**Example 12.23** (The Klein zone). This is worked example (d) of the course's theory companion: `m = 1`, `E = 2`, `V₀ = 5`, where `|q| = √8` and `(E + m)/(E − V₀ + m) = −3/2`, so `|r| = √(8/3) × 1.5 = √6`:

```text
--- Example 12.23: The Klein zone
group velocity choice: r = +2.4495, R = 0.176571, T = 0.823429, R + T = 1.000000
phase velocity choice: r = -2.4495, R = 5.663429, T = -4.663429, R + T = 1.000000
```

With the group-velocity choice a step two and a half times the total energy passes 82% of the current; with the phase-velocity choice it reflects 566% and the transmitted current flows towards the step. A Schrödinger wall has become a doorway, or an amplifier.

#### A Step Too High to Stop Anything

As `V₀ → ∞`, `|q| ≈ V₀ ≈ −(E − V₀ + m)`, so `r → (E + m)/k = √((E + m)/(E − m))`, independent of `V₀`: the transmission tends to a constant.

**Example 12.24** (Scanning the step height). The program scans `V₀` across the three regimes for `E = 2`, `m = 1`, with the group-velocity choice:

```text
--- Example 12.24: Scanning the step height
   V0      regime         R (group)   T (group)
  0.5     propagating    0.016133    0.983867
  0.99    propagating    0.611934    0.388066
  2       gap            1.000000    0.000000
  3.01    Klein zone     0.849606    0.150394
  4       Klein zone     0.250000    0.750000
  5       Klein zone     0.176571    0.823429
  10      Klein zone     0.105773    0.894227
  10000   Klein zone     0.071822    0.928178
V0 -> infinity: r -> (E + m)/k = sqrt 3, T -> 4 sqrt3/(1 + sqrt3)^2 = 0.928203; at V0 = 1e6: T = 0.928203
```

Below `V₀ = 1` reflection grows with the step, as in the quantum mechanics book; in the gap the step is a perfect mirror; past `V₀ = 3` it becomes transparent again, more and more so, with `T → 4√3/(1 + √3)² = 0.928`.

The resolution uses Dirac's picture of the negative-energy states as all filled, the *Dirac sea* of [§12.4.3](#1243-from-wave-equation-to-field). A step higher than `2m` lifts the sea on the right until its top, `V₀ − m`, rises above the bottom of the positive continuum on the left, `+m`. Filled states on the right then face empty states on the left at the same energy, electrons leave the sea, and their holes are positrons. The step creates pairs, and the "transmitted" current is the flow of that process, which a one-particle calculation can only mimic.

#### Exercises

**Exercise 12.20.** Show that for `E − m ≪ m` and `V₀ ≪ m` the Dirac `R` reduces to the Schrödinger one. Check it for `E − m = 0.001`, `V₀ = 0.0005`.

<details><summary>Answer</summary>

Then `(E + m)/(E − V₀ + m) → 1`, so `r → q/k`, with `k² ≈ 2m(E − m)` and `q² ≈ 2m(E − V₀ − m)`, the Newtonian momenta; `R` becomes `((k − q)/(k + q))²`. The program gives 0.029416 (Dirac) against 0.029437 (Schrödinger), a relative difference of `7 × 10⁻⁴`, of order `(E − m)/m`.

</details>

**Exercise 12.21.** For `m = 1` and `E = 1.2`, where do the three regimes begin? Find `R` and `T` at `V₀ = 5` with the group-velocity choice.

<details><summary>Answer</summary>

Propagating for `V₀ < 0.2`, evanescent for `0.2 < V₀ < 2.2`, Klein zone beyond `2.2`. At `V₀ = 5`, `k = √0.44`, `|q| = √(3.8² − 1) = √13.44` and `(E + m)/(E − V₀ + m) = −2.2/2.8`; with `q < 0`, `r = (√13.44/√0.44)(2.2/2.8) = 4.342481`, so `R = 0.391428` and `T = 0.608572`. The slower particle is transmitted less than the one of Example 12.23.

</details>

### 12.4.2 Zitterbewegung

The current is `ψ†αψ`, so `α` is the velocity operator. Following it leads to a trembling motion that Schrödinger named *Zitterbewegung*.

#### A Velocity Whose Eigenvalues Are ±c

The Heisenberg equation gives `dx/dt = i[H, x] = α`, since `H` is linear in `p`; in momentum space, where `x = i∂/∂p`, this reads `∂H/∂p = α`. Each `α_i` has eigenvalues `±1`, so a measurement of a velocity component gives `±c`, and the components do not commute. This is less absurd than it sounds: measuring velocity sharply means measuring position at two close times, and localizing an electron below its Compton wavelength brings in negative-energy components. In a state built from positive energies alone, `α` acts as `p/E` ([§12.2.2](#1222-free-particles)).

Think of a sailing boat tacking into the wind: at every instant it moves at full speed on one of two diagonal headings, and its progress is the slower average of the zigzag. The Dirac electron's instantaneous velocity is `±c`, its average the group velocity, and the zigzag is interference between its positive- and negative-energy parts.

**Example 12.25** (A velocity whose eigenvalues are ±c). The program finds the eigenvalues of `α_z`, checks `∂H/∂p_z = α_z` by a finite difference, and splits the spinor `(1, 0, 0, 0)` at `p = 0.75 ẑ`, `m = 1` with the projectors `P±`:

```text
--- Example 12.25: A velocity whose eigenvalues are +-c
eigenvalues of alpha_z: -1 -1 +1 +1
dH/dp_z = i[H, z] = alpha_z: True
psi = (1, 0, 0, 0) at p = 0.75: weight on E > 0: 0.900000 = (1 + m/E)/2, on E < 0: 0.100000
mean velocity 0.9(p/E) + 0.1(-p/E) = 0.480000 = mp/E^2 = 0.480000;  p/E = 0.600000
```

Once it moves, the spinor `(1, 0, 0, 0)` is 90% positive and 10% negative energy, with weights `(1 ± m/E)/2`. Its mean velocity is the weighted average of `±p/E`, namely `mp/E² = 0.48`, not the group velocity 0.6: the negative-energy admixture drifts backwards.

#### The Trembling Motion

In the spin-up sector `β` acts as `σ_z` and `α_z` as `σ_x`, so `H = pσ_x + mσ_z`: a spin ½ in a "field" `(p, 0, m)`. The state `(1, 0)` is a Bloch vector along `z` that precesses about `n̂ = (p, 0, m)/E` at angular frequency `2E`, as a qubit does on the Bloch sphere of [§11.1.1](11-quantum-information.md#1111-qubits-and-registers) and a spin in a magnetic field in the quantum mechanics book (its §8.4.1). The velocity `⟨α_z⟩ = ⟨σ_x⟩` is the `x` component of the precessing vector: a constant part `(n̂·ẑ)n̂_x = mp/E²` and a rotating part `−(mp/E²) cos 2Et`. So

    ⟨v_z⟩(t) = (mp/E²)(1 − cos 2Et),    ⟨z⟩(t) = (mp/E²)(t − sin(2Et)/2E):

a drift at `mp/E²` with a tremble of amplitude `mp/2E³` at frequency `2E`. The course's `zitterbewegung_velocity(p, m, times)` ignores the two-level picture and evolves the four-component spinor with the core's exact propagator:

```python
h = dirac_hamiltonian([0, 0, p], m)
psi0 = np.array([1, 0, 0, 0], dtype=complex)
return np.array([np.real(expectation(az, evolve(h, psi0, t))) for t in np.atleast_1d(times)])
```

**Example 12.26** (Zitterbewegung of the spinor (1, 0, 0, 0)). This is Exercise 7 of the course's theory companion. The amplitude `mp/2E³` is largest where `E² = 3p²`, at `p = m/√2`, where `E = √(3/2) m` and the amplitude is `1/(3√3) = 0.192450` in units of `1/m`. The program checks the evolution against the closed form, scans the amplitude, and integrates the velocity:

```text
--- Example 12.26: Zitterbewegung of the spinor (1, 0, 0, 0)
p = m/sqrt2, E = 1.224745: max |<v_z>(t) - (mp/E^2)(1 - cos 2Et)| over 101 times < 1e-12: True
velocity oscillates between 0 and 2mp/E^2 = 0.942809 about mp/E^2 = 0.471405, at angular frequency 2E = 2.449490
position amplitude mp/2E^3: largest 0.192450 at p = 0.707 (m/sqrt2 = 0.707, 1/(3 sqrt3) = 0.192450)
<z>(t) from the integrated velocity vs (mp/E^2)(t - sin 2Et/2E): max difference 9.6e-08
```

The velocity swings between 0 and `0.943c` about `0.471c` at `2E = 2.449m`, and the integrated velocity reproduces `⟨z⟩` to `10⁻⁷`, the trapezoidal error. No positive-energy state trembles (Exercise 12.23).

#### Electron Scales

In ordinary units the frequency is `2mc²/ħ` and the amplitude of order `ħ/2mc`, half the reduced Compton wavelength.

**Example 12.27** (Zitterbewegung scales for the electron). The program evaluates them with CODATA constants:

```text
--- Example 12.27: Zitterbewegung scales for the electron
2mc^2/hbar = 1.5527e+21 rad/s, period 4.047e-21 s;  hbar/2mc = 1.9308e-13 m
largest position amplitude 0.192450 hbar/mc = 7.4316e-14 m;  Bohr radius / (hbar/2mc) = 274.1
```

The period is `4 × 10⁻²¹ s`; the length `ħ/2mc` is `2/α = 274` times smaller than the Bohr radius, and the largest amplitude is 0.074 pm. Nobody has watched an electron tremble, though trapped-ion simulations with a tiny Dirac-like gap have shown the effect. In atoms its trace is the Darwin term of [§12.3.2](#1232-hydrogen-from-the-dirac-equation).

#### Exercises

**Exercise 12.22.** Derive `⟨z⟩(t)` from `⟨v_z⟩(t)`, and show that the drift `mp/E²` is the average of `±p/E` weighted by the energy content of `(1, 0, 0, 0)`.

<details><summary>Answer</summary>

Integrating from `⟨z⟩(0) = 0` gives `(mp/E²)(t − sin(2Et)/2E)`. The positive-energy weight is `⟨ψ|P₊|ψ⟩ = (1 + H₁₁/E)/2 = (1 + m/E)/2`, so the weighted velocity is `(p/E)[(1 + m/E) − (1 − m/E)]/2 = mp/E²`; for `p = 0.75`, 0.9, 0.1 and 0.48 (Example 12.25). The cross terms between the bands average to zero over a period: they are the tremble.

</details>

**Exercise 12.23.** Evolve a positive-energy eigenspinor at `p = 0.75 ẑ` and show that `⟨α_z⟩` does not oscillate.

<details><summary>Answer</summary>

An eigenstate only gains a phase `e^{−iEt}`, so `⟨α_z⟩ = p/E = 0.6` for all time; the program finds 0.600000 at `t = 0, 1, 2.5`. Any superposition within the positive band moves at its average group velocity. Zitterbewegung is interference between the bands.

</details>

### 12.4.3 From Wave Equation to Field

A step above `2mc²`, a state localized within `ħ/mc` and a nucleus with `Zα > 1` all ask for particles to be created.

#### The Dirac Sea and Its Scales

Dirac filled every negative-energy state: the vacuum is a full sea, invisible because uniform, stable by the exclusion principle. Lifting an electron out leaves a hole that behaves as a particle of positive energy and charge: the positron, predicted this way and found by Anderson in cosmic rays in 1932. The sea fails for bosons, which obey no exclusion principle. Field theory keeps the predictions and discards the sea: the field operator creates positrons where the wave equation had negative-energy solutions, every particle has positive energy, and the Klein–Gordon density becomes the charge of particles and antiparticles ([§12.1.2](#1212-the-conserved-current-and-its-sign)).

**Example 12.28** (The scales where one particle is not enough). The program evaluates the pair threshold, the Compton length, and the *critical field* that does work `mc²` on an electron across one Compton length, with its magnetic counterpart:

```text
--- Example 12.28: The scales where one particle is not enough
pair threshold 2mc^2 = 1.02199790 MeV;  Compton length hbar/mc = 386.159 fm
critical field mc^2/(e hbar/mc) = 1.3233e+18 V/m = m^2c^3/(e hbar) = 1.3233e+18 V/m
critical magnetic field m^2c^2/(e hbar) = 4.4140e+09 T
```

A sharp step of `2mc² = 1.022 MeV` over a few Compton lengths needs about `10¹⁸ V/m`, far beyond static laboratory fields, which is why the Klein paradox stayed a thought experiment. At the same field strength a uniform field makes the vacuum itself produce pairs, as Schwinger computed in 1951. The critical magnetic field, `4.4 × 10⁹ T`, is where the Landau levels of [§12.3.1](#1231-the-pauli-equation-and-g--2) become relativistic.

#### What a Field Theory Adds: g − 2

Measurements in the late 1940s found `g` slightly above 2, and Schwinger (1948) computed the leading correction from the electron's coupling to the quantized field:

    a_e = (g − 2)/2 = α/2π + C₂(α/π)² + …,    C₂ = −0.328479.

The series is known to the fifth order in `α/π`, and theory and experiment now agree to better than a part in `10¹²` of `g`.

**Example 12.29** (g = 2 against experiment). This is Exercise 8 of the course's theory companion. The program compares Dirac, Schwinger and the two-loop result with the CODATA anomaly:

```text
--- Example 12.29: g = 2 against experiment
Dirac: a = (g - 2)/2 = 0;  Schwinger alpha/2pi = 0.00116141 (0.15% above)
with -0.328479 (alpha/pi)^2: 0.00115964;  measured a_e = 0.00115965;  difference 1.5e-08
g = 2(1 + a_e) = 2.00231930
```

Schwinger's term is 0.15% above the measured anomaly; the two-loop term brings the difference to `1.5 × 10⁻⁸`, and higher orders close the rest. The Dirac value is the leading term of the most precisely tested prediction in physics. Every correction comes from what a one-particle equation cannot describe, photons emitted and reabsorbed and the vacuum briefly turning into pairs: the subject of a course in quantum field theory, which begins with the free Dirac field.

#### Exercises

**Exercise 12.24.** What fraction of the gap between Schwinger's term and the measured `a_e` does the two-loop term remove?

<details><summary>Answer</summary>

`α/2π − a_e = 1.7576 × 10⁻⁶` and the two-loop term is `−1.7723 × 10⁻⁶`. It overshoots, leaving `−1.5 × 10⁻⁸`, 0.84% of the gap, so it removes about 99%. The three-loop term, `1.181241(α/π)³ = 1.48 × 10⁻⁸`, accounts for nearly all the rest.

</details>

**Exercise 12.25.** The critical field scales as `m²`. How much larger is it for the muon, and what does that mean for the muon's one-particle description?

<details><summary>Answer</summary>

`(m_μ/m_e)² = 42753`, so the muon's critical field is `5.657 × 10²² V/m`. Every failure of this sub chapter is set by the particle's own mass: the muon's Compton length is 207 times shorter, its Zitterbewegung 207 times faster and smaller, and its pair threshold `2m_μc² = 211.3 MeV`. A heavier particle stays a good one-particle object up to correspondingly stronger fields and shorter distances.

</details>

## Further reading

- P. A. M. Dirac, *The quantum theory of the electron*, Proceedings of the Royal Society of London A, 1928.
- C. G. Darwin, *The wave equations of the electron*, Proceedings of the Royal Society of London A, 1928.
- W. Gordon, *Die Energieniveaus des Wasserstoffatoms nach der Diracschen Quantentheorie des Elektrons*, Zeitschrift für Physik, 1928.
- O. Klein, *Die Reflexion von Elektronen an einem Potentialsprung nach der relativistischen Dynamik von Dirac*, Zeitschrift für Physik, 1929.
- J. Schwinger, *On quantum-electrodynamics and the magnetic moment of the electron*, Physical Review, 1948.
- J. D. Bjorken and S. D. Drell, *Relativistic Quantum Mechanics*, McGraw-Hill, 1964.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms*, Springer, 1957.
- B. Thaller, *The Dirac Equation*, Springer, 1992.
