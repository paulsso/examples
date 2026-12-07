# Chapter 12 — Relativistic Quantum Mechanics: Klein–Gordon and Dirac

The Schrödinger equation is built on the Newtonian energy `E = p²/2m + V`. The electron in hydrogen moves at about `v/c ≈ α ≈ 1/137`, so relativity changes its energy by a part in `10⁵`. But that is exactly the size of the fine structure of [Chapter 9](09-atomic-structure.md#91-the-fine-structure-of-hydrogen), and that chapter had to borrow three corrections, the relativistic kinetic energy, the spin–orbit coupling with its Thomas factor ½, and the Darwin term, from an equation it never wrote down. It also put in the electron's magnetic moment, `g = 2`, by hand. This chapter writes that equation down. It is the Dirac equation, and it delivers all four items from one line.

The road passes through the Klein–Gordon equation, the most obvious relativistic wave equation, whose density is not positive and so cannot be a probability. Dirac's cure was to take a square root of the operator `p² + m²`, which forces the wave function to have four components and makes spin ½ appear unasked. The cure predicts `g = 2` and the exact hydrogen spectrum up to the Lamb shift. It keeps one problem it cannot solve by itself: states of negative energy. The last sub chapter shows three places where they make a one-particle reading impossible, the Klein paradox, the trembling motion called *Zitterbewegung*, and the collapse of the 1s level for `Zα > 1`. All three point to the Compton wavelength `ħ/mc` and to the same way out, a theory of fields.

After this chapter you will be able to derive the Klein–Gordon current, construct the Dirac matrices and prove that they must be 4×4, find the free spinors and their conserved spin operators, derive `g = 2`, compute and expand the exact Dirac and Klein–Gordon hydrogen levels, and compute the Klein step and the Zitterbewegung with the course module `aqm.py`. This last chapter closes the loop with [Chapter 9](09-atomic-structure.md) and opens the door to a course in quantum field theory.

The chapter uses natural units, `ħ = c = 1`, with the metric `g = diag(1, −1, −1, −1)` and the conventions of Bjorken and Drell (1964). Energies and momenta inside the Dirac matrices are in units of the mass `m`; hydrogen energies are fractions of `mc²` or eV; the electron scales of Sub chapter 12.4 are in SI. The program `book/examples/ch12.py` checks every number quoted below, and the notebook `notebooks/ch12-dirac.ipynb` draws the figures described in words.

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

<<OUT 12.1>>

The Bohr radius is 137 Compton lengths, which is why non-relativistic atomic physics works. In a hydrogen-like ion the radius shrinks and the speed grows by `Z`: in uranium the 1s electron moves at `0.67c` within one and a half Compton lengths of the nucleus (Sub chapter 12.3).

#### From the Energy–Momentum Relation to a Wave Equation

Applying `E → i∂_t`, `p → −i∇` to `E² = p² + m²` gives

    (∂_t² − ∇² + m²) φ = 0,    or    (∂_μ∂^μ + m²) φ = 0.

This is the Klein–Gordon equation. Schrödinger tried it first and set it aside because its hydrogen fine structure disagreed with experiment (§12.1.3 shows why); Klein, Gordon and others published it in 1926. It is Lorentz invariant, since `∂_μ∂^μ` is a scalar, and a plane wave `e^{−i(Et − p·x)}` solves it whenever `E² = p² + m²`. Squaring avoids the operator `√(−∇² + m²)`, which is non-local over a Compton length, at the price of a second time derivative that returns in the next section.

The non-relativistic limit is inside the equation. The energy of a slow particle is

    E = √(p² + m²) = m + p²/2m − p⁴/8m³ + p⁶/16m⁵ − …,

a rest energy, the Newtonian kinetic energy, and corrections in powers of `(v/c)²`. The `−p⁴/8m³` term is the relativistic kinetic correction of [§9.1.2](09-atomic-structure.md#912-the-relativistic-kinetic-energy-and-the-darwin-term). Writing `φ = e^{−imt}χ` peels off the rest energy and turns the equation into Schrödinger's for slow `χ` (Exercise 12.1).

**Example 12.2** (The relativistic kinetic energy and its expansion). The program compares the exact kinetic energy with one and two terms of its expansion, and checks with finite differences in `t` and `x` that a plane wave solves the Klein–Gordon equation:

<<OUT 12.2>>

At `p = 0.1m`, a 2.5 keV electron, two terms are good to six digits, and the remainder over `p⁶` is the next coefficient, `1/16`. At `p = 3m` the series is useless: it converges only for `p < m`, because `√(1 + x²)` has branch points at `x = ±i`. The exact form `E − m = p²/(E + m)`, the program's independent check, returns in §12.2.2. The residual `1.8 × 10⁻⁷` is the `O(h²)` finite-difference error.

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

<<OUT 12.3>>

Both waves carry the current `p/m`, but their densities have opposite signs. The ratio `j/ρ` is the group velocity `dE/dp = p/E` of each branch, `+0.6` and `−0.6`, since the negative branch slopes downward. Negative density moving left is a current to the right, the first hint of an antiparticle.

#### Charge, Not Probability

Could the negative energies simply be forbidden? Not in general. A second-order equation takes `φ` and `∂_tφ` at `t = 0` as independent initial data, and expanding them in plane waves fixes a positive- and a negative-energy amplitude for every momentum. Only special data avoid the negative energies, and any potential that varies over a Compton length mixes the two kinds.

Think of a bank statement. Each mode is an account holding a deposit or a debt; `Q = ∫ρ d³x` is the balance, conserved by the continuity equation. A negative balance is legitimate, but nobody would call it a probability. Field theory takes exactly this reading: `qρ` is a charge density, with positive-energy modes carrying charge `+q` and negative-energy modes `−q`. For a neutral spin-0 particle such as the `π⁰` the field is real and the charge vanishes identically.

**Example 12.4** (A Klein–Gordon state with negative total charge). On a periodic interval of length `2π` the program superposes a positive-energy wave with `p₁ = 1` and a negative-energy wave with `p₂ = 2`, weights `|a|² = |b|² = ½`, and integrates `ρ` at three times:

<<OUT 12.4>>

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

<<OUT 12.5>>

The levels lie below Bohr's by tens to hundreds of micro-electronvolts, of order `α²Ry`. Each agrees with the closed form to `10⁻¹⁰` and with its `α⁴` expansion (next topic) to order `α⁶mc²`.

#### Fine Structure That Depends on l

To order `(Zα)⁴` (Exercise 12.6),

    E_nl − m = −(Z²Ry/n²) [1 + (Z²α²/n²)(n/(l + ½) − ¾)].

The fine-structure formula of [§9.1.3](09-atomic-structure.md#913-spinorbit-coupling-and-the-j-only-formula) is the same with `j` in place of `l`. A spin-0 particle feels the relativistic kinetic correction but has no spin–orbit or Darwin term, so its levels depend on `l`. For `n = 2` Klein–Gordon splits `2s` from `2p`, while Dirac's equation, and nature up to the Lamb shift, keep `2s₁/₂` and `2p₁/₂` together.

**Example 12.6** (The Klein–Gordon 2p − 2s splitting). For `n = 2` the bracket gives `13/4` for `2s` and `7/12` for `2p`, so `E(2p) − E(2s) = (Ry/4)(α²/4)(13/4 − 7/12) = α²Ry/6`. The program computes the exact difference:

<<OUT 12.6>>

The leading formula is off by a relative `10⁻⁴`, the size of the next order. Real hydrogen looks nothing like this: `2p₃/₂` lies 10.9 GHz above `2p₁/₂`, and `2s₁/₂` lies 1.06 GHz above `2p₁/₂` (the Lamb shift). A spin-0 electron would put `2s` 29 GHz *below* `2p`. The Klein–Gordon equation is the right one for pionic atoms, in which a spin-0 `π⁻` replaces the electron, and the wrong one for the electron.

#### Exercises

**Exercise 12.5.** For what `Z` does the Klein–Gordon 1s level cease to exist? What is its binding energy at the edge, and at `Z = 68`?

<details><summary>Answer</summary>

For `l = 0`, `√(¼ − Z²α²)` is real only for `Zα ≤ ½`, `Z ≤ 68.5`. At `Zα = ½`, `ν = ½` and `E = m/√2`, a binding of `1 − 1/√2 = 0.292893 mc²`. At `Z = 68` the program gives `0.250757 mc²`. Beyond the edge the `−Z²α²/r²` attraction beats the centrifugal barrier, `λ` turns complex and the particle "falls to the centre". The Dirac 1s level survives twice as far (§12.3.3).

</details>

**Exercise 12.6.** Expand `E_nl` to order `(Zα)⁴` and check the result numerically for `n = 3`.

<details><summary>Answer</summary>

With `x = Zα`, `√((l + ½)² − x²) = (l + ½) − x²/(2l + 1) + O(x⁴)`, so `1/ν² = (1/n²)(1 + 2x²/(n(2l + 1)))`. With `y = x²/ν²` and `(1 + y)^{−1/2} = 1 − y/2 + 3y²/8`,

    E/m = 1 − x²/2n² − x⁴/(n³(2l + 1)) + 3x⁴/8n⁴ = 1 − (x²/2n²)[1 + (x²/n²)(n/(l + ½) − ¾)].

For `n = 3`, `l = 0, 1, 2` the program finds `|exact − expansion| ≤ 0.05α⁶mc²`.

</details>
