# Chapter 9 — Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects

The Bohr formula `E_n = −Ry/n²` is one of the great successes of the first course: one line of algebra, and the hydrogen spectrum falls out to four significant figures. Look at the lines with a better spectrometer, though, and every one of them turns out to be a cluster. The red Balmer line Hα is a close doublet. Put the atom in a magnet and each component splits again, into a pattern that the classical theory of the electron could not explain and that was therefore called "anomalous". Look at the ground state with a radio receiver and it, too, is two levels, 1420 MHz apart, which is how astronomers map the hydrogen of the Galaxy. Every one of these splittings is a small correction to Bohr's picture, and every one of them is a lesson in how to apply perturbation theory to a real system.

This chapter takes the corrections in order of size. The first, the *fine structure*, comes from relativity and from the electron's spin, and is of relative size `α² ≈ 5 × 10⁻⁵`. A magnetic field adds the Zeeman effect, whose weak- and strong-field limits need two different bases, and whose intermediate regime needs a small matrix diagonalized exactly. An electric field adds the Stark effect: quadratic for the ground state, linear for the degenerate `n = 2` level, and a good place to see why a sum over bound states alone gives the wrong answer. Last comes the proton's own magnetic moment, which splits the ground state into the 21 cm line, and the Lamb shift, the splitting that Dirac's theory says is zero and that launched quantum electrodynamics.

After this chapter you will be able to compute each correction as an expectation value in the right basis, to say which basis is right and why, and to judge when a perturbative formula holds and when you must diagonalize. The chapter leans on the first course's hydrogen atom and perturbation theory (the quantum mechanics book, Chapters 10 and 11), and on this book's Chapter 3, whose Clebsch–Gordan coefficients and projection theorem build the coupled basis and the Landé factor. Chapter 12 derives the fine structure and `g = 2` from the Dirac equation. Here they are put to work.

Units change with the job, and each section says which it uses. Energies are in electronvolts (often micro-electronvolts, µeV), frequencies in hertz, magnetic fields in tesla and electric fields in volts per metre. The radial integrals and the Stark effect use *atomic units*, `ħ = m_e = e = 4πε₀ = 1`, in which lengths are in Bohr radii `a₀` and energies in hartree (`1 hartree = 2 Ry = 27.211 eV`). The course module `aqm.py` has one block of functions for this chapter (`fine_structure_terms`, `zeeman_hamiltonian`, `hydrogen_hyperfine_frequency` and others). The chapter's notebook, `notebooks/ch09-atomic-structure.ipynb`, draws the figures that are described here in words and tables. The program `book/examples/ch09.py` prints and checks every number quoted below.

## 9.1 The Fine Structure of Hydrogen

The Schrödinger hydrogen atom treats the electron as a non-relativistic point charge without a magnetic moment. All three assumptions are slightly wrong, and correcting each one gives a term of the same order, `α²` relative to the Bohr energy. This sub chapter sets up the hierarchy of scales, computes the three corrections one at a time, and adds them to find a result far simpler than its parts.

### 9.1.1 A Hierarchy of Small Numbers

Before computing anything, it pays to know how big each effect will be. One dimensionless number, the fine-structure constant `α = e²/(4πε₀ħc) ≈ 1/137`, sets every scale in the atom.

#### The Bohr Levels as the First Term in Zα

For a one-electron atom with nuclear charge `Z` (hydrogen, He⁺, Li²⁺, …) the Bohr levels are

    E_n = −Z² Ry / n²,        Ry = α² mc²/2 = 13.606 eV,

where `m` is the electron mass and `mc² = 511 keV` its rest energy (the quantum mechanics book, §10.1.1, introduced the Rydberg in atomic units as half a hartree). Written this way, the Bohr energy is the rest energy times `(Zα)²/2n²`. That is the first hint of what follows: the Bohr formula is the first term of an expansion in powers of `Zα`, and the next terms are the subject of this chapter.

| Effect | Size | Origin |
|---|---|---|
| Bohr levels | `(Zα)²mc²` | Coulomb attraction, non-relativistic |
| fine structure | `(Zα)⁴mc²` | relativity and spin |
| Lamb shift | `α(Zα)⁴mc² ln(1/α²)` | the quantized radiation field |
| hyperfine structure | `α(Zα)³mc² · g_p m/M` | the nuclear magnetic moment |

Each row is smaller than the one above by roughly a factor of `α` or more. The hyperfine row carries the extra factor `m/M = m_e/m_p ≈ 1/1836`, because the nucleus's magnetic moment is set by its own, much larger, mass. A good analogy is a map at successive zoom levels. The Bohr levels are the continents; zoom in by `10⁴` and each continent shows a coastline (fine structure); zoom in further and harbours appear (Lamb shift and hyperfine structure). Each zoom level needs its own map, and a feature visible at one level is invisible at the one above.

**Example 9.1** (Hydrogen's ladder of energy scales). For hydrogen (`Z = 1`) the program evaluates each row of the table, and checks the Rydberg energy against the CODATA value of `R_∞hc`:

```text
--- Example 9.1: Hydrogen's ladder of energy scales
mc^2 = 510998.95 eV   alpha = 1/137.035999
Bohr       Ry = alpha^2 mc^2/2          = 13.605693 eV
fine       alpha^4 mc^2                 = 1.4490e-03 eV
Lamb       alpha^5 mc^2 ln(1/alpha^2)   = 1.0406e-04 eV
hyperfine  alpha^4 mc^2 g_p m_e/m_p     = 4.4081e-06 eV
```

The scales are only orders of magnitude; the numbers that multiply them are what the rest of the chapter computes. The `2p` fine-structure splitting, for example, is `α⁴mc²/32 = 45 µeV`, a thirty-second of the 1.4 meV scale, and the Lamb shift is 4.4 µeV, a twenty-fourth of its scale. The ordering, though, is robust: fine structure first, then the Lamb shift and the hyperfine splitting, which for hydrogen happen to be of similar size.

#### How Fast Is the Electron?

Why should relativity enter at relative order `(Zα)²`? Because that is `(v/c)²` for the bound electron. The virial theorem for the Coulomb potential (the quantum mechanics book, §10.2.2) says `⟨T⟩ = −E_n`, so `⟨p²⟩/2m = Z²Ry/n²`, and

    ⟨v²⟩/c² = ⟨p²⟩/(m²c²) = 2Z²Ry/(n² mc²) = (Zα/n)².

The root-mean-square speed is `Zα c/n`. In hydrogen's ground state the electron moves at `c/137`, which is why relativity is a small correction. In a heavy atom the inner electrons see nearly the full nuclear charge, and for `Z = 80` (mercury) the `1s` electron moves at more than half the speed of light. There the expansion in `Zα` is poor, and relativistic quantum chemistry is not optional: the colour of gold and the liquidity of mercury are relativistic effects.

**Example 9.2** (How fast is the electron?). The program computes `⟨p²⟩ = ∫(R′² + l(l+1)R²/r²) r² dr` by quadrature from the hydrogenic radial functions `hydrogenic_radial_wavefunction(n, l, r, z)` of the module, in atomic units, where `⟨p²⟩` is in units of `ħ²/a₀²`, the speed is `v = p` and `c = 1/α`, so that `v_rms/c = α√⟨p²⟩`. It compares with the virial result `Zα/n`:

```text
--- Example 9.2: How fast is the electron?
Z =  1  n = 1 l = 0:  <p^2> = 1.000000 au   v_rms/c = 0.007297   Z alpha/n = 0.007297
Z =  1  n = 2 l = 0:  <p^2> = 0.250000 au   v_rms/c = 0.003649   Z alpha/n = 0.003649
Z =  1  n = 2 l = 1:  <p^2> = 0.250000 au   v_rms/c = 0.003649   Z alpha/n = 0.003649
Z = 80  n = 1 l = 0:  <p^2> = 6400.000000 au   v_rms/c = 0.583788   Z alpha/n = 0.583788
```

The `2s` and `2p` states have the same `⟨p²⟩`, as the virial theorem demands: the mean kinetic energy depends on `n` alone. This will matter. The relativistic correction depends on `⟨p⁴⟩`, not `⟨p²⟩`, and `⟨p⁴⟩` *does* depend on `l`, because it weighs the fast inner part of the orbit more heavily.

#### Exercises

**Exercise 9.1.** The relative size of fine structure is `(Zα)²`. Evaluate it for hydrogen, iron (`Z = 26`) and hydrogen-like uranium (`Z = 92`). For which is first-order perturbation theory in `(Zα)²` adequate?

<details><summary>Answer</summary>

`(Zα)² = 5.325 × 10⁻⁵` for `Z = 1`, `0.036` for `Z = 26` and `0.4507` for `Z = 92`. For hydrogen the next order is `10⁻⁹` of the level and invisible except in precision spectroscopy. For iron the first-order result is good to a few percent of the correction. For uranium the expansion parameter is 0.45 and the series is useless; one must solve the Dirac equation exactly (Chapter 12), whose `1s` energy `mc²√(1 − (Zα)²)` is not a polynomial in `Zα` at all.

</details>

**Exercise 9.2.** At what nuclear charge does the `1s` electron have `v_rms = c/2`? What would happen to the Bohr formula as `Z` approaches 137?

<details><summary>Answer</summary>

`Zα = 1/2` gives `Z = 1/(2α) = 68.52`. As `Zα → 1` the non-relativistic picture predicts `v → c` for `1s`, which is meaningless. The exact Dirac energy `mc²√(1 − (Zα)²)` reaches zero at `Zα = 1`. Beyond that the Dirac equation for a point nucleus breaks down (finite nuclear size postpones the problem to `Z ≈ 170`).

</details>

**Exercise 9.3.** Why does the table write `(Zα)⁴` for fine structure but `α(Zα)⁴` for the Lamb shift? Which factors of `α` count the electron's coupling to the nucleus, and which its coupling to the radiation field?

<details><summary>Answer</summary>

Every power of `Zα` comes from the Coulomb field of the nucleus: each exchange of a (virtual) photon with the nucleus brings a factor `Ze²`. Fine structure is purely the electron in that static field, so it is a power series in `Zα` alone. The Lamb shift needs, in addition, one emission and reabsorption of a photon by the electron itself (or a virtual electron–positron pair), which brings a single `α` with no `Z`. The distinction is visible experimentally: in hydrogen-like ions fine structure grows as `Z⁴`, and the Lamb shift too, but the ratio of the two stays of order `α`, independent of `Z` (up to logarithms).

</details>

### 9.1.2 The Relativistic Kinetic Energy and the Darwin Term

Two of the three corrections have nothing to do with spin. One comes from the relativistic energy–momentum relation, the other from the impossibility of localizing a relativistic particle better than its Compton wavelength. Both need expectation values of powers of `1/r`, which this section collects.

#### Expanding the Relativistic Energy

The kinetic energy of a free particle is `√(p²c² + m²c⁴) − mc²`. Expanding the square root in `p²/m²c²`, which is small (about `(Zα)²`), gives

    √(p²c² + m²c⁴) − mc² = p²/2m − p⁴/(8m³c²) + …

The first term is the Schrödinger kinetic energy. The second is the first relativistic correction,

    H_rel = −p⁴/(8m³c²).

It is negative because the true kinetic energy grows more slowly with momentum than `p²/2m` does: a relativistic particle gets "heavier" as it speeds up. Every bound level is therefore pulled down.

The expectation value in an unperturbed state `|n l m⟩` looks hard, since `p⁴` is a fourth-order differential operator. A trick avoids all derivatives. The unperturbed state satisfies `(p²/2m + V)|n l m⟩ = E_n|n l m⟩`, so `p²|n l m⟩ = 2m(E_n − V)|n l m⟩`, and since `p²` is Hermitian,

    ⟨p⁴⟩ = ⟨p² ψ | p² ψ⟩ = 4m² ⟨(E_n − V)²⟩ = 4m² [E_n² − 2E_n⟨V⟩ + ⟨V²⟩].

The virial theorem gives `⟨V⟩ = 2E_n`. With `V = −Ze²/(4πε₀r)`, `⟨V²⟩` needs `⟨1/r²⟩`. In atomic units (`Z = 1`), `E_n = −1/2n²` and `⟨1/r²⟩ = 1/(n³(l + ½))`, and

    ⟨(E_n − V)²⟩ = E_n² − 4E_n² + 1/(n³(l+½)) = E_n² [4n/(l + ½) − 3],

because `1/(n³(l+½)) = (1/4n⁴) · 4n/(l+½) = E_n² · 4n/(l+½)`. Restoring units,

    ⟨H_rel⟩ = −⟨(E_n − V)²⟩/(2mc²) = −(E_n²/2mc²) [4n/(l + ½) − 3].

The `l`-dependence enters through `⟨1/r²⟩`: states with small `l` reach closer to the nucleus, where the electron is fastest, and so feel a larger correction. One caution: the Hermiticity step `⟨ψ|p⁴|ψ⟩ = ‖p²ψ‖²` is harmless for `l > 0`, but for `l = 0` the wavefunction has a cusp at the origin and `p⁴ψ` is singular there, so the step needs care. Taking `‖p²ψ‖²` as the definition of `⟨p⁴⟩`, which is the natural one, the formula holds for `l = 0` as well, and the exact Dirac energies confirm the final result (Example 9.8).

**Example 9.3** (The p⁴ correction from (E − V)²). The program computes `⟨(E_n − V)²⟩` by quadrature over `R_nl² r²` in atomic units, converts `−⟨(E − V)²⟩/(2mc²)` to µeV (in atomic units `mc² = 1/α²` hartree, so the correction is `−α²⟨(E − V)²⟩/2` hartree), and compares with the closed form in `fine_structure_terms(n, l, j)`, the module function that returns the three corrections `(relativistic, spin–orbit, Darwin)` in eV:

```text
--- Example 9.3: The p^4 correction from (E - V)^2
n = 1 l = 0: <(E-V)^2> = 1.25000000 au  <H_rel> =  -905.6520 micro-eV  (closed form  -905.6520)
n = 2 l = 0: <(E-V)^2> = 0.20312500 au  <H_rel> =  -147.1684 micro-eV  (closed form  -147.1684)
n = 2 l = 1: <(E-V)^2> = 0.03645833 au  <H_rel> =   -26.4148 micro-eV  (closed form   -26.4148)
n = 3 l = 2: <(E-V)^2> = 0.00555556 au  <H_rel> =    -4.0251 micro-eV  (closed form    -4.0251)
```

For `1s`, `⟨(E − V)²⟩ = 1.25 = (1/4)(8 − 3)` hartree². The `2s` correction is more than five times the `2p` one, although both states have the same mean kinetic energy (Example 9.2): the `2s` electron spends part of its time very close to the proton, at high speed, and `p⁴` amplifies those excursions.

#### Radial Expectation Values

The fine structure needs three radial averages. In atomic units, for a hydrogen-like ion of charge `Z`,

    ⟨1/r⟩ = Z/n²,    ⟨1/r²⟩ = Z²/(n³(l + ½)),    ⟨1/r³⟩ = Z³/(n³ l(l + ½)(l + 1))   (l > 0).

The first follows from the virial theorem, `⟨V⟩ = 2E_n`. The second follows from the Hellmann–Feynman theorem applied to the radial equation, with `l` treated as a continuous parameter: `∂E_n/∂l = ⟨∂H/∂l⟩ = (l + ½)⟨1/r²⟩`, and `E_n = −Z²/(2(n_r + l + 1)²)` with the radial quantum number `n_r` held fixed gives `∂E_n/∂l = Z²/n³`. The third follows from the expectation value of the radial force, which vanishes in a stationary state (Kramers' relation): `⟨d V_eff/dr⟩ = 0` with `V_eff = −Z/r + l(l+1)/2r²` gives `Z⟨1/r²⟩ = l(l+1)⟨1/r³⟩`.

For `l = 0` the average of `1/r³` diverges: the `s` density `|R_n0(0)|²` is finite at the origin, and `∫ r² dr/r³` diverges logarithmically there. This is not a disaster for the spin–orbit term, which carries a factor `L·S` that vanishes for `l = 0`. It is a warning, though, that the `s` states are where the naive expansion is most delicate, and it is exactly there that the Darwin term appears.

**Example 9.4** (Radial expectation values). The program integrates `R_nl² r² f(r)` numerically for `f = 1/r, 1/r², 1/r³`, and checks each against the closed form:

```text
--- Example 9.4: Radial expectation values
 n l     <1/r>       <1/r^2>      <1/r^3>    (quadrature; closed forms agree)
 1 0   1.00000000   2.00000000     diverges
 2 0   0.25000000   0.25000000     diverges
 2 1   0.25000000   0.08333333   0.04166667
 3 1   0.11111111   0.02469136   0.01234568
 3 2   0.11111111   0.01481481   0.00246914
```

`⟨1/r⟩` depends on `n` only, as the virial theorem says, while `⟨1/r²⟩` and `⟨1/r³⟩` fall steeply with `l`. For `2p`, `⟨1/r³⟩ = 1/24`; for `3d` it is `1/405`, seventeen times smaller. High-`l` electrons stay away from the nucleus, and every correction that probes the inner region shrinks with `l`.

#### The Darwin Term: a Smeared Electron

The third correction has no classical analogue in the electron's motion; it reflects the electron's size as seen by relativistic quantum mechanics. A relativistic particle cannot be localized better than its reduced Compton wavelength `λ̄_C = ħ/mc`: trying to confine it more tightly costs energy `mc²`, enough to create a particle–antiparticle pair. The Dirac equation shows this as a rapid trembling motion of the electron's position, the *Zitterbewegung*, with amplitude of order `ħ/mc` (Chapter 12).

Picture the electron, then, not as a point but as a small fuzzy ball of radius about `ħ/mc`. It feels the potential averaged over the ball. Expand `V(r + δr)` to second order and average over random displacements `δr` (the first-order term averages to zero, and the cross terms vanish by isotropy):

    ⟨V(r + δr)⟩ = V(r) + (1/6)⟨δr²⟩ ∇²V(r) + …

For the Coulomb potential, `∇²(1/r) = −4πδ³(r)`, so `∇²V = (Ze²/ε₀) δ³(r)`: the smearing matters only where the potential is not harmonic, which for the Coulomb field is the point charge itself. The Dirac equation fixes the coefficient as

    H_D = (ħ²/8m²c²) ∇²V = (πħ²/2m²c²)(Ze²/4πε₀) δ³(r),

which is the smearing formula with `⟨δr²⟩ = (3/4)(ħ/mc)²`. Its expectation value needs only the density at the origin, nonzero only for `s` states:

    |ψ_ns(0)|² = Z³/(π n³ a₀³),      ⟨H_D⟩ = (E_n²/mc²) · 2n · δ_l0.

The Darwin term is positive. Smearing an attractive singular potential makes it less deep on average, so the `s` levels, which sit right on top of the singularity, are pushed up.

**Example 9.5** (The Darwin term and the Compton wavelength). The program evaluates `|ψ_ns(0)|² = R_n0(0)²/4π` from the radial functions, computes the Darwin shift directly in SI from `πħ²e²|ψ(0)|²/(8πε₀ m²c²)`, and compares with the module:

```text
--- Example 9.5: The Darwin term and the Compton wavelength
reduced Compton wavelength hbar/mc = 386.1593 fm = alpha a0 = 386.1593 fm
1s: |psi(0)|^2 = 0.318310 a0^-3 (1/(pi n^3) = 0.318310)   Darwin 724.5216 micro-eV
2s: |psi(0)|^2 = 0.039789 a0^-3 (1/(pi n^3) = 0.039789)   Darwin  90.5652 micro-eV
3s: |psi(0)|^2 = 0.011789 a0^-3 (1/(pi n^3) = 0.011789)   Darwin  26.8341 micro-eV
smearing: <dV> = (1/6)<dr^2> lap V matches H_D when <dr^2> = 0.75 (hbar/mc)^2
```

The Compton wavelength is exactly `α a₀`, 137 times smaller than the atom. The smearing is therefore a tiny effect, and it is the `α²` in `(ħ/mc)²/a₀² = α²` that makes the Darwin term the same order as the other two. The shifts scale as `1/n³`, the probability of finding the electron at the nucleus.

#### Exercises

**Exercise 9.4.** Derive `⟨H_rel⟩ = −(E_n²/2mc²)[4n/(l + ½) − 3]` from `p² = 2m(E_n − V)` with all the constants of SI units, using `⟨1/r⟩ = Z/(n²a₀)` and `⟨1/r²⟩ = Z²/(n³(l + ½)a₀²)`.

<details><summary>Answer</summary>

Write `k = Ze²/(4πε₀)`, so `V = −k/r` and `E_n = −k Z/(2n²a₀)` (since `a₀ = 4πε₀ħ²/(me²)`). Then `⟨V⟩ = −kZ/(n²a₀) = 2E_n` and `⟨V²⟩ = k²Z²/(n³(l+½)a₀²)`. Using `E_n² = k²Z²/(4n⁴a₀²)`, `⟨V²⟩ = E_n² · 4n/(l+½)`. So `⟨(E_n − V)²⟩ = E_n² − 4E_n² + 4nE_n²/(l+½) = E_n²[4n/(l+½) − 3]`, and `⟨H_rel⟩ = −⟨p⁴⟩/(8m³c²) = −4m²⟨(E_n − V)²⟩/(8m³c²)` is the stated result. Example 9.3 checks it by quadrature.

</details>

**Exercise 9.5.** Find the three corrections for the hydrogen ground state as multiples of `α⁴mc²`, and their total in µeV. Compare with the quantum mechanics book's Example 10.17.

<details><summary>Answer</summary>

For `n = 1`, `E_1²/mc² = α⁴mc²/4`. The kinetic term is `−(α⁴mc²/8)(8 − 3) = −(5/8)α⁴mc² = −905.6520 µeV`. The spin–orbit term is zero (`l = 0`). The Darwin term is `2 · α⁴mc²/4 = α⁴mc²/2 = 724.5216 µeV`. The total is `−α⁴mc²/8 = −181.1304 µeV`, the "Dirac − Bohr" shift of the ground state quoted in the first course (−1.8113 × 10⁻⁴ eV). The cancellation is large: the two pieces are each four to five times the total.

</details>

**Exercise 9.6.** Why does the Darwin term act only on `s` states? Would a potential with `∇²V ≠ 0` over an extended region (for example, the potential inside a nucleus of finite size) change this?

<details><summary>Answer</summary>

For the point Coulomb potential `∇²V` is a `δ`-function at the origin, and `ψ_nlm(0) = 0` for `l > 0` because `R_nl ∝ r^l` near the origin. Only `s` states have weight there. With a smooth `∇²V` (a finite charge distribution, or a screened potential in a many-electron atom) the Darwin term samples `∇²V` over a region, and `p` states pick up a small contribution. Inside a nucleus of radius `R` the `p` density is `∝ r²`, so the `p` contribution is suppressed relative to the `s` one by a factor of order `(R/a₀)²`.

</details>

### 9.1.3 Spin–Orbit Coupling and the j-Only Formula

The third correction couples the electron's spin to its orbit. It is the only one of the three that depends on the spin, and it decides which basis the fine structure must be computed in.

#### The Field in the Electron's Frame, and Thomas's Half

In the proton's rest frame there is only an electric field `E = −∇φ`. An electron moving through it with velocity `v` sees, in its own rest frame, a magnetic field `B′ = −v × E/c²` (to first order in `v/c`). For a central potential, `E = −(r/r)(dφ/dr)`, and with the electron's potential energy `V = −eφ` this becomes

    B′ = (1/(e m c²)) (1/r)(dV/dr) L,

parallel to the orbital angular momentum `L = r × p`. The electron's spin magnetic moment is `μ = −g_s (e/2m) S` with `g_s = 2` (the quantum mechanics book, §8.4.1; Chapter 12 derives `g_s = 2` from the Dirac equation). Its energy in `B′` is `−μ·B′ = (1/m²c²)(1/r)(dV/dr) L·S`.

That is twice the right answer. The electron's rest frame is not an inertial frame: it is accelerating around the orbit, and a sequence of boosts in different directions composes into a rotation, the *Thomas precession*. The spin's rest frame rotates relative to the lab at a rate that exactly cancels half of the naive precession. A useful picture is Foucault's pendulum, or the parallel transport of Chapter 5: carry a vector around a closed loop on a curved surface without ever "turning" it, and it comes back rotated. Here the curved space is the space of velocities of special relativity. The correct spin–orbit Hamiltonian, which the Dirac equation produces automatically, is

    H_SO = (1/(2m²c²)) (1/r)(dV/dr) L·S.

For hydrogen-like ions `(1/r)(dV/dr) = Ze²/(4πε₀r³)`, so the expectation value needs `⟨1/r³⟩` from Example 9.4 and `⟨L·S⟩`.

`L·S` does not commute with `L_z` or `S_z` separately: it transfers angular momentum between orbit and spin. It does commute with `L²`, `S²`, `J²` and `J_z`, where `J = L + S`. The trick, familiar from the first course and from Chapter 3, is

    L·S = ½(J² − L² − S²)   ⟹   ⟨L·S⟩ = (ħ²/2)[j(j+1) − l(l+1) − ¾]

in the coupled basis `|n l s j m_j⟩`. For a `p` electron (`l = 1`) the two values of `j` are `3/2` and `½`, and `L·S/ħ²` takes the values `+½` and `−1`. Combining with `⟨1/r³⟩`,

    ⟨H_SO⟩ = (E_n²/mc²) · n[j(j+1) − l(l+1) − ¾] / [l(l + ½)(l + 1)]     (l > 0).

The coupled basis is the right zeroth-order basis for degenerate perturbation theory here (the quantum mechanics book, §11.3.1). Inside the degenerate `n l` manifold, the perturbation is already diagonal in `|l s j m_j⟩`, so the first-order shifts are just its diagonal elements. In the product basis `|l m_l⟩|s m_s⟩` the matrix would have off-diagonal elements, and reading off its diagonal would give wrong answers. Chapter 3 compared the two bases to two coordinate systems for one room: the room (the six-dimensional `2p` space) is the same, but only one set of axes lines up with the furniture (the eigenvectors of `L·S`).

**Example 9.6** (L·S in the product and coupled bases). The module function `lsj_operators(l)` returns `L` and `S` as matrices on the product space `|m_l⟩ ⊗ |m_s⟩`, built from `angular_momentum_matrices` (Chapter 2). The program forms `L·S` for `l = 1`, diagonalizes it and tests its commutators:

```text
--- Example 9.6: L.S in the product and coupled bases
eigenvalues of L.S (hbar^2): -1.0000 -1.0000 +0.5000 +0.5000 +0.5000 +0.5000
[L.S, J^2] = 0: True   [L.S, J_z] = 0: True   ||[L.S, L_z]|| = 1.4142
```

Two states (`j = ½`) at `−1` and four (`j = 3/2`) at `+½`: the degeneracies `2j + 1` and the values `½[j(j+1) − 2 − ¾]` both match. The trace is `2(−1) + 4(½) = 0`, as it must be, since `L·S` is a sum of products of traceless operators. The nonzero commutator with `L_z` is why `m_l` is not a good quantum number once spin–orbit coupling is on.

#### The n = 2 Level Term by Term

Now add the three corrections for the three `n = 2` levels, `2s₁/₂`, `2p₁/₂` and `2p₃/₂` (the subscript is `j`). A convenient unit is `E_2²/mc² = α⁴mc²/64`.

**Example 9.7** (The n = 2 fine structure term by term). The program calls `fine_structure_terms(2, l, j)` for each level, and checks each total against the formula derived below and against `fine_structure_energy(2, j) − E_2`:

```text
--- Example 9.7: The n = 2 fine structure term by term
micro-eV     relativistic  spin-orbit    Darwin     total   total/(E_2^2/mc^2)
2s1/2:       -147.1684      0.0000    90.5652   -56.6032   -2.5000
2p1/2:        -26.4148    -30.1884     0.0000   -56.6032   -2.5000
2p3/2:        -26.4148     15.0942     0.0000   -11.3206   -0.5000
```

Read the table row by row. In `2s₁/₂` a large kinetic correction (−147 µeV) is partly cancelled by the Darwin term (+91 µeV). In `2p₁/₂` a small kinetic correction and a negative spin–orbit term add. The two routes arrive at exactly the same total, `−56.6032 µeV`. In `2p₃/₂` the spin–orbit term is positive, half the size of the `2p₁/₂` one with opposite sign (the ratio `+½ : −1` of Example 9.6), and the level lies higher.

This coincidence is not an accident; it is a theorem. For `l > 0`, write `j = l ± ½`. The spin–orbit bracket `j(j+1) − l(l+1) − ¾` equals `l` for `j = l + ½` and `−(l + 1)` for `j = l − ½`, and in both cases the sum of the kinetic and spin–orbit terms reduces to an expression in `j` alone (Exercise 9.8 does the algebra). For `l = 0` there is only `j = ½`, the spin–orbit term is absent, and the Darwin term supplies exactly what the missing spin–orbit term would have given. The result is the *fine-structure formula*

    E_nj = E_n [1 + (Z²α²/n²)(n/(j + ½) − ¾)],

or, as a shift, `E_nj − E_n = (E_n²/2mc²)(3 − 4n/(j + ½))`. For `n = 2` and `j = ½` the bracket is `3 − 8 = −5`, which gives `−2.5` in units of `E_2²/mc²`; for `j = 3/2` it is `3 − 4 = −1`, giving `−0.5`. The module evaluates this formula in `fine_structure_energy(n, j, Z)`.

A comparison makes the point vivid. Three separate physical effects, with different operators and different `l`-dependence, conspire to give a result that depends on `j` only. A conspiracy that clean always has a deeper reason, and here it is the Dirac equation, in which the three terms are one: they are the non-relativistic shadows of a single relativistic Hamiltonian whose exact eigenvalues depend on `n` and `j` alone.

#### Against the Exact Dirac Energy

Chapter 12 solves the Dirac equation for the Coulomb potential exactly. The bound-state energies, including the rest energy, are

    E_nj = mc² [1 + (Zα/(n − δ_j))²]^{−1/2},     δ_j = j + ½ − √((j + ½)² − (Zα)²).

Expanding in `Zα` reproduces `mc²`, then the Bohr levels, then the fine-structure formula, then terms of order `(Zα)⁶mc²`. The `n`- and `j`-only dependence survives to all orders.

**Example 9.8** (The j-only formula against the exact Dirac energy). The program evaluates the exact Dirac energy (in a form that avoids subtracting two nearly equal numbers) and compares it with `fine_structure_energy`. It then converts the `2p` splitting to frequency and wavenumber:

```text
--- Example 9.8: The j-only formula against the exact Dirac energy
level    E_nj - E_n (micro-eV)   Dirac - formula (micro-eV)
1s1/2       -181.1304            -0.004823
2s1/2        -56.6032            -0.001583
2p3/2        -11.3206            -0.000075
3s1/2        -20.1256            -0.000509
3p3/2         -6.7085            -0.000048
3d5/2         -2.2362            -0.000007
alpha^6 mc^2 = 0.0772 micro-eV
2p3/2 - 2p1/2: 45.2826 micro-eV = 10.9493 GHz = 0.36523 cm^-1
exact Dirac:   10.949648 GHz, larger by 0.364 MHz
```

The first-order formula is off by at most `5 × 10⁻³ µeV`, the size of `α⁶mc² = 0.077 µeV` times a small coefficient. The `2p` splitting is `α⁴mc²/32`, which is 10.949 GHz or `0.36523 cm⁻¹`; it is the doublet structure of the Balmer and Lyman lines. The exact Dirac value is larger by 0.364 MHz. Expanding the Dirac energy one order further gives, for this interval, exactly `(5/256)α⁶mc²`, and the program confirms the 0.364 MHz to three digits. A shift that small is far below the Lamb shift of Sub chapter 9.4, which is why the next correction to hydrogen is not relativistic but radiative.

#### Exercises

**Exercise 9.7.** Compute the `n = 3` fine-structure intervals `3p₁/₂–3p₃/₂` and `3d₃/₂–3d₅/₂` in GHz, and their ratio. Which `n = 3` levels remain degenerate?

<details><summary>Answer</summary>

From the formula, `E_nj − E_nj′ = (α²Ry/n³)[1/(j′ + ½) − 1/(j + ½)]` for hydrogen. For `n = 3`, `j = ½ → 3/2` gives `(α²Ry/27)(1 − ½) = α²Ry/54 = 3.2442 GHz`, and `j = 3/2 → 5/2` gives `(α²Ry/27)(½ − ⅓) = α²Ry/162 = 1.0814 GHz`. The ratio is exactly 3. Because the energy depends only on `j`, `3s₁/₂` is degenerate with `3p₁/₂`, and `3p₃/₂` with `3d₃/₂`. The `n = 3` level therefore has three fine-structure components, not five.

</details>

**Exercise 9.8.** Show that `⟨H_rel⟩ + ⟨H_SO⟩` depends on `j` but not on `l` (for `l > 0`), and that the Darwin term extends the result to `l = 0`.

<details><summary>Answer</summary>

Let `u = E_n²/mc²`. For `j = l + ½` the spin–orbit bracket is `l`, so `⟨H_SO⟩ = u n/((l + ½)(l + 1))`. Adding `⟨H_rel⟩ = −(u/2)(4n/(l + ½) − 3)` gives `(u/2)[3 − 4n/(l + ½) + 2n/((l + ½)(l + 1))]`. Using `1/(l + ½) − 1/(l + 1) = ½ · 1/((l + ½)(l + 1))`, the `n`-terms combine to `−4n/(l + 1) = −4n/(j + ½)`. For `j = l − ½` the bracket is `−(l + 1)`, `⟨H_SO⟩ = −u n/(l(l + ½))`, and `1/l − 1/(l + ½) = ½ · 1/(l(l + ½))` gives `−4n/l = −4n/(j + ½)`. Both cases give `(u/2)(3 − 4n/(j + ½))`. For `l = 0`, `j = ½`: `−(u/2)(8n − 3) + 2nu = (u/2)(3 − 4n)`, the same expression with `j + ½ = 1`. The program verifies the identity for every level with `n ≤ 5`.

</details>

**Exercise 9.9.** How does the fine structure scale with `Z`? Find the `2p₃/₂–2p₁/₂` splitting of He⁺.

<details><summary>Answer</summary>

`E_n² ∝ Z⁴`, so every fine-structure interval scales as `Z⁴`. For He⁺ (`Z = 2`) the `2p` splitting is `16 × 10.9493 = 175.19 GHz`. Since the Bohr levels scale as `Z²`, the *relative* size grows as `Z²`, which is why fine structure in heavy atoms is no longer fine.

</details>

## 9.2 Atoms in a Magnetic Field

A magnetic field gives the atom a preferred axis, breaks the `2j + 1`-fold degeneracy of each level, and turns every spectral line into a pattern. The pattern depends on how the magnetic energy compares with the fine structure. When the field is weak, the field is a small perturbation on the fine-structure levels; when it is strong, the fine structure is a small perturbation on the magnetic levels. The two limits need different bases, and the region between them needs a matrix diagonalized exactly. This sub chapter does all three for the `2p` level of hydrogen.

### 9.2.1 The Anomalous Zeeman Effect

Zeeman discovered in 1896 that a magnetic field broadens sodium's lines. Lorentz explained the simplest patterns, three equally spaced lines, with a classical electron on a spring. Most atoms showed more lines, in patterns that neither Lorentz's theory nor the early quantum theory could explain, and these were called the "anomalous" Zeeman effect. The anomaly is the electron's spin, with its `g`-factor of 2.

#### The Magnetic Energy and g_s = 2

A uniform field `B` along `z` couples to the atom's magnetic moment. The orbital moment is `−(e/2m)L`, the spin moment `−g_s(e/2m)S`, so

    H_B = (μ_B B/ħ)(L_z + g_s S_z),       μ_B = eħ/2m,

with the Bohr magneton `μ_B = 5.788 × 10⁻⁵ eV/T`. (The diamagnetic term, quadratic in `B`, is smaller by a further factor `μ_B B/Ry` and is ignored here.) The essential fact is `g_s = 2`: the spin is twice as magnetic, per unit of angular momentum, as the orbit. If it were 1, the moment would be proportional to `J = L + S`, which is conserved by the fine structure, and every level would split into equally spaced sublevels `μ_B B m_j`, giving Lorentz's normal triplet for every line. Because `g_s = 2`, the moment `L + 2S` is not parallel to `J`, and the splitting depends on how the level is built from `L` and `S`.

What counts as "weak"? The magnetic energy must be compared with the fine-structure splitting of the level, because that is the gap that the magnetic perturbation must not bridge.

**Example 9.9** (The size of the magnetic energy). The module provides `MU_B_EV_PER_T` (from CODATA) and `bohr_magneton_frequency()`, which returns `μ_B/h` in Hz per tesla. The program checks both against `eħ/2m` and compares with the `2p` splitting of Example 9.8:

```text
--- Example 9.9: The size of the magnetic energy
mu_B = 57.8838 micro-eV/T,  mu_B/h = 13.996245 GHz/T
2p fine-structure splitting = 45.2826 micro-eV = mu_B x 0.7823 T
```

A field of 1 T shifts a level with unit moment by 14 GHz, more than the 10.9 GHz fine structure of `2p`. So "weak field" for hydrogen's `n = 2` means well below one tesla, within reach of an ordinary laboratory magnet. For heavier atoms the fine structure is much larger and the weak-field regime extends to tens of tesla (Exercise 9.13).

#### The Projection Theorem and the Landé Factor

In a weak field, `j` remains a good quantum number. Each fine-structure level `|n l j m_j⟩` is `2j + 1`-fold degenerate, and the perturbation `H_B` commutes with `J_z`, so within one level it is already diagonal in `m_j`. The first-order shift is the diagonal element `(μ_B B/ħ)⟨j m_j|L_z + 2S_z|j m_j⟩`.

The vector operator `L + 2S` is not parallel to `J`, but inside a single multiplet of fixed `j` it acts *as if* it were. This is the projection theorem of Chapter 3, a consequence of the Wigner–Eckart theorem: within a multiplet, every vector operator `V` has matrix elements proportional to those of `J`,

    ⟨j m′|V|j m⟩ = [⟨V·J⟩/(ħ² j(j+1))] ⟨j m′|J|j m⟩.

The classical picture is the vector model. `L` and `S` precess rapidly about their sum `J`, driven by the spin–orbit coupling. The field is too weak to disturb this precession, so it sees only the time average of `L + 2S`, which is its projection onto `J`. With `V = L + 2S = J + S`, and `S·J = ½(J² + S² − L²)`,

    ΔE = g_J μ_B B m_j,     g_J = 1 + [j(j+1) + s(s+1) − l(l+1)] / [2j(j+1)].

This is the Landé factor. For a pure orbital level (`s = 0`) it is 1; for a pure spin level (`l = 0`) it is 2; anything else lies in between, or outside for some levels with antiparallel `L` and `S`. The module's `lande_g_factor(J, l, s, g_s)` evaluates the general formula with an arbitrary spin `g`-factor, and `zeeman_weak_field_shift(l, s, j, m_j, B)` multiplies it by `μ_B B m_j`.

**Example 9.10** (Landé factors from the projection theorem). The program builds `J = L + S` from `lsj_operators`, finds the coupled states by diagonalizing `10J² + J_z` (whose eigenvalues `10j(j+1) + m_j` label each state uniquely), and computes `⟨L_z + 2S_z⟩/m_j` in each of them for `p` and `d` electrons:

```text
--- Example 9.10: Lande factors from the projection theorem
l = 1, j = 0.5: <L_z + 2S_z>/m_j = 0.666667 for all 2 m_j;  lande_g_factor = 0.666667
l = 1, j = 1.5: <L_z + 2S_z>/m_j = 1.333333 for all 4 m_j;  lande_g_factor = 1.333333
l = 2, j = 1.5: <L_z + 2S_z>/m_j = 0.800000 for all 4 m_j;  lande_g_factor = 0.800000
l = 2, j = 2.5: <L_z + 2S_z>/m_j = 1.200000 for all 6 m_j;  lande_g_factor = 1.200000
```

The ratio is the same for every `m_j` of a multiplet: that is the content of the projection theorem, observed rather than assumed. The values `2/3, 4/3, 4/5, 6/5` agree with the formula. For `j = l + ½` the spin is parallel to the orbit and `g_J > 1`; for `j = l − ½` it is antiparallel and `g_J < 1`.

#### Weak-Field Slopes

The module's `zeeman_hamiltonian(B, ξ, l)` builds the full matrix `ξ L·S + μ_B B(L_z + 2S_z)` for one `n l` manifold, in eV, with `B` in tesla. For `2p` the constant `ξ` is fixed by the fine structure. Within the `2p` manifold the kinetic correction is the same for both `j` (Example 9.7), so it only shifts the whole manifold, and the spin–orbit term is `ξ⟨L·S⟩/ħ²` with `ξ = 30.1884 µeV`: the `2p₁/₂` level sits at `−ξ` and `2p₃/₂` at `+ξ/2`, so that `ΔE_fs = 3ξ/2`. The zero of energy is the centre of gravity of the `2p` manifold.

`zeeman_slopes(B, ξ)` diagonalizes this matrix and returns `dE/dB` of each level in units of `μ_B`. It uses the Hellmann–Feynman theorem: the derivative of an eigenvalue with respect to a parameter is the expectation value of the derivative of the Hamiltonian, `dE/dB = ⟨∂H/∂B⟩ = μ_B⟨L_z + 2S_z⟩`. No numerical differentiation is needed.

**Example 9.11** (Weak-field slopes of the 2p levels). At `B = 10⁻⁶ T` the magnetic energy is `10⁻⁶` of the fine structure, deep in the weak-field regime:

```text
--- Example 9.11: Weak-field slopes of the 2p levels
xi = 2 dE_fs/3 = 30.1884 micro-eV
slopes dE/dB in mu_B at 1e-6 T: -0.3333 +0.3333 -2.0000 -0.6667 +0.6667 +2.0000
```

The levels are sorted by energy. The two lowest belong to `2p₁/₂` and have slopes `g_J m_j = (2/3)(±½) = ±1/3`. The four upper ones belong to `2p₃/₂` with slopes `(4/3)m_j = ±2/3, ±2`. A spectral line between two levels splits into components whose frequencies differ by `(g_J m_j − g_J′ m_j′)μ_B B/h`. Since the `g`-factors of upper and lower levels differ, the components are unequally spaced, and their number exceeds three. That is the anomalous pattern Zeeman saw.

#### Exercises

**Exercise 9.10.** Find `g_J` for `2s₁/₂`, `2p₁/₂` and `2p₃/₂`. How far does the `2p₃/₂, m_j = 3/2` level move in a field of 0.1 T, in GHz? Is the weak-field formula valid there?

<details><summary>Answer</summary>

From `g_J = 1 + [j(j+1) + ¾ − l(l+1)]/[2j(j+1)]`: `2s₁/₂` gives `1 + (¾ + ¾)/(3/2) = 2`; `2p₁/₂` gives `1 + (¾ + ¾ − 2)/(3/2) = 2/3`; `2p₃/₂` gives `1 + (15/4 + ¾ − 2)/(15/2) = 4/3`. The `m_j = 3/2` shift is `(4/3)(3/2)μ_B B = 2μ_B B`, which with `μ_B/h = 13.9962 GHz/T` is 2.7992 GHz at 0.1 T. That is a quarter of the 10.95 GHz fine-structure splitting, so the weak-field formula is a fair first approximation, with corrections of order `(2.8/10.9)` relative; this particular state, the stretched `m_j = 3/2` state, is in fact exact at all fields (Example 9.14).

</details>

**Exercise 9.11.** The electron's `g`-factor is not exactly 2 but `g_s = 2.0023193`. Using the general Landé formula `g_J = [J(J+1) + L(L+1) − S(S+1)]/[2J(J+1)] + g_s[J(J+1) − L(L+1) + S(S+1)]/[2J(J+1)]`, find `g_J` for `2p₃/₂` and `2p₁/₂`.

<details><summary>Answer</summary>

For `2p₃/₂`, `J(J+1) = 15/4`, `L(L+1) = 2`, `S(S+1) = ¾`: the orbital part is `(15/4 + 2 − ¾)/(15/2) = 2/3`, the spin part `g_s(15/4 − 2 + ¾)/(15/2) = g_s/3`, so `g_J = 2/3 + g_s/3 = 1.3341064`. For `2p₁/₂`, `J(J+1) = ¾`: `(¾ + 2 − ¾)/(3/2) = 4/3` and `g_s(¾ − 2 + ¾)/(3/2) = −g_s/3`, so `g_J = 4/3 − g_s/3 = 0.6658936`. The anomaly `g_s − 2` shows up at the `10⁻³` level, which precision Zeeman spectroscopy resolves easily.

</details>

**Exercise 9.12.** For a level with total spin `S = 0` (a singlet, as in many two-electron atoms), what is `g_J`? Show that every transition between two singlet levels splits into at most three lines, and find their spacing in a 1 T field.

<details><summary>Answer</summary>

With `S = 0`, `J = L` and `g_J = 1` for every level. A transition `J, m → J′, m′` has frequency shift `μ_B B(m − m′)/h`, and the dipole selection rule `Δm = 0, ±1` allows only three values. The lines are equally spaced by `μ_B B/h = 13.9962 GHz` at 1 T: Lorentz's "normal" triplet. The normal Zeeman effect is the special case in which spin plays no part.

</details>

### 9.2.2 Strong Fields: the Paschen–Back Effect

When the magnetic energy is much larger than the fine structure, the roles reverse. The field now decides the basis, and the spin–orbit coupling is the small perturbation. Paschen and Back observed in 1912 that in strong fields the complicated anomalous patterns collapse back into a simple, normal-looking triplet.

#### When the Field Wins

`H_B` is diagonal in the product basis `|l m_l⟩|s m_s⟩`, with eigenvalues `μ_B B(m_l + 2m_s)`. For a strong field these are the zeroth-order levels, and `m_l` and `m_s` are good quantum numbers. In the vector-model picture, the field now makes `L` and `S` precess separately about `z`, faster than they precess about each other, so the coupling between them averages to its `z`-components.

The spin–orbit energy is then a first-order perturbation in the product basis. Writing `L·S = L_zS_z + ½(L₊S₋ + L₋S₊)`, the raising and lowering terms change `m_l` and `m_s` and have no diagonal elements, so

    E(m_l, m_s) = μ_B B (m_l + 2m_s) + ξ m_l m_s.

The levels are mostly not degenerate anymore, except that `m_l + 2m_s = 0` occurs twice, for `(m_l, m_s) = (1, −½)` and `(−1, +½)`. An electric-dipole transition does not flip the spin (`Δm_s = 0`), and changes `m_l` by `0, ±1`. So every line has three components spaced by `μ_B B/h`, plus small spin–orbit offsets: the normal triplet returns.

**Example 9.12** (Strong field: Paschen–Back and the leftover spin–orbit energy). At `B = 1000 T`, the magnetic energy is nearly 2000 times `ξ`. The program diagonalizes `zeeman_hamiltonian`, labels each eigenvector by its largest product-basis component, and subtracts the field energy:

```text
--- Example 9.12: Strong field: Paschen-Back and the leftover spin-orbit energy
B = 1000 T, mu_B B / xi = 1917.4
 m_l   m_s   slope    (E - mu_B B (m_l + 2 m_s))/xi   m_l m_s
 -1   -0.5   -2.0000        +0.5000                +0.50
 +0   -0.5   -1.0000        -0.0003                +0.00
 +1   -0.5   +0.0000        -0.5003                -0.50
 -1   +0.5   +0.0000        -0.4997                -0.50
 +0   +0.5   +1.0000        +0.0003                +0.00
 +1   +0.5   +2.0000        +0.5000                +0.50
```

The slopes are the integers `m_l + 2m_s`. What remains after subtracting the field energy is `ξ m_l m_s`, to within `3 × 10⁻⁴ ξ`. That small discrepancy is second-order spin–orbit coupling, of order `ξ²/(μ_B B) = ξ/1917`. It is the residue of the `L₊S₋` terms, which mix states whose field energies differ by `μ_B B`. The two stretched states, `(±1, ±½)`, have no partner to mix with and show no residue at all.

#### The Crossover Field

The two limits meet where the magnetic energy equals the fine-structure splitting,

    B* = ΔE_fs/μ_B.

Below `B*`, `j` is good and the shifts are `g_J μ_B B m_j`. Above it, `m_l` and `m_s` are good and the shifts are `μ_B B(m_l + 2m_s)`. At `B*` neither description holds. In terms of the dimensionless field `x = μ_B B/ξ` the crossover is at `x = ΔE_fs/ξ = 3/2` for a `p` level.

**Example 9.13** (The crossover field B*). The program computes `B*` from the module and again entirely in SI from `α⁴mc²/32` and `eħ/2m`:

```text
--- Example 9.13: The crossover field B*
B* = dE_fs / mu_B = 0.7823 T   (x = mu_B B*/xi = 1.5000)
```

The field of a small permanent magnet is enough to take hydrogen's `n = 2` level through the whole transition. This makes hydrogen a poor atom for seeing the classic anomalous patterns (they need fields well below a tenth of a tesla) and an easy one for seeing Paschen–Back.

The comparison of the limits fits in a small table:

| | weak field, `B ≪ B*` | strong field, `B ≫ B*` |
|---|---|---|
| good quantum numbers | `l, s, j, m_j` | `l, s, m_l, m_s` |
| unperturbed basis | coupled `|j m_j⟩` | product `|m_l⟩|m_s⟩` |
| zeroth-order Hamiltonian | fine structure | field |
| perturbation | `μ_B B(L_z + 2S_z)` | `ξ L·S` |
| shift | `g_J μ_B B m_j` | `μ_B B(m_l + 2m_s) + ξ m_l m_s` |
| vector model | `L`, `S` precess about `J` | `L`, `S` precess about `B` |

#### Exercises

**Exercise 9.13.** Sodium's `3p₃/₂–3p₁/₂` splitting, which separates the two yellow D lines, is `17.196 cm⁻¹`. Estimate the Paschen–Back crossover field for sodium.

<details><summary>Answer</summary>

`B* = hc(17.196 cm⁻¹)/μ_B`. With `hc = 1.2398 × 10⁻⁴ eV cm`, the splitting is `2.132 meV`, and dividing by `μ_B = 57.88 µeV/T` gives `B* = 36.8 T`. Laboratory magnets of a few tesla keep sodium firmly in the anomalous-Zeeman regime, which is why the anomalous effect was discovered first and in the alkalis. The `Z⁴`-like growth of fine structure (screened in sodium) is what pushes `B*` up by a factor of nearly 50 relative to hydrogen.

</details>

**Exercise 9.14.** In the strong-field limit two `2p` levels, `(m_l, m_s) = (1, −½)` and `(−1, +½)`, both have `m_l + 2m_s = 0` and first-order energy `−ξ/2`. Are they exactly degenerate at large `B`? Use the program's output at `x = μ_B B/ξ = 10` and `100`.

<details><summary>Answer</summary>

No. Each is coupled by `L₊S₋` or `L₋S₊` to a state with `m_l = 0`, which lies `μ_B B` above or below it: `(1, −½)` mixes with `(0, +½)` above it and is pushed down, while `(−1, +½)` mixes with `(0, −½)` below it and is pushed up. Each shift is of order `(ξ/√2)²/(μ_B B) = ξ/(2x)`, in opposite directions, so the gap is about `ξ/x`. The program finds the two middle levels at `−0.5474ξ` and `−0.4477ξ` for `x = 10` (gap 0.0997) and at `−0.5050ξ`, `−0.4950ξ` for `x = 100` (gap 0.0100). The degeneracy is lifted at second order and closes as `1/B`.

</details>

### 9.2.3 Intermediate Fields: Exact Diagonalization

Between the two limits there is no small parameter, and the honest thing is to diagonalize. The matrix is only 6 × 6 for a `p` level, and it breaks into still smaller pieces.

#### Blocks of Fixed m_j

Both terms of `H = ξ L·S + μ_B B(L_z + 2S_z)` commute with `J_z = L_z + S_z`. The spin–orbit term commutes with all of `J`; the field term involves only `z`-components. So `m_j = m_l + m_s` is a good quantum number at *every* field strength, and `H` is block-diagonal in the product basis once the states are grouped by `m_j`. For `l = 1`:

- `m_j = 3/2`: one state, `|1, ↑⟩`;
- `m_j = ½`: two states, `|1, ↓⟩` and `|0, ↑⟩`;
- `m_j = −½`: two states, `|0, ↓⟩` and `|−1, ↑⟩`;
- `m_j = −3/2`: one state, `|−1, ↓⟩`.

The `1 × 1` blocks are already diagonal. Their energies are `ξ(1)(½) ± μ_B B(1 + 1)`, that is

    E(m_j = ±3/2) = ξ/2 ± 2μ_B B,

exactly linear in `B` at every field. These *stretched* states are pure `j = 3/2` at `B = 0` and pure `(m_l, m_s) = (±1, ±½)` at large `B`: the two descriptions agree for them, so nothing changes between the limits.

**Example 9.14** (Blocks of fixed m_j). The program lists the `m_j` of each product-basis state (the module orders `m` descending), finds the largest matrix element of `zeeman_hamiltonian` between different `m_j`, and checks the zero-field levels and the stretched states:

```text
--- Example 9.14: Blocks of fixed m_j
basis m_j: +1.5 +0.5 +0.5 -0.5 -0.5 -1.5
largest element between different m_j: 0.0e+00
B = 0 levels / xi: -1.0000 -1.0000 +0.5000 +0.5000 +0.5000 +0.5000
stretched states m_j = +-3/2: E = xi/2 +- 2 mu_B B exactly (checked at x = 0.3 and 2)
```

The zeros between blocks are exact, not small. At `B = 0` the levels are `−ξ` (twice, `2p₁/₂`) and `ξ/2` (four times, `2p₃/₂`), the eigenvalues of `L·S` from Example 9.6 times `ξ`.

#### The Levels Through the Crossover

In the `m_j = ½` block, with `x = μ_B B/ξ`, the diagonal elements are `ξ m_l m_s + μ_B B(m_l + 2m_s)`: `−ξ/2` for `|1, ↓⟩` and `xξ` for `|0, ↑⟩`. The off-diagonal element comes from `½L₊S₋`, which takes `|0, ↑⟩` to `√2 |1, ↓⟩`, so it is `ξ/√2`. The block is

    ξ [ −½     1/√2 ]
      [ 1/√2    x   ],

a two-level problem of exactly the kind solved in the first course (the quantum mechanics book, §7.4.2). Its eigenvalues are the mean of the diagonal plus or minus the root of the half-difference squared plus the coupling squared (Exercise 9.15 finishes the algebra). As `x` grows, the two levels approach each other's diagonal values but never cross: they belong to the same symmetry block, and levels of one block repel. This is the avoided crossing that Chapter 5 studies dynamically as the Landau–Zener problem.

**Example 9.15** (The six 2p levels through the crossover). The program diagonalizes the full matrix at four fields, from zero to five times `B*`, prints the levels in units of `ξ`, and compares with the weak-field formula at `0.2B*` and the strong-field formula at `5B*`. At every field it checks that the levels sum to zero (`H` is traceless) and that the `m_j = ½` closed form is among them:

```text
--- Example 9.15: The six 2p levels through the crossover
 B/B*     x     levels / xi
  0.0   0.00   -1.0000  -1.0000  +0.5000  +0.5000  +0.5000  +0.5000
  0.2   0.30   -1.1141  -0.9124  -0.1000  +0.3141  +0.7124  +1.1000
  1.0   1.50   -2.5000  -1.8660  -0.7247  -0.1340  +1.7247  +3.5000
  5.0   7.50  -14.5000  -7.5707  -0.5620  -0.4293  +7.5620 +15.5000
weak-field formula at 0.2 B*:  -1.1000  -0.9000  -0.1000  +0.3000  +0.7000  +1.1000
strong-field formula at 5 B*: -14.5000  -7.5000  -0.5000  -0.5000  +7.5000 +15.5000
```

At `0.2B*` the weak-field formula is already off by up to `0.014ξ` in the mixed states, while the stretched states (`−0.1` and `+1.1`) are exact. At `B*` the levels are nowhere near either formula, and at `5B*` the strong-field formula is good to about `0.07ξ`. The notebook draws all six levels as functions of `B`. The picture is a fan: straight lines for the stretched states, and pairs of curves that start with the Landé slopes, bend through the crossover, and straighten out with the Paschen–Back slopes.

#### Exercises

**Exercise 9.15.** Find the two levels of the `m_j = ½` block in closed form, check them at `x = 0`, and evaluate them at `B = B*` (`x = 3/2`).

<details><summary>Answer</summary>

The basis is `|m_l = 1, m_s = −½⟩, |0, +½⟩`, and `L·S = L_zS_z + ½(L₊S₋ + L₋S₊)`. The block is `ξ[[−½, 1/√2], [1/√2, x]]`, with mean `(x − ½)/2` and half-difference `(x + ½)/2`, so

    E/ξ = (x − ½)/2 ± √(((x + ½)/2)² + ½).

At `x = 0`: `−¼ ± √(1/16 + ½) = −¼ ± ¾`, that is `½` and `−1`, the `j = 3/2` and `j = ½` levels. At `x = 3/2`: `½ ± √(1 + ½) = ½ ± √(3/2)`, that is `1.724745ξ` and `−0.724745ξ`, which the program checks against the `m_j = ½` block of the diagonalized matrix.

</details>

**Exercise 9.16.** Do the same for the `m_j = −½` block. What simple substitution relates the two blocks?

<details><summary>Answer</summary>

The basis is `|0, −½⟩, |−1, +½⟩`, with diagonal elements `−xξ` and `−ξ/2` and the same coupling `ξ/√2`. The eigenvalues are `E/ξ = (−x − ½)/2 ± √(((x − ½)/2)² + ½)`: the `m_j = ½` result with `x → −x`, as reversing `B` must give, since reversing the field is the same as reversing every `m`. At `x = 3/2` they are `−1 ± √3/2`, that is `−0.133975ξ` and `−1.866025ξ`, matching the levels `−0.1340` and `−1.8660` of Example 9.15.

</details>

**Exercise 9.17.** Use the Hellmann–Feynman theorem to explain why the slope `dE/dB` of every level is bounded by `2μ_B` in magnitude, and why the stretched states always have the extreme slopes.

<details><summary>Answer</summary>

`dE/dB = μ_B⟨L_z + 2S_z⟩` in the normalized eigenstate. The operator `L_z + 2S_z` is diagonal in the product basis with eigenvalues `m_l + 2m_s ∈ {−2, −1, 0, 0, 1, 2}`, so any expectation value lies in `[−2, 2]`. The extreme values are reached only by the pure states `|±1, ±½⟩`, which are the stretched states, and they are eigenstates at every field. Every other level is a mixture within its block and has an intermediate slope that changes with `B`.

</details>

## 9.3 Atoms in an Electric Field

A uniform electric field `ℰ` along `z` adds the potential energy `eℰz` to the electron (its charge is `−e`, and the field's potential is `−ℰz`). This is the Stark effect. The first course treated it with degenerate perturbation theory (the quantum mechanics book, §11.3.2). This sub chapter revisits it with two new tools, an exact solution of the first-order equation and an honest sum over states, and then asks what fine structure and the Lamb shift do to the famous linear effect of `n = 2`. Throughout, the calculations use atomic units: lengths in `a₀`, energies in hartree, fields in `E_h/(e a₀) = 5.142 × 10¹¹ V/m`.

### 9.3.1 The Quadratic Stark Effect and the Polarizability

#### Parity Forbids a Linear Shift

The ground state is non-degenerate and has even parity. The operator `z` is odd under inversion `r → −r`, so `⟨1s|z|1s⟩ = −⟨1s|z|1s⟩ = 0`: there is no first-order shift. More generally, an atom in a non-degenerate state of definite parity has no permanent electric dipole moment. The shift starts at second order,

    ΔE = −½ α_d ℰ²,     α_d = 2 Σ_{k≠1s} |⟨k|z|1s⟩|² / (E_k − E_1s),

which defines the static dipole polarizability `α_d`. The field induces a dipole `α_dℰ` by mixing `p` states into the ground state, and the energy of an induced dipole is `−½α_dℰ²`, half of `−dℰ`, because the dipole grows as the field is turned on. Every term in the sum is positive (`E_k > E_1s`), so the ground state always moves down: second-order perturbation theory always lowers the ground state.

The sum runs over all `l = 1, m = 0` states, bound and unbound. Only `p` states contribute, because `z = r cos θ` and `cos θ Y₀₀ ∝ Y₁₀`. The module's `hydrogen_z_matrix_element(n1, l1, n2, l2)` returns `⟨n₁ l₁ 0|z|n₂ l₂ 0⟩` in `a₀` as the radial integral (by quadrature) times the angular factor `(l + 1)/√((2l + 1)(2l + 3))`, and returns zero unless `l₂ = l₁ ± 1`.

**Example 9.16** (Parity and the first matrix elements of z). The program evaluates the diagonal element, the `1s–2p₀` element, and the polarizability that the `2p₀` term alone would give (`E_2p − E_1s = 3/8` hartree):

```text
--- Example 9.16: Parity and the first matrix elements of z
<1s|z|1s> = 0.0 (selection rule l' = l +- 1)
<1s|z|2p0> = 0.74493554 a0   (128 sqrt2/243 = 0.74493554)
2p0 term alone: alpha = 2|<1s|z|2p0>|^2/(E_2p - E_1s) = 2.9596 a0^3
```

The largest single term gives `2.9596 a₀³`, about two thirds of the exact answer `9/2`. The rest is spread over infinitely many states, and evaluating it term by term is the hard way.

#### Dalgarno–Lewis: Second Order Without a Sum

Dalgarno and Lewis (1955) showed how to avoid the sum. Second-order perturbation theory needs only the first-order state `ψ₁`, which solves the inhomogeneous equation

    (H₀ − E₀) ψ₁ = −(z − ⟨z⟩) ψ₀ = −z ψ₀,

with `E₂ = ⟨ψ₀|z|ψ₁⟩` (per unit `eℰ`). Instead of expanding `ψ₁` in eigenstates, solve the differential equation directly. Try `ψ₁ = f(r) cos θ ψ₀` with `ψ₀ = e^{−r}/√π`. Then the equation becomes an ordinary differential equation for `f`, and the polynomial `f(r) = −(r + r²/2)` solves it exactly. With this,

    E₂ = ⟨ψ₀|z ψ₁⟩ = −⟨r cos²θ (r + r²/2)⟩ = −(1/3)⟨r² + r³/2⟩,
    α_d = −2E₂ = (2/3)(⟨r²⟩ + ⟨r³⟩/2) = (2/3)(3 + 15/4) = 9/2,

using `⟨cos²θ⟩ = 1/3`, `⟨r²⟩_1s = 3` and `⟨r³⟩_1s = 15/2`. In SI units `α_d = 4πε₀ · 4.5a₀³`. An analogy: the sum over states is like finding how a drumhead sags under a weight by adding up all its vibration modes, each weighted by its overlap with the load; Dalgarno–Lewis solves the static sagging equation directly. Both give the same shape, but the direct method needs no modes at all.

**Example 9.17** (Dalgarno–Lewis: the first-order state in closed form). The program applies the radial part of `H₀ − E₀` for `l = 1` (by finite differences) to `f(r) = −(r + r²/2)e^{−r}/√π`, compares with `−r e^{−r}/√π`, and computes the moments by quadrature:

```text
--- Example 9.17: Dalgarno-Lewis: the first-order state in closed form
(H0 - E0) psi1 = -z psi0 on 60 points in [0.2, 12] a0, to 1e-6: True
<r^2> = 3.000000, <r^3> = 7.500000;  alpha_d = (2/3)<r^2 + r^3/2> = 4.500000 a0^3
```

The equation is satisfied, and `α_d = 9/2` exactly. The first course's Example 11.18 found the same value by solving the radial equation numerically on a grid; here the solution is in closed form.

#### Bound States Are Not Enough

The sum over states remains instructive, because it shows where the polarizability comes from. Two ways to do the sum are compared here. The module's `polarizability_1s_pseudospectrum()` puts the atom in a box of radius 30 `a₀`, diagonalizes the finite-difference radial Hamiltonian for `l = 1` on 2000 points, and sums over all its eigenstates. In a box every state is discrete, including those that represent the ionized continuum: a *pseudo-spectrum*. The second way uses only the true bound `np` states, with the exact matrix elements (Bethe and Salpeter 1957)

    |⟨1s|r|np⟩|² = 2⁸ n⁷ (n − 1)^{2n−5} / (n + 1)^{2n+5}.

**Example 9.18** (The polarizability as a sum over a box spectrum).

```text
--- Example 9.18: The polarizability as a sum over a box spectrum
box r_max = 30 a0, 2000 points: alpha_d = 4.5008 a0^3 (exact 9/2)
lowest l = 1 box levels (hartree): -0.12500 -0.05547 -0.02591 0.00921  exact -1/2n^2: -0.12500 -0.05556 -0.03125 -0.02000
states with E < 0: 3, they give 3.5979;  E > 0 states give 0.9029
```

The box gives `4.5008`, with an `O(h²)` discretization error. Only three box states are bound: the `2p` level is exact, `3p` is slightly squeezed, and `4p`, whose orbit reaches `r ≈ 2n² = 32 a₀`, is crushed by the wall to `−0.026` hartree. Higher Rydberg states are pushed to positive energy and mixed into the discretized continuum. The split between "bound" and "continuum" depends on the box, but the total does not.

**Example 9.19** (Bound states alone are not enough). The program checks the closed form against quadrature for `n = 2, …, 8` and sums it to `n = 20000`. The oscillator strengths `f_n = (2/3)|⟨1s|r|np⟩|²(E_n − E_1s)` must sum to 1 over all states (the Thomas–Reiche–Kuhn sum rule, a consequence of `[z, p_z] = iħ`):

```text
--- Example 9.19: Bound states alone are not enough
 n   |<1s|r|np>|^2 formula   quadrature
 2     1.6647868719       1.6647868719
 3     0.2669677734       0.2669677734
 4     0.0927712936       0.0927712936
2p alone 2.9596; all bound p states 3.6633 = 81.4% of 9/2
oscillator strengths: bound 0.5650, continuum 0.4350 (sum rule: total 1)
```

All bound states together give only 81.4% of the polarizability. The other 19% comes from the continuum, which carries 43.5% of the oscillator strength. A sum over bound states alone is a classic error, and an easy one to make, since textbook tables list bound states. The continuum contributes less to `α_d` than to the sum rule because its energy denominators are larger.

#### Exercises

**Exercise 9.18.** Unsöld's approximation replaces every denominator `E_k − E_1s` by the smallest one, `3/8` hartree, and then uses completeness. Show that this gives an upper bound, evaluate it, and compare with the `2p`-only lower bound.

<details><summary>Answer</summary>

Each term `|z_k1|²/(E_k − E_1s)` is at most `|z_k1|²/(3/8)`, so `α_d ≤ (2/(3/8)) Σ_k |z_k1|² = (16/3)⟨1s|z²|1s⟩` by completeness (the `k = 1s` term vanishes). With `⟨z²⟩ = ⟨r²⟩/3 = 1`, the bound is `16/3 = 5.3333`. The `2p` term alone gives the lower bound `2.9596`, since all omitted terms are positive. The exact `4.5` lies between.

</details>

**Exercise 9.19.** Express `α_d` in SI units and as a polarizability volume `α_d/(4πε₀)` in Å³. How large is the ground-state shift, in Hz, at `ℰ = 10⁶ V/m` and at `10⁸ V/m`?

<details><summary>Answer</summary>

`α_d = 4πε₀ × 4.5a₀³ = 7.4195 × 10⁻⁴¹ C m²/V`, a volume of `0.6668 Å³`. The shift `−½α_dℰ²/h` is `−5.5987 × 10⁴ Hz` (56 kHz) at `10⁶ V/m` and `−5.5987 × 10⁸ Hz` (560 MHz) at `10⁸ V/m`. The same numbers follow in atomic units from `−½ · 4.5 (ℰ/5.1422 × 10¹¹ V/m)²` hartree. Even a strong laboratory field moves the ground state by a part in `10¹⁰` of its binding energy.

</details>

**Exercise 9.20.** Run `polarizability_1s_pseudospectrum(n_grid=1000)` and compare its error with the default 2000-point result. What does the ratio tell you?

<details><summary>Answer</summary>

The 1000-point box gives `4.50307` and the 2000-point box `4.50077`, errors of `0.00307` and `0.00077`. Their ratio is `4.00`: halving the grid spacing divides the error by four, the signature of the `O(h²)` three-point second derivative. Richardson extrapolation, `(4 × 4.50077 − 4.50307)/3`, removes most of it.

</details>

### 9.3.2 The Linear Stark Effect of n = 2

#### Degeneracy Turns Second Order into First

In the non-relativistic atom, `2s` and `2p₀` have the same energy and opposite parity, and `z` connects them. Degenerate perturbation theory diagonalizes `z` within the `n = 2` manifold. The radial integral is

    ∫₀^∞ R₂₀ R₂₁ r³ dr = (1/(4√3)) ∫₀^∞ (1 − r/2) r⁴ e^{−r} dr = (1/(4√3))(4! − 5!/2) = −3√3,

and the angular factor is `⟨Y₀₀|cos θ|Y₁₀⟩ = 1/√3`, so `⟨2s|z|2p₀⟩ = −3a₀`. The states `(2s ± 2p₀)/√2` shift by `∓3eℰa₀`, linearly in the field. They carry a permanent dipole moment of `3ea₀`: the field does not create the dipole, it selects the degenerate mixtures that already have one. A compass needle is the right picture. A non-degenerate atom is like an unmagnetized needle that must first be magnetized by the field (energy quadratic in the field); a degenerate one is like a magnetized needle that only has to turn (energy linear).

**Example 9.20** (The linear Stark effect of n = 2). The program checks the radial integral and matrix element, converts `3eℰa₀` to frequency at `10⁵ V/m`, and diagonalizes the `2 × 2` matrix of `z`:

```text
--- Example 9.20: The linear Stark effect of n = 2
radial integral -5.196152 a0 (-3 sqrt3 = -5.196152), angular 1/sqrt3; <2s|z|2p0> = -3.000000 a0
3 e F a0 at F = 1e5 V/m: 3.8386 GHz
eigenvalues of z in (2s, 2p0): -3.0000, +3.0000;  lower state (-0.7071, -0.7071)
```

At `10⁵ V/m` the outer states move by `±3.8386 GHz`. The lower one, `(2s + 2p₀)/√2` up to an overall sign, has its charge displaced to `⟨z⟩ = −3a₀`, below the nucleus. The `2p±1` states do not move at first order.

#### Fine Structure and the Lamb Shift Get in the Way

The argument used the degeneracy of `2s` and `2p₀`. Real hydrogen is not degenerate. The `2s₁/₂` level lies `1057.8 MHz` above `2p₁/₂` (the Lamb shift of §9.4.2), and `2p₃/₂` lies `10.95 GHz` above both. The linear effect requires the Stark coupling to dominate these gaps.

To see what happens, work in the fine-structure basis. The field conserves `m_j`, so take the `m_j = ½` block, which contains `2s₁/₂`, `2p₁/₂` and `2p₃/₂`. Each `p` state is a Clebsch–Gordan combination of `|m_l⟩|m_s⟩` (Chapter 3), and `z` connects `2s, ↑` only to `2p₀, ↑`. The matrix elements are therefore `−3a₀` times the Clebsch–Gordan coefficient of `|m_l = 0, ↑⟩`:

    ⟨2s₁/₂|z|2p₁/₂⟩ = −3a₀ · (−1/√3) = √3 a₀,     ⟨2s₁/₂|z|2p₃/₂⟩ = −3a₀ · √(2/3) = −√6 a₀.

**Example 9.21** (Fine structure and the Lamb shift tame the linear effect). The program builds the `3 × 3` Hamiltonian, in MHz relative to `2p₁/₂`, with diagonal `(1057.845, 0, 10949.3)` and the couplings above times `eℰa₀/h`, using `clebsch_gordan` from the module. It diagonalizes at five fields:

```text
--- Example 9.21: Fine structure and the Lamb shift tame the linear effect
<2s1/2|z|2p1/2> = +1.732051 a0 (sqrt3),  <2s1/2|z|2p3/2> = -2.449490 a0 (-sqrt6)
3 e F a0 = h x 1057.8 MHz at F = 2.76e+04 V/m
 F (V/m)    levels of the m_j = 1/2 block (MHz from 2p1/2)
    1e+03         -0.464    +1058.210   +10949.383
    1e+04        -44.904    +1092.824   +10959.210
 2.76e+04       -290.881    +1273.618   +11024.392
    1e+05      -2069.767    +2184.962   +11891.933
    1e+06     -34655.449    +3604.018   +43058.560
 F (V/m)    lower pair half gap  sqrt3 eFa0/h    outer half spread  3eFa0/h   (MHz)
    1e+03        529.337         22.162        5474.924       38.386
    1e+04        568.864        221.624        5502.057      383.863
 2.76e+04        782.249        610.747        5657.636     1057.845
    1e+05       2127.365       2216.237        6980.850     3838.634
    1e+06      19129.733      22162.366       38857.004    38386.344
at 1e3 V/m the 2s level moves +0.3648 MHz; second order predicts +0.3650 MHz
3 e F a0 = h x 10.949 GHz (the fine structure) at F = 2.85e+05 V/m
```

Three regimes appear. At `10³ V/m` the shifts are quadratic: `2s₁/₂` moves by `+0.365 MHz`, as second-order theory predicts (pushed up by `2p₁/₂` below it and slightly down by `2p₃/₂` above). Around `2.76 × 10⁴ V/m`, where `3eℰa₀` equals the Lamb shift, the `2s₁/₂–2p₁/₂` pair crosses over. By `10⁵ V/m` the pair splits linearly, but with `±√3 eℰa₀`, not `±3eℰa₀`: the `2p₃/₂` admixture is still frozen out by the fine structure. Only well above `2.85 × 10⁵ V/m`, where `3eℰa₀` exceeds the fine structure, does the full non-relativistic `±3eℰa₀` return; at `10⁶ V/m` the outer half spread is within 1.2% of it.

So the linear Stark effect of the textbook is the strong-field limit of a three-level problem, exactly as the Paschen–Back effect was the strong-field limit of the Zeeman problem. In both cases the field must beat the internal splittings before the simple formula holds.

#### Exercises

**Exercise 9.21.** Verify the radial integral `−3√3` by hand from `R₂₀ = (1/√2)(1 − r/2)e^{−r/2}` and `R₂₁ = r e^{−r/2}/(2√6)`, and the shift `3eℰa₀/h = 3.8386 GHz` at `10⁵ V/m` from SI constants.

<details><summary>Answer</summary>

`R₂₀R₂₁ r³ = (1/(2√12))(1 − r/2) r⁴ e^{−r}`, and `1/(2√12) = 1/(4√3)`. With `∫r⁴e^{−r}dr = 24` and `∫r⁵e^{−r}dr = 120`, the integral is `(24 − 60)/(4√3) = −9/√3 = −3√3`. Then `3eℰa₀/h = 3 × 1.602 × 10⁻¹⁹ C × 10⁵ V/m × 5.2918 × 10⁻¹¹ m / 6.626 × 10⁻³⁴ J s = 3.8386 × 10⁹ Hz`.

</details>

**Exercise 9.22.** Check that `|⟨2s₁/₂|z|2p₁/₂⟩|² + |⟨2s₁/₂|z|2p₃/₂⟩|² = 9a₀²`, and explain why this must be so. Then estimate the crossover fields from the Lamb shift and from the fine structure.

<details><summary>Answer</summary>

`3 + 6 = 9`. The `2p₁/₂` and `2p₃/₂` states with `m_j = ½` span the same space as `|2p₀, ↑⟩` and `|2p₁, ↓⟩`, and `z|2s, ↑⟩` has a component only along `|2p₀, ↑⟩`, of size 3. A change of orthonormal basis preserves the squared length, so the squares must add to 9. Setting `3eℰa₀` equal to `h × 1057.8 MHz` gives `ℰ = 2.76 × 10⁴ V/m`, and to `h × 10.949 GHz` gives `2.85 × 10⁵ V/m`. Between these the `2s₁/₂–2p₁/₂` pair splits linearly as `±√3 eℰa₀` (Example 9.21).

</details>

**Exercise 9.23.** Express the permanent dipole moment `3ea₀` of the Stark states in debye (`1 D = 10⁻²¹/c C m`). How large is `3eℰa₀/h` at `10⁶ V/m`, and which regime of Example 9.21 does that field belong to?

<details><summary>Answer</summary>

`3ea₀ = 2.54 × 10⁻²⁹ C m = 7.625 D`, about four times the dipole moment of a water molecule. At `10⁶ V/m`, `3eℰa₀/h = 38.386 GHz`, more than three times the `2p` fine structure, so the field is in the fully linear regime, and the outer levels of the `m_j = ½` block are within about 1% of `±3eℰa₀` from the centre.

</details>

## 9.4 Hyperfine Structure and the Lamb Shift

The last two corrections are the smallest, and each opened a field. The proton's magnetic moment splits the ground state by 1420 MHz, the 21 cm line of radio astronomy. The Lamb shift separates two levels that Dirac's theory makes exactly degenerate, and its explanation was the first triumph of quantum electrodynamics.

### 9.4.1 The Proton's Magnet and the 21 cm Line

#### A Second, Weaker Magnet

The proton has spin `I = ½` and a magnetic moment `μ_p = g_p μ_N I/ħ`, where `μ_N = eħ/2m_p` is the nuclear magneton and `g_p = 5.5857` is the proton's `g`-factor (far from 2, because the proton is a composite of quarks). The nuclear magneton is smaller than the Bohr magneton by the mass ratio `m_e/m_p`, so the proton's magnet is about 650 times weaker than the electron's. That mass ratio is the factor `m/M` in the table of §9.1.1.

**Example 9.22** (The proton's magnet). The program checks the magneton ratio and `μ_p = (g_p/2)μ_N` against CODATA, and compares the ground-state hyperfine splitting derived below with the `2p` fine structure:

```text
--- Example 9.22: The proton's magnet
mu_N/mu_B = 5.446170e-04 = m_e/m_p = 1/1836.153
g_p = 5.5856947: mu_p = (g_p/2) mu_N = 2.792847 mu_N
1s hyperfine / 2p fine structure = (4/3) g_p (m_e/m_p) x 32 = 0.1298
```

The proton's moment is `2.79 μ_N`. Despite the factor `1/1836`, the `1s` hyperfine splitting is 13% of the `2p` fine structure, because the ground state has a large density at the nucleus and the large `g_p` helps.

#### Total Spin F and the Contact Term

A magnetic dipole `μ_p` at the origin produces the familiar dipole field outside it and, in addition, a contact field `(2μ₀/3) μ_p δ³(r)` at its own position (the field inside a uniformly magnetized sphere, shrunk to a point). The electron's spin moment `μ_e = −g_e μ_B S/ħ` has energy `−μ_e·B` in this field. In an `s` state two of the three couplings vanish: the orbital moment is zero (`l = 0`), and the dipole–dipole term averages to zero over a spherical charge cloud. Only the *Fermi contact term* survives:

    H_hf = (2μ₀/3) g_e μ_B g_p μ_N (S·I/ħ²) δ³(r).

The operator `S·I` is diagonalized by the total spin `F = S + I`, exactly as `L·S` was diagonalized by `J`: `S·I = ½(F² − S² − I²) = ½[F(F+1) − 3/2]ħ²`. Two spins ½ give `F = 1` (three states) and `F = 0` (one state).

**Example 9.23** (S·I and the total spin F). The program builds `S·I` and `F²` on the four-dimensional space of two spins ½ with the module's `kron` and Pauli matrices:

```text
--- Example 9.23: S.I and the total spin F
eigenvalues of S.I (hbar^2): -0.7500 +0.2500 +0.2500 +0.2500
eigenvalues of F^2 (hbar^2): +0.0000 +2.0000 +2.0000 +2.0000
```

The singlet `F = 0` sits at `−¾`, the triplet `F = 1` at `+¼`, a gap of exactly `1` in units of `ħ²`. Since the coefficient of `S·I` is positive, the triplet lies higher. The electron's moment is antiparallel to its spin, so in the triplet the two moments are antiparallel at the contact point, the higher-energy arrangement for the contact field.

#### The 21 cm Line

Taking the expectation value with `|ψ_ns(0)|² = 1/(πn³a₀³)` and the gap of 1 in `S·I`, and writing everything in terms of `α`, gives

    ΔE = (4/3) g_p (m_e/m_p) α⁴ m_e c² / n³        (g_e = 2).

Three refinements follow. The density at the nucleus scales as the cube of the reduced mass, which multiplies `ΔE` by `(1 + m_e/m_p)⁻³`. The electron's `g`-factor is `g_e = 2(1 + a_e)`, with the anomalous moment `a_e ≈ α/2π`, which multiplies `ΔE` by `1 + a_e`. The module function `hydrogen_hyperfine_frequency(n, reduced_mass, anomaly)` returns the frequency in Hz with or without each factor.

**Example 9.24** (The 21 cm line from g_p and α). The program builds the line step by step, checks the bare formula against the contact term evaluated in SI (with `μ₀`, `μ_B`, `μ_N` and `a₀`), and compares with the measured frequency:

```text
--- Example 9.24: The 21 cm line from g_p and alpha
bare (4/3) g_p (m_e/m_p) alpha^4 mc^2/h = 1421.160 MHz
x (1 + m_e/m_p)^-3                      = 1418.840 MHz
x (1 + a_e), a_e = 1.159652e-03       = 1420.485 MHz
measured 1420.405751768 MHz: ratio 1.000056;  wavelength 21.105 cm (measured 21.106 cm)
1s Breit factor (3/2) alpha^2 = 79.9 ppm
```

From two constants, `g_p` and `α`, and two simple factors, the prediction is `1420.485 MHz`, 56 ppm above the measured value, one of the most precisely measured numbers in physics. The remainder is a sum of smaller effects that partly cancel: the relativistic (Breit) correction, `+79.9 ppm` for `1s`, higher-order QED corrections of order `α²`, recoil, and the proton's finite size and internal structure. The last are why theory cannot yet match the measurement's twelve digits.

The transition `F = 1 → 0` emits a photon of wavelength 21.1 cm. Ewen and Purcell (1951) first detected it from the interstellar hydrogen of the Galaxy. It is the radio astronomer's tracer of neutral hydrogen: the Doppler shifts of the line map the rotation of the Milky Way and, through the rotation curves of other galaxies, gave some of the first evidence for dark matter.

#### Exercises

**Exercise 9.24.** Predict the `2s` hyperfine frequency from the measured 21 cm line. The measured value is `177.556834 MHz`. Account for the difference.

<details><summary>Answer</summary>

`|ψ_ns(0)|² ∝ 1/n³`, so `f(2s) = 1420.405751768/8 = 177.551 MHz`. The measured value is higher by 34.4 ppm. Most of the difference is the relativistic Breit factor `1 + (Zα)²c_n`, with `c_1 = 3/2` and `c_2 = 17/8`. The 21 cm measurement already contains the `1s` factor, so scaling it by `1/8` leaves the ratio `1 + (17/8 − 3/2)α² = 1 + (5/8)α²`, which is 33.3 ppm. QED and nuclear-structure corrections scale almost exactly as `1/n³` and cancel in this comparison, which is why the `2s`/`1s` ratio is a sharp test of bound-state QED.

</details>

**Exercise 9.25.** The 21 cm transition is a magnetic-dipole transition with `|⟨F = 0|μ_z|F = 1, m_F = 0⟩| = μ_B`. Its rate is `A = μ₀ω³|μ|²/(3πħc³)`, the electric-dipole formula of Chapter 4 with `e²|d|²/ε₀` replaced by `μ₀|μ|²`. Evaluate `A` and the lifetime. How can the line be seen at all?

<details><summary>Answer</summary>

With `ω = 2π × 1420.406 MHz`, `A = 2.8689 × 10⁻¹⁵ s⁻¹`, a lifetime of 11.0 million years. The program checks that the module's `spontaneous_emission_rate(ω, d)` with the effective dipole length `d = μ_B/(ec)` gives the same rate. The line is visible because the Galaxy contains about `10⁶⁷` hydrogen atoms along typical lines of sight in enormous columns, and collisions keep the upper level populated (in the ratio 3 : 1 of the statistical weights). Each atom emits almost never; the Galaxy emits all the time.

</details>

**Exercise 9.26.** Muonium is a bound state of a positive muon and an electron. Apply the hyperfine formula with the proton replaced by the muon (`g_μ = 2.0023318`, `m_e/m_μ = 1/206.7683`), including the reduced mass and `1 + a_e`. The measured splitting is `4463.302 MHz`.

<details><summary>Answer</summary>

`ΔE = (4/3) g_μ (m_e/m_μ) α⁴mc² (1 + m_e/m_μ)⁻³ (1 + a_e)`, which gives `4464.2 MHz`, 202 ppm above the measurement. The muon's larger magnetic moment (its `g`-factor is near 2 but its mass is only 207 electron masses) makes the splitting more than three times the hydrogen one. The 202 ppm discrepancy is larger than hydrogen's 56 ppm because recoil corrections grow with `m_e/m_μ`, which is nine times `m_e/m_p`. Muonium has no nuclear structure to worry about, so it is a cleaner test of QED than hydrogen.

</details>

### 9.4.2 The Lamb Shift

#### The Degeneracy Dirac Could Not Break

Dirac's energies depend on `n` and `j` only, to all orders in `Zα` (§9.1.3). So `2s₁/₂` and `2p₁/₂` are exactly degenerate in Dirac's theory, and the fine-structure formula inherits the degeneracy. Lamb and Retherford (1947) tested it with the microwave technology developed for radar. They prepared a beam of metastable `2s` atoms, drove transitions to `2p` with microwaves in a magnetic field, and detected the loss of metastable atoms. The `2s₁/₂` level was higher than `2p₁/₂` by about 1000 MHz; the modern value is `1057.8 MHz`.

**Example 9.25** (The degeneracy Dirac could not break). The program evaluates the exact Dirac energy for `n = 2, j = ½` and expresses the measured Lamb shift in energy units:

```text
--- Example 9.25: The degeneracy Dirac could not break
Dirac: E(2s1/2) = E(2p1/2) = mc^2 -3.4014799 eV (depends on n and j only)
measured 2s1/2 - 2p1/2 = 1057.845 MHz = 4.3749 micro-eV
ratio to the 2p fine-structure splitting: 0.0966
```

The Lamb shift is about a tenth of the fine structure, `4.37 µeV`, and of order `α` times it, as the table of §9.1.1 anticipated. It is not a relativistic correction to Dirac's equation: no term in the `Zα` expansion of a single-electron equation can distinguish `2s₁/₂` from `2p₁/₂`. Something outside the one-electron theory is at work.

#### Bethe's Estimate

Bethe (1947) found it on a train ride back from the Shelter Island conference where Lamb reported his result. The electron interacts with the quantized electromagnetic field even when no photons are present. In the vacuum the field still fluctuates, with zero-point energy `ħω/2` in every mode, just as an oscillator in its ground state still has a spread of positions. These fluctuations jiggle the electron, so it samples the Coulomb potential over a small region, much like the Darwin smearing of §9.1.2 but caused by the field rather than by relativity (Welton 1948 made this picture quantitative). Smearing raises the energy of `s` states, which have weight at the singular point, and barely affects `p` states. A boat on a choppy sea is a good picture: it rides the same average water level but feels the swell, and the swell matters most where the seabed (the potential) changes fastest.

Bethe computed the self-energy shift non-relativistically, subtracted the free electron's self-energy (mass renormalization), and cut off the remaining logarithmically divergent integral at photon energies of order `mc²`, where his non-relativistic treatment ends. The result for `s` states, with the later relativistic constants, is

    ΔE(nS) = (4α⁵mc²/(3πn³)) [ln(α⁻²) − ln(k₀/Ry) + 19/30].

The logarithm `ln(α⁻²) = ln(mc²/Ry) + ln 2` comes from photon energies between the atomic scale and `mc²`. The *Bethe logarithm* `ln(k₀/Ry)` is an average excitation energy of the atom, weighted by the dipole matrix elements, and must be computed numerically; for `2S` it is `2.8118`. The constant `19/30 = 5/6 − 1/5` collects the relativistic self-energy (`5/6 = 11/24 + 3/8`, where the `3/8` comes from the anomalous magnetic moment) and the vacuum polarization of Uehling (`−1/5`), which makes the potential slightly stronger at short distances and *lowers* `s` levels. The module evaluates the formula in `lamb_shift_s_leading(n, bethe_log)`.

**Example 9.26** (Bethe's estimate of the 2S Lamb shift).

```text
--- Example 9.26: Bethe's estimate of the 2S Lamb shift
ln(1/alpha^2) = 9.8405, ln(k0/Ry) = 2.8118, 19/30 = 0.6333; bracket 7.6621
k0 = exp(2.8118) Ry = 16.639 Ry = 226.4 eV
4 alpha^5 mc^2/(3 pi n^3) = 135.644 MHz;  shift 1039.3 MHz
measured 1057.845 MHz: estimate is -1.8%
```

The average excitation energy `k₀` is `16.6 Ry`, deep in the continuum: the virtual transitions that matter most go to ionized states, the same lesson as the polarizability of Example 9.19. The leading-order shift of `2s₁/₂` is `1039.3 MHz`, 1.8% below the measured `2s₁/₂–2p₁/₂` splitting. Most of the difference is the shift of `2p₁/₂` itself, which is small and negative (its Bethe logarithm term, with no density at the nucleus, gives about `−13 MHz`); the rest is higher orders in `Zα` and `α` and the reduced mass.

Bethe's calculation showed that the infinities of the theory, once absorbed into the observed mass and charge, leave finite and correct predictions. That idea, renormalization, is the subject of a course in quantum field theory, and it was born in this one number.

#### Exercises

**Exercise 9.27.** The Bethe logarithm of `1S` is `ln(k₀/Ry) = 2.984128556`. Estimate the leading-order `1S` Lamb shift. By what factor does it exceed the `2S` estimate, and why is it not exactly 8?

<details><summary>Answer</summary>

`lamb_shift_s_leading(1, 2.984128556)` gives `8127 MHz`, 7.820 times the `2S` estimate. The prefactor scales as `1/n³`, which gives 8, but the bracket is `9.8405 − 2.9841 + 0.6333 = 7.4897` for `1S` against `7.6621` for `2S`, because the `1S` average excitation energy is larger. The measured `1S` Lamb shift is about 8.17 GHz; as for `2S`, the leading-order formula is about 1–2% low.

</details>

**Exercise 9.28.** Why is the Lamb shift of `p` states so much smaller than that of `s` states? Why does the shift appear first in hydrogen as a splitting of `2s₁/₂` and `2p₁/₂`, and not of `2p₁/₂` and `2p₃/₂`?

<details><summary>Answer</summary>

The dominant part of the shift is proportional to `|ψ(0)|²`, the smearing picture: only `s` states have density at the nucleus. For `p` states the shift comes from the Bethe logarithm term alone (and a small anomalous-moment contribution to the spin–orbit coupling), which is ten to a hundred times smaller. The `2p₁/₂–2p₃/₂` interval is dominated by the 10.95 GHz fine structure, and a radiative correction of a few MHz to it is invisible without a reference. The `2s₁/₂–2p₁/₂` pair is degenerate in the Dirac theory, so any splitting at all is a direct, uncontaminated measurement of the radiative shift.

</details>

## Further reading

- H. A. Bethe and E. E. Salpeter, *Quantum Mechanics of One- and Two-Electron Atoms*, Springer, 1957.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- W. E. Lamb and R. C. Retherford, *Fine Structure of the Hydrogen Atom by a Microwave Method*, Physical Review, 1947.
- H. A. Bethe, *The Electromagnetic Shift of Energy Levels*, Physical Review, 1947.
- T. A. Welton, *Some Observable Effects of the Quantum-Mechanical Fluctuations of the Electromagnetic Field*, Physical Review, 1948.
- H. I. Ewen and E. M. Purcell, *Observation of a Line in the Galactic Radio Spectrum*, Nature, 1951.
- A. Dalgarno and J. T. Lewis, *The Exact Calculation of Long-Range Forces between Atoms by Perturbation Theory*, Proceedings of the Royal Society A, 1955.
