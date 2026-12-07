## 3.4 The Vacuum Energy and the Casimir Effect

The Hamiltonian of §3.2.2 contains the constant `∫ d³p/(2π)³ ½E_p[a_p, a_p†]`, the zero-point energy of every mode added up. This sub chapter shows that it is infinite, why that harms nothing measured without gravity, and how the same divergent sum yields a finite, physical force.

### 3.4.1 The Infinite Zero-Point Energy and Normal Ordering

Each of infinitely many oscillators contributes `½ω`.

#### The Vacuum Energy Diverges

The commutator `[a_p, a_p†] = (2π)³δ³(0)` is infinite, but in a box it has a meaning: `V δ_pq → (2π)³δ³(p − q)` from §3.2.1 gives `(2π)³δ³(0) = V`. So

    E₀ = V ∫ d³p/(2π)³ ½E_p,

an energy density times the volume, which is what one expects of a uniform vacuum. The density diverges at large `p`. With a momentum cutoff `|p| < Λ` and `m = 0`, it is `(1/2π²)∫_0^Λ p²·½p dp = Λ⁴/(16π²)`. A divergence at large momentum, that is, at short distance, is called *ultraviolet*. The cutoff `Λ` stands for the scale where the theory stops being trusted, much as the lattice spacing `a` did for the chain.

**Example 3.16** (Vacuum energy density with a momentum cutoff). The program integrates the density `ρ(Λ, m) = ∫_{|p|<Λ} d³p/(2π)³ ½E_p` numerically and compares it with its closed form, `ρ = [Λ(2Λ² + m²)√(Λ² + m²) − m⁴ asinh(Λ/m)]/(32π²)`. It also computes the vacuum energy density of the one-dimensional massless lattice, `½∫_{−π/a}^{π/a} (dk/2π)(2/a)|sin(ka/2)|`:

```text
--- Example 3.16: Vacuum energy density with a momentum cutoff
  rho(Lambda, m) = int_{|p|<Lambda} d^3p/(2 pi)^3 E_p/2
    Lambda   m   numeric        closed form    rho/(Lambda^4/16 pi^2)
         1    0   6.332574e-03   6.332574e-03   1.00000000
        10    1   6.395030e+01   6.395030e+01   1.00986259
       100    1   6.333207e+05   6.333207e+05   1.00009997
  1D massless lattice, a = 1: (1/2) int_BZ dk/(2 pi) omega(k) = 0.63661977;  2/pi = 0.63661977
```

The density grows as `Λ⁴/(16π²)`, with a correction `m²Λ²/(16π²)`, the `1 + m²/Λ²` of the last column: the leading divergence comes from short wavelengths, where the mass is irrelevant. On the lattice the density is `2/(πa²)`, finite for any `a`; it returns in §3.4.3.

#### Normal Ordering

Without gravity, experiments measure only energy differences: the energy carried off by a particle, the work done moving a wall. A kitchen scale with a bowl on it can be *tared* before the flour goes in, so that it reads the flour alone. *Normal ordering* is the tare of quantum field theory: the normal-ordered product `:…:` moves every `a†` to the left of every `a`, as if they commuted, so `:a_pa_q†: = a_q†a_p`. Then

    :H: = ∫ d³p/(2π)³ E_p a_p†a_p,        :H:|0⟩ = 0,

and all energies are measured from the vacuum. Any normal-ordered product has zero vacuum expectation value, since `a` acts first on the right and `a†` on the left. In [§5.2.1](05-feynman-diagrams.md#521-normal-ordering-and-contractions) normal ordering becomes half of Wick's theorem.

**Example 3.17** (What normal ordering subtracts). In a six-level truncation with `ω = 1`, the program compares the symmetric ordering `½(aa† + a†a)`, which is what the classical `½(p² + q²)` becomes, with its normal-ordered form `a†a`:

```text
--- Example 3.17: What normal ordering subtracts
nmax = 6, omega = 1
diag (1/2)(a a+ + a+ a) = 0.5 1.5 2.5 3.5 4.5 2.5
diag :same: = a+ a      = 0.0 1.0 2.0 3.0 4.0 5.0
difference              = 0.5 0.5 0.5 0.5 0.5 −2.5
```

On every correctly kept level, normal ordering subtracts exactly `½ω`; the `−2.5` on top is the sawn-off rung of Example 3.1. For the field the subtraction is `½E_p` per mode, the infinite `E₀`.

Is discarding an infinite constant legitimate? For the free field's dynamics, yes: a constant in `H` changes no equation of motion and no energy difference. It is not harmless in two places. Gravity couples to all energy, so a vacuum energy density acts as a cosmological constant, and the cutoff estimate is wrong by about 120 orders of magnitude (Exercise 3.20). And the zero-point energy depends on the boundary conditions: when a boundary moves, the change in `E₀` is an energy difference, and no tare removes it.

#### Exercises

**Exercise 3.20.** Take `Λ` equal to the Planck mass `M_Pl = √(ħc/G)c² ≈ 1.22 × 10¹⁹ GeV`, and compare `Λ⁴/(16π²)` with the observed dark-energy density, `ρ_Λ = Ω_Λ·3H₀²c²/(8πG)` with `H₀ = 67.4 km s⁻¹ Mpc⁻¹` and `Ω_Λ = 0.685`. Use `(ħc)³` to convert J/m³ to GeV⁴.

<details><summary>Answer</summary>

`ρ_Λ = 5.253 × 10⁻¹⁰ J/m³ = (2.24 meV)⁴`, `M_Pl = 1.2209 × 10¹⁹ GeV` and `M_Pl⁴/(16π²) = 1.41 × 10⁷⁴ GeV⁴`: a ratio of `10^{120.7}`. Either the estimate means nothing for gravity, or something cancels the vacuum energy to 120 digits. This is the cosmological-constant problem.

</details>

**Exercise 3.21.** Show that `⟨0|φ(x)²|0⟩ = ∫ d³p/(2π)³ 1/(2E_p)`, and that with a cutoff it grows like `Λ²/(8π²)`. What is `⟨0|:φ(x)²:|0⟩`?

<details><summary>Answer</summary>

Set `x = y` in Exercise 3.14. For `m = 0`, `(1/2π²)∫_0^Λ p²/(2p) dp = Λ²/(8π²)`, a quadratic divergence, which normal ordering removes: `⟨0|:φ²:|0⟩ = 0`. A product of fields at one point needs such a subtraction to be defined.

</details>

**Exercise 3.22.** Why can normal ordering not remove the Casimir energy of the next section?

<details><summary>Answer</summary>

Normal ordering subtracts `½ω` for each mode of a *given* set. Moving a wall changes the set, so the amount subtracted would depend on `L`, which is no longer a shift of the zero of energy. The physical question is how `½Σω` changes with `L`, independent of how the divergence is handled.

</details>

### 3.4.2 The Casimir Energy in One Dimension

Casimir (1948) predicted that two uncharged conducting plates in vacuum attract, because they change the zero-point energy of the electromagnetic field between them. A massless scalar between two points contains all the logic, and every step can be checked.

#### Modes Between Two Points and an Exponential Cutoff

A massless field with `φ = 0` at `x = 0` and `x = L` has standing waves `sin(nπx/L)`, `ω_n = nπ/L`, like the notes of a clamped guitar string. The zero-point energy `½Σ_n nπ/L` diverges. To *regulate* it, multiply each term by a factor that is 1 at low frequency and suppresses high ones; with `e^{−εω_n}` the sum is geometric. With `t = επ/L`,

    E(L, ε) = (π/2L) Σ_n n e^{−nt} = (π/2L) e^t/(e^t − 1)².

The second step uses `Σ_n n xⁿ = x/(1 − x)²` with `x = e^{−t}`. For small `t` the Laurent expansion of `e^t/(e^t − 1)²` is `1/t² − 1/12 + t²/240 − t⁴/6048 + …`, so

    E(L, ε) = L/(2πε²) − π/(24L) + O(ε²).

The first term diverges as `ε → 0` but is a density `1/(2πε²)` times `L`, the analogue of `Λ⁴/(16π²)`. The second, `E_Cas = −π/(24L)`, is finite and independent of `ε`, and gives `F = −dE_Cas/dL = −π/(24L²)`: the walls attract. The module sums term by term in `casimir_cutoff_energy(length, eps)`; `casimir_cutoff_finite_part` subtracts `L/(2πε²)`.

**Example 3.18** (The 1D Casimir energy with an exponential cutoff). At `L = 1`:

```text
--- Example 3.18: The 1D Casimir energy with an exponential cutoff
  L = 1: E(eps) = (1/2) sum (n pi/L) e^{-eps n pi/L}
      eps        E(eps)          L/(2 pi eps^2)    E - L/(2 pi eps^2)   -pi/24 + (pi/2)(t^2/240 - t^4/6048)
     0.100       15.785238        15.915494      -0.13025625          -0.13025626
     0.010     1591.418538      1591.549431      -0.13089323          -0.13089323
     0.001   159154.812192    159154.943092      -0.13089963          -0.13089963
  -pi/24 = -0.13089969
```

The energy grows a hundredfold per tenfold decrease of `ε`, nearly all bulk. The rest converges to `−π/24 = −0.1309` and matches the series through `t⁴` (at `ε = 0.1` the omitted `t⁶` term moves the last digit).

#### Why the Divergent Term Exerts No Force

The bulk term alone would push the walls apart with an infinite force. It does not act, because the field also lives *outside*, and pushes back with the same energy density. Take a piston in a closed cylinder of length `L_tot`, with the partition at `L_1`: the bulk energy `(L_1 + L_2)/(2πε²) = L_tot/(2πε²)` does not depend on `L_1`, and only the finite parts do:

    E_piston = −(π/24)(1/L_1 + 1/L_2),        F = −∂E/∂L_1 = −(π/24)(1/L_1² − 1/L_2²).

**Example 3.19** (A piston: the bulk term exerts no force). With `L_tot = 10` and `ε = 0.01`, the program sums both chambers with `casimir_cutoff_energy`, subtracts `L_tot/(2πε²)`, and differentiates numerically:

```text
--- Example 3.19: A piston: the bulk term exerts no force
  box of total length 10, partition at L1, eps = 0.01:  E(L1) + E(L - L1) - L/(2 pi eps^2)
     L1     regulated sum      -pi/24 (1/L1 + 1/L2)     force, numeric    -(pi/24)(1/L1^2 - 1/L2^2)
     2.0     -0.08181149          -0.08181231            -0.030678          -0.030680
     3.0     -0.06233293          -0.06233319            -0.011873          -0.011873
     4.0     -0.05454141          -0.05454154            -0.004545          -0.004545
     5.0     -0.05235977          -0.05235988            +0.000000          +0.000000
```

The regulated energy follows the finite formula, up to the `t²/240` term. The force pulls the partition toward the nearer end. Each chamber's zero-point energy is infinite, yet what moves the partition is finite and regulator-free. The force comes from the modes *missing* between close walls: long wavelengths that fit outside but not inside.

#### Zeta-Function Regularization

There is a one-line shortcut. The *Riemann zeta function* `ζ(s) = Σ_n n^{−s}` converges for `s > 1` and has a unique analytic continuation to the rest of the complex plane, with `ζ(−1) = −B₂/2 = −1/12`, where `B₂ = 1/6` is a Bernoulli number. Replacing the divergent `Σn` by `ζ(−1)`,

    ½Σ_n nπ/L → (π/2L)ζ(−1) = −π/(24L).

This does not prove `1 + 2 + 3 + … = −1/12`. Every smooth regulator gives the bulk term plus the same constant, and the zeta continuation is a regulator whose bulk term is zero. The constant is visible in `Σ n e^{−nt} − 1/t² → −1/12`.

**Example 3.20** (Zeta-function regularization). The program evaluates `ζ(−1)` with `scipy.special.zeta`, and the subtracted exponential sum at two values of `t`:

```text
--- Example 3.20: Zeta-function regularization
scipy zeta(-1) = -0.0833333333   -B_2/2 = -1/12 = -0.0833333333
t = 0.1: sum n e^(-nt) - 1/t^2 = -0.0832916832   -1/12 + t^2/240 = -0.0832916667
t = 0.01: sum n e^(-nt) - 1/t^2 = -0.0833329167   -1/12 + t^2/240 = -0.0833329167
(pi/(2L)) zeta(-1) at L = 1: -0.13089969 = -pi/24
```

The exponential sum approaches `−1/12` with a `t²/240` correction, and the zeta value reproduces `−π/24` without any divergent term to subtract. Exercise 3.25 shows that a Gaussian cutoff leaves the same constant.

#### Exercises

**Exercise 3.23.** Replace the smooth cutoff by a sharp one, keeping modes with `n ≤ x = ΛL/π`. Show that the finite part then depends on the fractional part `f` of `x`, and that its average over `f` is `−1/12`.

<details><summary>Answer</summary>

`Σ_{n≤N} n = N(N + 1)/2` with `N = x − f` gives `x²/2 + x(½ − f) + (f² − f)/2`. At `x = 100, 100.25, 100.5` the program finds `Σn − x²/2 = 50.0000, 24.9688, −0.1250`. The term `x(½ − f)` grows with the cutoff and jumps whenever a mode crosses it, so the force acquires a cutoff-sized sawtooth: a sharp cutoff is a bad regulator. The constant `(f² − f)/2` averages to `(1/3 − 1/2)/2 = −1/12`.

</details>

**Exercise 3.24.** The Casimir force between plates in three dimensions needs `Σn³`. What value does zeta regularization assign to it?

<details><summary>Answer</summary>

`ζ(−3) = −B₄/4 = 1/120`, with `B₄ = −1/30`; SciPy gives `0.0083333333`. Chapter 8 turns it into the `−π²/720` of the energy per unit area between plates.

</details>

**Exercise 3.25.** Use the Gaussian cutoff `e^{−(εω_n)²}` instead. Show with the Euler–Maclaurin formula that `Σ n e^{−(nt)²} = 1/(2t²) − 1/12 − t²/120 + …`, and check it numerically at `t = 0.01` and `t = 0.003`.

<details><summary>Answer</summary>

For `g(x) = x e^{−t²x²}`, Euler–Maclaurin gives `Σ_{n≥1} g(n) = ∫_0^∞ g − g(0)/2 − (B₂/2!)g′(0) − (B₄/4!)g‴(0) − …`. Here `∫g = 1/(2t²)`, `g(0) = 0`, `g′(0) = 1` and `g‴(0) = −6t²`, which gives `1/(2t²) − 1/12 − t²/120`. The program finds `−0.08333417` at `t = 0.01` and `−0.08333341` at `t = 0.003` for the sum minus `1/(2t²)`. The constant `−1/12` comes from `g′(0) = 1`, which any cutoff equal to 1 at zero frequency shares.

</details>

### 3.4.3 A Lattice Regulator and Regulator Independence

The chain of Sub chapter 3.1 is a third regulator, and a physical one: a real conductor stops responding at short distances. It disagrees with the exponential cutoff about every divergent term and agrees about the finite one.

#### The Lattice Closed Form

Put `N` sites with spacing `a` between fixed ends, so `L = (N + 1)a`. The massless frequencies are `ω_j = (2/a) sin(jθ)` with `θ = π/(2(N + 1)) = πa/(2L)`, the fixed-end modes of Example 3.2 generalized. The sum `Σ_{j=1}^N sin(jθ) = sin(Nθ/2) sin((N + 1)θ/2)/sin(θ/2)` simplifies because `(N + 1)θ/2 = π/4`, and gives

    E₀ = ½Σ_j ω_j = (1/(2a)) [cot(πa/(4L)) − 1].

With `cot x = 1/x − x/3 − x³/45 − 2x⁵/945 − …` and `x = πa/(4L)`,

    E₀ = 2L/(πa²) − 1/(2a) − π/(24L) − π³a²/(5760L³) − π⁵a⁴/(967680L⁵) − … .

**Example 3.21** (The lattice regulator). The program diagonalizes `K` with `casimir_lattice_energy(n)`, compares with the closed form, subtracts the bulk and boundary terms and multiplies by `L`:

```text
--- Example 3.21: The lattice regulator
  massless chain, a = 1, fixed ends, L = (N + 1)a
      N      L       E0 (eigenvalues)   closed form      E0 - 2L/pi + 1/2     (that) x L
     10     11        6.4909135        6.4909135     -1.1904018e-02       -0.1309442
     40     41       25.5982179       25.5982179     -3.1927536e-03       -0.1309029
    160    161      101.9949703      101.9949703     -8.1304287e-04       -0.1308999
  N = 160: -pi/24 - pi^3/(5760 L^2) = -0.1308999
```

The eigenvalue sum equals the closed form to `10⁻⁹`, and `L` times the finite part approaches `−π/24 = −0.1309`, with the `π³/(5760L²)` correction accounting for the rest.

#### One Finite Part, Many Regulators

Set the two regulated energies side by side:

| | exponential cutoff | lattice |
|---|---|---|
| bulk energy density | `1/(2πε²)` | `2/(πa²)` |
| boundary energy | none | `−1/(2a)`, independent of `L` |
| finite part | `−π/(24L)` | `−π/(24L)` |
| first correction | `+π³ε²/(480L³)` | `−π³a²/(5760L³)` |

The divergent terms differ in coefficient and even in kind: the lattice has a boundary energy that the smooth cutoff lacks. But it does not depend on `L`, so it exerts no force, and the bulk term is cancelled by the outside field. Surveyors with different reference levels disagree about every mountain's height but agree how far one summit rises above another. The `L`-dependent part that survives as the cutoff is removed is *universal*: a property of the field and the boundary, not of the regulator.

**Example 3.22** (Two regulators, one Casimir energy). The program compares `L` times the finite part from the lattice (`a = 1`) and from the exponential cutoff (`ε = 0.05`) at the same lengths, each with its own predicted correction:

```text
--- Example 3.22: Two regulators, one Casimir energy
  L x (E - divergent terms):  lattice a = 1 against exponential cutoff eps = 0.05
     L     lattice        prediction      cutoff         prediction
     10   -0.13095356    -0.13095356    -0.13089808    -0.13089808
     20   -0.13091315    -0.13091315    -0.13089929    -0.13089929
     40   -0.13090306    -0.13090306    -0.13089959    -0.13089959
     80   -0.13090054    -0.13090054    -0.13089967    -0.13089967
```

The lattice approaches `−π/24` from below and the cutoff from above, as their corrections predict, and at `L = 80` they agree to `10⁻⁶`. (The lattice prediction includes the next term, `−π⁵/(967680L⁴)`.) This is the pattern of renormalization, met in QED in [Chapter 11](11-running-alpha.md): divergences sit in a few terms of fixed form, which are absorbed or shown unobservable, and predictions do not depend on how the divergence was tamed. A second course in quantum field theory makes this systematic.

#### Restoring Units

With `ħ` and `c` restored, `E_Cas = −πħc/(24L)`: quantum (it vanishes as `ħ → 0`), and independent of any charge or mass.

**Example 3.23** (Restoring units). With `ħc = 197.327 eV nm`, the program evaluates the energy and the force `|F| = πħc/(24L²)` at `L = 100 nm`:

```text
--- Example 3.23: Restoring units
hbar c = 197.326980 MeV fm = 197.326980 eV nm
L = 100 nm: E_Cas = -pi hbar c/(24 L) = -0.258300 eV,  |F| = pi hbar c/(24 L^2) = 0.4138 pN
```

A quarter of an electronvolt and about 0.4 pN. The model is a one-dimensional toy, but the scales are realistic: Casimir forces matter at separations around a micrometre, where Lamoreaux (1997) and Bressi, Carugno, Onofrio and Ruoso (2002) measured them.

#### Exercises

**Exercise 3.26.** On a periodic ring of `N` sites (`L = Na`, massless), show that `E₀ = (1/a)cot(π/(2N))`, and find the Casimir energy. Check it numerically at `N = 160`.

<details><summary>Answer</summary>

`ω_j = (2/a)|sin(πj/N)|` and `Σ_j |sin(πj/N)| = cot(π/(2N))`, so `E₀ = (1/a)cot(π/(2N))`. Expanding, `E₀ = 2L/(πa²) − π/(6L) − π³a²/(360L³) + …`. There is no boundary term on a ring, and the Casimir energy is `−π/(6L)`, four times the Dirichlet value. At `N = 160`, `E₀ = 101.8558911 = cot(π/320)` and `L(E₀ − 2L/π) = −0.523602`, against `−π/6 − π³/(360N²)`.

</details>

**Exercise 3.27.** Restore units and evaluate `E_Cas = −πħc/(24L)` at `L = 1 μm` in eV. Compare it with `k_BT` at 300 K.

<details><summary>Answer</summary>

`−π × 0.19733 eV μm/24 = −0.025830 eV`, almost exactly `k_BT` at 300 K (0.025852 eV). The scale is right: Casimir forces matter at micrometres, where thermal fluctuations compete with them.

</details>

**Exercise 3.28.** Derive `Σ_{j=1}^N sin(jθ) = sin(Nθ/2) sin((N + 1)θ/2)/sin(θ/2)`, then the `cot` formula, and expand it to the `π³a²/(5760L³)` term.

<details><summary>Answer</summary>

Sum the geometric series `Σ e^{ijθ} = e^{i(N+1)θ/2} sin(Nθ/2)/sin(θ/2)` and take the imaginary part. With `(N + 1)θ/2 = π/4`, `sin(π/4 − θ/2) sin(π/4) = ½(cos(θ/2) − sin(θ/2))`, so the sum is `½[cot(θ/2) − 1]`, and `E₀ = (1/(2a))[cot(θ/2) − 1]` with `θ/2 = πa/(4L)`. The terms `1/x`, `−x/3`, `−x³/45` of `cot x` give `2L/(πa²)`, `−π/(24L)` and `−π³a²/(5760L³)`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- H. B. G. Casimir, "On the attraction between two perfectly conducting plates", *Proc. K. Ned. Akad. Wet.* 51, 793–795, 1948.
- S. K. Lamoreaux, "Demonstration of the Casimir force in the 0.6 to 6 μm range", *Phys. Rev. Lett.* 78, 5, 1997.
- G. Bressi, G. Carugno, R. Onofrio and G. Ruoso, "Measurement of the Casimir force between parallel metallic surfaces", *Phys. Rev. Lett.* 88, 041804, 2002.
- W. Pauli, "The connection between spin and statistics", *Phys. Rev.* 58, 716, 1940.
