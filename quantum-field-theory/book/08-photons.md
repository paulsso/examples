# Chapter 8 — The Electromagnetic Field and Photons

The photon is the oldest quantum in physics, and the hardest of this book's free fields to quantize. The vector potential `A_μ` has four components, but a photon has only two polarizations, and nothing in a naive treatment of `A_μ` says which two. One component is fixed by a constraint, Gauss's law. Another is pure redundancy: it can be changed at will without changing any electric or magnetic field. That redundancy, gauge invariance, is the central fact of this chapter and of the rest of the book.

There are two ways to handle it, and this chapter takes both. The first fixes the gauge by `∇·A = 0` and quantizes the two transverse polarizations as oscillators, exactly as in [Chapter 3](03-canonical-quantization.md). Every state has positive norm, but Lorentz covariance is hidden. The second keeps all four components and manifest covariance, at the price of states with negative norm, which Gupta and Bleuler showed how to wall off. The bridge between the two is the **Ward identity** `k_μM^μ = 0`. It lets every later QED calculation replace the sum over two physical polarizations by the covariant rule `Σ ε^με^{ν*} → −g^{μν}`. The chapter ends with the **Casimir effect**: two conducting plates change the photon modes between them, and the change in zero-point energy pulls them together with `E/A = −π²/(720a³)`, 1.30 mPa at 1 μm.

After this chapter you will be able to count the photon's degrees of freedom, quantize it in Coulomb and in Feynman gauge, explain why negative-norm states do no harm, derive the photon propagator and the QED Lagrangian, and compute the Casimir force. Units are Heaviside–Lorentz natural units, `ħ = c = 1` with `α = e²/4π`, and the metric is `(+, −, −, −)`. Here `e` is the charge of the Dirac particle: for the electron `e = −|e|`, as in Peskin and Schroeder (1995). Spinors are those of [§7.2.2](07-dirac-field.md#722-plane-wave-spinors-u-and-v), in the Dirac representation with `ūu = 2m`, and `ε^{0123} = +1`. The program `book/examples/ch08.py` checks every number below with the module `qft.py`, and the notebook `notebooks/ch08-photons.ipynb` plots what the text gives as tables.

## 8.1 The Classical Maxwell Field

Quantization starts from a Lagrangian, its field equations and its canonical momenta. This sub chapter builds them for the Maxwell field, counts the degrees of freedom it really carries, and couples it to the Dirac field of [Chapter 7](07-dirac-field.md).

### 8.1.1 Maxwell's Equations from a Lagrangian

[§2.4.2](02-classical-fields.md#242-the-maxwell-field-and-the-belinfante-tensor) met the Maxwell Lagrangian as an example of Noether's theorem and of the Belinfante tensor. Here it is the theory to be quantized, and we first check that it gives Maxwell's equations in this book's units.

#### The Field-Strength Tensor

The potential is a four-vector `A^μ = (φ, A)`, with lower-index form `A_μ = (φ, −A)`, and the fields are `E = −∇φ − ∂_tA`, `B = ∇ × A`. Both sit in one antisymmetric tensor, the **field strength**

    F_{μν} = ∂_μA_ν − ∂_νA_μ.

Its components are `F_{0i} = −∂_tA^i − ∂_iφ = E^i` and `F_{ij} = −ε_{ijk}B^k` (for example `F_{12} = −(∂_xA^y − ∂_yA^x) = −B^z`). Raising both indices flips the sign of the mixed components only, so `F^{0i} = −E^i`. Quadratic Lorentz scalars are what a Lagrangian can be built from, and there are two:

    F_{μν}F^{μν} = 2(B² − E²),    F_{μν}F̃^{μν} = −4 E·B,

with the **dual** `F̃^{μν} = ½ε^{μνρσ}F_{ρσ}`, which swaps the roles of `E` and `B`. The sign of the second depends on the sign of `ε^{0123}`. It is a pseudoscalar, odd under parity, and a total derivative, so the Maxwell Lagrangian uses the first.

**Example 8.1** (E, B and the invariants of F). The program builds `∂_μA_ν` for the uniform fields `E = (0.3, −0.4, 1.2)`, `B = (0.5, 0.1, −0.7)` with the module's `em_gradient_for_fields`, forms `F` with `em_field_strength`, reads `E` and `B` back, and evaluates the invariants and the Belinfante energy density of [§2.4.2](02-classical-fields.md#242-the-maxwell-field-and-the-belinfante-tensor):

```text
--- Example 8.1: E, B and the invariants of F
F_{mu nu} (rows mu = t, x, y, z):
  +0.00  +0.30  -0.40  +1.20
  -0.30  +0.00  +0.70  +0.10
  +0.40  -0.70  +0.00  -0.50
  -1.20  -0.10  +0.50  +0.00
E = F_0i = (+0.30, -0.40, +1.20),  B = (+0.50, +0.10, -0.70)
F_mn F^mn = -1.8800   2(B^2 - E^2) = -1.8800
L = -F^2/4 = +0.4700   (E^2 - B^2)/2 = +0.4700
F_mn F~^mn = +2.9200   -4 E.B = +2.9200
T^00 = 1.2200 = (E^2 + B^2)/2 = 1.2200
```

The top row of `F` is `E` and the spatial block holds `B`. Here `E² = 1.69` exceeds `B² = 0.75`, so `F²` is negative, and since it is invariant no boost can make this field purely magnetic. The Lagrangian `½(E² − B²)` is "kinetic minus potential", with `E²` in the role of the velocity squared.

#### Heaviside–Lorentz Natural Units

Particle physicists set `ε₀ = 1` and keep the `4π` in Coulomb's law rather than in Maxwell's equations. With `ħ = c = 1` the energy of two unit charges a distance `r` apart is

    V(r) = e²/(4πr) = α/r,    α = e²/4π ≈ 1/137.036.

The dimensionless `α` is the same in every unit system; only its relation to `e` changes: `e = √(4πα) ≈ 0.303` in these **Heaviside–Lorentz** units, `e = √α ≈ 0.085` in Gaussian units. Like centimetres and inches, the two describe the same table. To turn `α/r` into an energy, multiply by `ħc = 197.327 MeV·fm`.

**Example 8.2** (Heaviside–Lorentz charge and Coulomb energies). The program computes `e` from CODATA's `α` and evaluates `αħc/r` at 1 fm and at the Bohr radius `a₀`, where it must equal one Hartree:

```text
--- Example 8.2: Heaviside-Lorentz charge and Coulomb energies
alpha = 1/137.035999;  e = sqrt(4 pi alpha) = 0.30282212  (Gaussian units: e = sqrt(alpha) = 0.08542454)
V(r) = e^2/(4 pi r) = alpha hbar c / r:  r = 1 fm -> 1.43996 MeV;  r = a_0 -> 27.21139 eV
Hartree energy (CODATA) = 27.21139 eV
```

The program also checks 1.43996 MeV against the SI form `e²/(4πε₀ · 1 fm)`. One number, `αħc = 1.44 MeV·fm = 1.44 eV·nm`, gives both the nuclear and the atomic Coulomb scale.

#### The Field Equations

With an external current `J^μ = (ρ, J)`, the Lagrangian density is

    ℒ = −¼F_{μν}F^{μν} − J^μA_μ.

The Euler–Lagrange equation of [§2.1.1](02-classical-fields.md#211-from-particles-to-fields) needs `∂ℒ/∂A_ν = −J^ν` and `∂ℒ/∂(∂_μA_ν)`. Each of the two `F`'s in `F²` contains `∂_μA_ν` with coefficient `δ^μ_αδ^ν_β − δ^μ_βδ^ν_α`, so `∂(F_{αβ}F^{αβ})/∂(∂_μA_ν) = 4F^{μν}` and `∂ℒ/∂(∂_μA_ν) = −F^{μν}`. The field equation is

    ∂_μF^{μν} = J^ν.

For `ν = 0` it is `∇·E = ρ`, Gauss's law; for `ν = i` it is `∇ × B − ∂_tE = J`, the Ampère–Maxwell law, with no `4π` anywhere. The other two Maxwell equations, `∇·B = 0` and Faraday's law, are identities of `F = ∂A − ∂A`, the **Bianchi identity** `∂_λF_{μν} + ∂_μF_{νλ} + ∂_νF_{λμ} = 0`, in which the second derivatives of `A` cancel in pairs. Taking `∂_ν` of the field equation gives `0 = ∂_νJ^ν`, because symmetric derivatives meet an antisymmetric `F`: the equations are consistent only for a conserved current.

In vacuum the equation reads `□A^ν − ∂^ν(∂·A) = 0`. For a plane wave `A_μ = ε_μ cos(k·x)` each derivative brings down a `k`, and

    ∂_μF^{μν} = −(k²ε^ν − k^ν(k·ε)) cos(k·x).

This vanishes if `k² = 0` and `k·ε = 0`, a light wave with a polarization orthogonal to `k`, or if `ε ∝ k`, for any `k`. The second case has `F = 0` identically: it is a disguised zero, as the next section explains.

**Example 8.3** (Which plane waves solve the Maxwell equation). The program computes `∂_μF^{μν}` by nested central differences, without the closed form, for four plane waves:

```text
--- Example 8.3: Which plane waves solve the Maxwell equation
A_mu = eps_mu cos(k.x);  d_mu F^{mu nu} vs -(k^2 eps^nu - k^nu k.eps) cos(k.x)
  k^2 = 0, eps = (0, 1, 0, 0)  |d.F| = 0.0000   predicted 0.0000
  k^2 = 0, eps = (1, 0, 0, 0)  |d.F| = 0.8776   predicted 0.8776
  k^2 = 1, eps = (0, 1, 0, 0)  |d.F| = 1.1595   predicted 1.1595
  k^2 = 1, eps = k             |d.F| = 0.0000   predicted 0.0000
```

The light-like wave polarized along `x` is light. A timelike polarization fails because `k·ε ≠ 0`, an off-shell `k` because Maxwell's equations have no massive waves, and the last line solves the equation with a vanishing field. Of the four polarizations of a light-like `k`, the field equation removes one and a second carries no field: two remain.

#### Exercises

**Exercise 8.1.** Write `F_{αβ}F^{αβ} = 2(∂_αA_β∂^αA^β − ∂_αA_β∂^βA^α)` and use it to rederive `∂ℒ/∂(∂_μA_ν) = −F^{μν}`.

<details><summary>Answer</summary>

The two products have derivatives `2∂^μA^ν` and `2∂^νA^μ`; with the overall factor 2, `∂(F²)/∂(∂_μA_ν) = 4(∂^μA^ν − ∂^νA^μ) = 4F^{μν}`, and with the `−¼` the result follows.

</details>

**Exercise 8.2.** Write the Bianchi identity for indices `(1, 2, 3)` and `(0, 1, 2)` in terms of `E` and `B`.

<details><summary>Answer</summary>

With `F_{ij} = −ε_{ijk}B^k`, `(1, 2, 3)` gives `−∇·B = 0`. With `F_{0i} = E^i`, `(0, 1, 2)` gives `−∂_tB^z − ∂_xE^y + ∂_yE^x = 0`, the `z` component of `∇ × E = −∂_tB`.

</details>

**Exercise 8.3.** What is the Coulomb energy of two protons 1 fm apart? Why is it the same in Gaussian units?

<details><summary>Answer</summary>

`V = αħc/r = 1.44 MeV` (the program prints 1.4400 MeV). Gaussian units write `V = e²/r` with `e² = αħc`, Heaviside–Lorentz units `e²/(4πr)` with `e² = 4παħc`: the charge is defined differently, the energy is not.

</details>

### 8.1.2 Gauge Invariance and Degrees of Freedom

The potential has four components at each point, `E` and `B` have six with constraints among them. This section counts the independent quantities in two ways: by the redundancy of `A_μ`, and by its canonical momenta.

#### Gauge Transformations

Replace the potential by `A_μ → A_μ + ∂_μλ` with any smooth `λ(x)`. The field strength changes by `∂_μ∂_νλ − ∂_ν∂_μλ = 0`, so `E`, `B` and the Maxwell term are untouched. The coupling changes by `−J^μ∂_μλ = −∂_μ(J^μλ) + λ∂_μJ^μ`, a total derivative plus a term that vanishes for a conserved current. This is a **gauge transformation**.

Think of altitude measured from sea level or from the valley floor: every altitude changes, no slope does. The potential is the altitude, the field the slope, and a gauge transformation changes the reference level from point to point. It is not a symmetry in Noether's sense, which maps one state to another; it maps a description to another description of the *same* state, a **redundancy**. A quantization that treats `A_μ` as four physical fields counts too many states, and Sub chapters [8.2](#82-quantizing-the-photon-in-coulomb-gauge) and [8.3](#83-covariant-quantization) are two ways to avoid that.

**Example 8.4** (A gauge transformation leaves F unchanged). The program takes a polynomial `A_μ(x)` and `λ = sin(1.1t − 0.4x)cos(0.8y + 0.3z) + 0.2xz`, and computes `F` for `A` and for `A + ∂λ` by central differences:

```text
--- Example 8.4: A gauge transformation leaves F unchanged
at x = (0.2, -0.5, 0.3, 0.7): max |A' - A| = 0.9044, max |dA' - dA| = 0.4443
  max |F' - F| = < 1e-06   (E and B unchanged)
```

The potential changes by almost one unit, and its gradient by the Hessian `∂_μ∂_νλ`, which the program checks. Because the Hessian is symmetric and `F` keeps only the antisymmetric part of `∂_μA_ν`, the field is unchanged to the accuracy of the differences.

#### The Missing Momentum of A₀

The canonical momenta are

    π^μ = ∂ℒ/∂(∂_0A_μ) = −F^{0μ},

so `π⁰ = 0` identically: `ℒ` contains no time derivative of `A₀`. The scalar potential is an auxiliary field, and its "equation of motion", Gauss's law, has no second time derivative. It is a **constraint** on the data at one time, not an evolution equation. The spatial momenta are `π^i = −F^{0i} = E^i`; since `A_i = −A^i`, the momentum conjugate to the vector `A` is `−E`. The naive rule `[A₀(x), π⁰(y)] = iδ³(x − y)` is impossible when `π⁰ = 0`, the first sign that `A_μ` is not four independent fields.

**Example 8.5** (Canonical momenta: π⁰ = 0). The program differentiates `ℒ` numerically with respect to each `∂_0A_ν`, for the fields of Example 8.1:

```text
--- Example 8.5: Canonical momenta: pi^0 = 0
fields of Example 8.1: E = (+0.30, -0.40, +1.20)
pi^nu = dL/d(d_0 A_nu) = (+0.000000, +0.300000, -0.400000, +1.200000)
  pi^0 = 0: A_0 has no momentum;  pi^i = -F^{0i} = E^i
```

Since `ℒ` is quadratic in the gradients, the central difference is exact up to rounding.

#### Counting Polarizations

Of the four components, `A₀` is fixed by Gauss's law, and in momentum space a gauge transformation shifts `A(k)` along `k`. What remains are the two components perpendicular to `k`. The **transverse projector**

    P^{ij}(k) = δ^{ij} − k^ik^j/|k|²

removes the component along `k`: `P² = P`, `Pk = 0`, eigenvalues 0 (along `k`) and 1 (perpendicular), and its trace is the number of physical polarizations. In `d` spacetime dimensions it has rank `d − 2`. The same counting explains why a photon has two spin states where a massive spin-1 particle has three: a massive particle at rest can be rotated freely through `m = −1, 0, +1`, while a massless one has no rest frame and keeps only helicity `±1` ([§8.2.1](#821-coulomb-gauge-and-transverse-photons)).

**Example 8.6** (Counting polarizations in d dimensions). The program builds the projector in `d − 1` space dimensions for a seeded random `k`:

```text
--- Example 8.6: Counting polarizations in d dimensions
  d   components   rank of delta^ij - k^i k^j/k^2   physical polarizations
   3       3            1                             1
   4       4            2                             2
   5       5            3                             3
   6       6            4                             4
  11      11            9                             9
```

Two components are lost in every dimension, one to the constraint and one to the redundancy. Covariant quantization will meet them again as the timelike and longitudinal photons, whose effects cancel.

#### Exercises

**Exercise 8.4.** Show that a gauge field in `d` spacetime dimensions has `d − 2` polarizations.

<details><summary>Answer</summary>

There are `d` components. `A₀` is constrained, and one combination is pure gauge. In Coulomb gauge the polarization projector `δ^{ij} − k̂^ik̂^j` in `d − 1` space dimensions has rank `d − 2`, as Example 8.6 checks.

</details>

**Exercise 8.5.** Add a mass term, `ℒ = −¼F² + ½m²A_μA^μ` (the Proca Lagrangian). Show that it breaks gauge invariance, that the field equation implies `∂_μA^μ = 0`, and count the polarizations.

<details><summary>Answer</summary>

`A_μA^μ` changes by `2A^μ∂_μλ + (∂λ)²`, not a total derivative. The field equation `∂_μF^{μν} + m²A^ν = 0`, differentiated with `∂_ν`, gives `m²∂·A = 0`. One component is removed by this condition and none by gauge freedom, leaving three: the `2s + 1` states of spin 1. [§12.3.1](12-symmetry-breaking.md#1231-gauging-the-u1) shows how a gauge field gets a mass without an explicit mass term.

</details>

**Exercise 8.6.** Show that Gauss's law, imposed at one time, is preserved by the Ampère–Maxwell law if the current is conserved.

<details><summary>Answer</summary>

The divergence of `∂_tE = ∇ × B − J` is `∂_t(∇·E) = −∇·J = ∂_tρ`, so `∂_t(∇·E − ρ) = 0`. A constraint on the initial data stays satisfied.

</details>

### 8.1.3 Minimal Coupling

In QED the current is that of the Dirac field, and the rule that couples it to `A_μ` follows from one demand: that the phase of the electron field may be chosen independently at every point.

#### The Covariant Derivative

The Dirac Lagrangian `ψ̄(iγ^μ∂_μ − m)ψ` of [§7.2.1](07-dirac-field.md#721-the-lagrangian-and-the-hamiltonian) is invariant under `ψ → e^{iα}ψ` with constant `α`. Let `α` depend on `x`. Then `∂_μ(e^{iα}ψ) = e^{iα}(∂_μψ + i(∂_μα)ψ)`, and the extra term spoils the invariance. Cancel it with a field that shifts along with the phase, through the **covariant derivative**

    D_μ = ∂_μ + ieA_μ,    ψ → e^{iα(x)}ψ,    A_μ → A_μ − (1/e)∂_μα.

Then `D_μψ → e^{iα}D_μψ`: the covariant derivative transforms like the field, and anything built from `ψ̄` and `D_μψ` is invariant. The required field shifts by a gradient, so it is the electromagnetic potential.

Gauge invariance is the freedom to choose a reference phase at each point. Picture a private clock at every point of spacetime, reading the phase of the electron field, with no agreement on where the clocks' zeros lie. To compare phases at neighbouring points you need a rule for carrying a reading from one to the other, and `A_μ` is that rule. The same idea is the Berry connection of the advanced quantum mechanics book, §5.3.1, which transports the phase of an eigenstate in parameter space.

Two covariant derivatives do not commute:

    [D_μ, D_ν]ψ = ie(∂_μA_ν − ∂_νA_μ)ψ = ieF_{μν}ψ,

since the second derivatives of `ψ`, the `A_μA_ν` terms and the cross terms all cancel. The field strength is the **curvature** of the connection. Carry a phase around a small parallelogram spanned by two small displacements `a^μ` and `b^ν`: by Stokes's theorem it returns multiplied by `exp(−ieF_{μν}a^μb^ν)`, as a vector carried around a small loop on a sphere returns rotated by the curvature enclosed. The Aharonov–Bohm phase of the advanced quantum mechanics book, §5.4.2, is the large-loop version.

**Example 8.7** (The covariant derivative transforms like the field). The program takes `ψ(x) = u(p)e^{−ip·x}(1 + 0.3 sin(x − z))` with `u(p)` from `dirac_spinor_u`, a non-uniform `A_μ(x)` and `α(x) = 0.7 sin(t + 2x) + 0.4yz`, and computes the derivatives before and after the transformation by finite differences:

```text
--- Example 8.7: The covariant derivative transforms like the field
e = 0.30282, alpha(x) = 0.7 sin(t + 2x) + 0.4 y z, at x = (0.2, -0.5, 0.3, 0.7)
  max |D'psi' - e^(i alpha) D psi| = < 1e-08
  max |d psi' - e^(i alpha) d psi| = 1.0471  (the ordinary derivative is not covariant)
```

The ordinary derivative is off by a term of order one, which the program checks is exactly `i(∂_μα)ψ′`. That is the term the gauge field absorbs.

**Example 8.8** (The commutator of covariant derivatives is the field strength). For a charged scalar function and the same `A_μ`, the program evaluates all sixteen `[D_μ, D_ν]φ` by nested differences:

```text
--- Example 8.8: The commutator of covariant derivatives is the field strength
[D_mu, D_nu] phi vs i e F_mu nu phi at x0: max deviation < 1e-06
  F_xz = -0.1000  ([D_x, D_z] phi)/(i e phi) = -0.1000
```

The potential has `A_x = 0.5tz` in its lower components, so `F_{xz} = −∂_zA_x = −0.5t = −0.1` at `t = 0.2`. A pure-gauge potential would make every commutator vanish.

#### The QED Lagrangian and Its Current

Together,

    ℒ_QED = ψ̄(iγ^μD_μ − m)ψ − ¼F_{μν}F^{μν} = ψ̄(i∂̸ − m)ψ − eψ̄γ^μψA_μ − ¼F_{μν}F^{μν},

invariant under `ψ → e^{iα(x)}ψ`, `A_μ → A_μ − ∂_μα/e`. Comparing with `−J^μA_μ` gives the current `J^μ = eψ̄γ^μψ`, `e` times the Noether current of the global phase symmetry, taken with the sign convention of [§2.3.1](02-classical-fields.md#231-symmetries-and-conserved-currents), where the rotation is `e^{−iα}` and [§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field) derived the scalar analogue `i(φ*∂^μφ − φ∂^μφ*)`. Local phase invariance fixes the coupling completely: one constant `e`, one interaction term with three fields at a point, which [§9.1.2](09-qed-tree-level.md#912-from-wicks-theorem-to-feynman-rules) turns into the vertex `−ieγ^μ`. "Minimal" means that gauge-invariant terms of higher dimension, such as the Pauli term `ψ̄σ^{μν}ψF_{μν}`, are not added by hand.

**Example 8.9** (The current of a Dirac plane wave). For `ψ = u(p)e^{−ip·x}` with `ūu = 2m`, the Gordon identity gives `ūγ^μu = 2p^μ`. The program checks it for `p = (0.3, −0.2, 0.6)`, `m = 1`, with `dirac_spinor_u`, `dirac_bar` and `dirac_gamma_matrices`:

```text
--- Example 8.9: The current of a Dirac plane wave
  spin 0: ubar gamma^mu u = (2.441311, 0.600000, -0.400000, 1.200000);  2 p^mu = (2.441311, 0.600000, -0.400000, 1.200000)
  spin 1: ubar gamma^mu u = (2.441311, 0.600000, -0.400000, 1.200000);  2 p^mu = (2.441311, 0.600000, -0.400000, 1.200000)
  charge density e ubar gamma^0 u = e u^dag u = 2 E e = 0.739283
```

Both spins carry density `2E` and current `2p`: the charge moves with velocity `p/E`. The `2E` is the relativistic normalization of [§3.3.1](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states), which makes the density the time component of a four-vector.

#### Exercises

**Exercise 8.7.** Verify that `ℒ_QED` is invariant term by term. Which term fails if `A_μ` does not shift?

<details><summary>Answer</summary>

`ψ̄ → ψ̄e^{−iα}` and `D_μψ → e^{iα}D_μψ`, so the Dirac terms are invariant, and `F` is invariant by Example 8.4. Without the shift of `A`, the kinetic term changes by `−ψ̄γ^μψ∂_μα`, not a total derivative for general `α`.

</details>

**Exercise 8.8.** A complex scalar of charge `q` has `ℒ = (D_μφ)*(D^μφ) − m²|φ|²` with `D_μ = ∂_μ + iqA_μ`. Find `J^ν = −∂ℒ/∂A_ν`. What is new compared with the Noether current of [§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field)?

<details><summary>Answer</summary>

`J^ν = iq(φ*D^νφ − φ(D^νφ)*)`. At `A = 0` it is `q` times the Noether current. It now contains `−2q²A^ν|φ|²`, so scalar QED has a two-photon "seagull" vertex that spinor QED lacks.

</details>

## 8.2 Quantizing the Photon in Coulomb Gauge

The direct way to quantize a theory with a redundancy is to remove the redundancy first. In the **Coulomb gauge** `∇·A = 0` what is left is two transverse oscillators per wave vector. This is the picture used in the quantum mechanics book, §1.1.1, to count black-body modes, and in the advanced quantum mechanics book, §4.4.2, to make atoms decay; here it is derived from the Lagrangian.

### 8.2.1 Coulomb Gauge and Transverse Photons

Any potential can be brought to Coulomb gauge: if `∇·A ≠ 0`, a gauge transformation with `∇²λ = ∇·A` removes the divergence.

#### The Instantaneous Coulomb Potential

With `∇·A = 0`, Gauss's law `∇·E = ρ` becomes

    −∇²A⁰ = ρ,    A⁰(t, x) = ∫ d³y ρ(t, y)/(4π|x − y|),

because `∇·∂_tA = 0`. The scalar potential is at every instant the Coulomb potential of the charges, `A⁰(k) = ρ(k)/|k|²` in momentum space. Substituted back, the Hamiltonian splits into the radiation energy `½∫(E_⊥² + B²)`, with `E_⊥ = −∂_tA`, and the Coulomb energy `½∫∫ρ(x)ρ(y)/(4π|x − y|)`. The second piece looks like action at a distance, but `A⁰` alone is not observable. The transverse field also responds to a moving charge and cancels the instantaneous part of `E` outside the light cone. Causality is present but hidden, and [§8.3.3](#833-the-photon-propagator) shows the cancellation in the propagator.

**Example 8.10** (The Coulomb potential from 1/k²). The program checks `1/|k|² ↔ 1/(4πr)` for a Gaussian cloud of unit charge and width `σ = 0.2`, `ρ(k) = e^{−k²σ²/2}`. It evaluates `∫d³k/(2π)³ e^{ik·r}ρ(k)/k²` with `radial_fourier_3d` from [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone) and compares `4πrV` with Gauss's-law result `erf(r/(σ√2))`:

```text
--- Example 8.10: The Coulomb potential from 1/k^2
Gaussian charge of width sigma = 0.2: V(r) = int d^3k/(2pi)^3 e^(ik.r) e^(-k^2 sigma^2/2)/k^2
   r     4 pi r V(r) (Fourier)   erf(r/(sigma sqrt 2))
   0.1   0.38292492            0.38292492
   0.2   0.68268949            0.68268949
   0.4   0.95449974            0.95449974
   0.8   0.99993666            0.99993666
   1.6   1.00000000            1.00000000
```

Inside the cloud `4πrV` grows with the enclosed charge; beyond a few `σ` the potential is the pure `1/(4πr)`. The smearing makes the integral converge fast; for a point charge the integrand decays only like `1/k`.

#### Two Transverse Polarizations

For free radiation `□A = 0` and `∇·A = 0`, so a plane wave `εe^{−ik·x}` needs `k⁰ = |k|` and `k·ε = 0`. For each `k` there are two real orthonormal **polarization vectors** `ε_λ(k)`, and completeness of the basis `(ε₁, ε₂, k̂)` gives the **polarization sum**

    Σ_{λ=1,2} ε_λ^i ε_λ^j = δ^{ij} − k^ik^j/|k|² = P^{ij}(k).

The module builds the vectors by Gram–Schmidt:

```python
khat = k / np.linalg.norm(k)
trial = np.array([1.0, 0.0, 0.0]) if abs(khat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
e1 = trial - (trial @ khat) * khat
e1 /= np.linalg.norm(e1)
e2 = np.cross(khat, e1)
```

A trial vector not nearly parallel to `k` loses its component along `k̂`, and `ε₂ = k̂ × ε₁` completes a right-handed triad. The test on `|k̂_x|` avoids subtracting two nearly equal vectors.

**Example 8.11** (Two transverse polarizations). For `k = (0.3, −1.2, 0.5)` the program builds the pair and compares it with the projector:

```text
--- Example 8.11: Two transverse polarizations
k = (0.3, -1.2, 0.5), |k| = 1.334166
  eps_1 = (+0.974391, +0.207563, -0.086484),  eps_2 = (+0.000000, +0.384615, +0.923077)
  eps_a . eps_b = [[1.000000, 0.000000], [0.000000, 1.000000]]
  max |sum eps^i eps^j - (delta^ij - k^i k^j/k^2)| = < 1e-13, max |eps.k| = < 1e-13
  eigenvalues of the transverse projector: +0.000000, +1.000000, +1.000000 -> 2 physical polarizations
```

The outer products add up to `transverse_projector(k)`, spectrum `0, 1, 1`. Any rotation of the pair about `k̂` is as good a choice, and the sum is the same for all of them.

#### Helicity

The circular combinations `ε_± = (ε₁ ± iε₂)/√2` are the natural basis for spin. With the spin-1 matrices `(S_i)_{jk} = −iε_{ijk}`, the **helicity** `k̂·S` acts as `(k̂·S)v = ik̂ × v`, and `k̂ × ε₁ = ε₂`, `k̂ × ε₂ = −ε₁` give `(k̂·S)ε_± = ±ε_±`. The third eigenvector, `k̂` with helicity 0, is the longitudinal state that transversality removes. A rotation by `φ` about `k̂` multiplies a helicity-`h` state by `e^{−ihφ}`. For a massless particle helicity is Lorentz invariant, since no boost overtakes a photon to reverse its motion relative to its spin; only parity relates the two helicities.

**Example 8.12** (Helicity of the circular polarizations). The program applies `k̂·S` to `ε_±` and `k̂` and rotates `ε₊` by `φ = 0.7` about `k̂` with the module's `rotation_matrix`:

```text
--- Example 8.12: Helicity of the circular polarizations
eigenvalues of k.S (spin-1 matrices (S_i)_jk = -i eps_ijk): -1.000000, +0.000000, +1.000000
  (k.S) eps_+ = +1.000000 eps_+,  (k.S) eps_- = -1.000000 eps_-
  (k.S) khat  = +0.000000 khat  (the longitudinal state, absent for a photon)
  rotation by phi = 0.7 about k: eps_+ -> +0.764842-0.644218i times eps_+  (e^(-i phi) = +0.764842-0.644218i)
```

The photon uses the outer two eigenvalues of spin 1. A circular polarization keeps its shape under rotation about `k` and picks up the phase `e^{−iφ}`, the mark of one unit of angular momentum along `k`.

#### Exercises

**Exercise 8.9.** Show that the polarization sum also holds in the circular basis if it is written `Σ_λ ε_λ^iε_λ^{j*}`. What goes wrong without the complex conjugate?

<details><summary>Answer</summary>

`ε_±` are orthonormal in the Hermitian sense and span the plane of `ε₁, ε₂`, so `Σ_± ε_±^iε_±^{j*} = ε₁^iε₁^j + ε₂^iε₂^j = P^{ij}`. Without the conjugate the cross terms add instead of cancelling: `Σ_± ε_±^iε_±^j = ε₁^iε₁^j − ε₂^iε₂^j`, which is not the projector.

</details>

**Exercise 8.10.** Derive the potential `erf(r/(σ√2))/(4πr)` of a Gaussian cloud from Gauss's law.

<details><summary>Answer</summary>

The field is `Q(r)/(4πr²)`, with enclosed charge `Q(r) = erf(r/(σ√2)) − √(2/π)(r/σ)e^{−r²/2σ²}`. One checks that `−d/dr[erf(r/(σ√2))/(4πr)] = Q(r)/(4πr²)`, and the potential vanishes at infinity. At `r = σ`, `4πrV = 0.68268949`, the one-standard-deviation probability.

</details>

**Exercise 8.11.** A massive spin-1 particle moving along `k̂` has a helicity-0 state. What is its polarization vector, and what becomes of it as `m → 0`?

<details><summary>Answer</summary>

`ε_L = (|k|, Ek̂)/m`, with `k·ε_L = 0` and `ε_L² = −1`. As `m → 0` it approaches `k^μ/m`, a pure-gauge direction, which decouples from conserved currents by the Ward identity ([§8.3.2](#832-the-ward-identity)).

</details>

### 8.2.2 Mode Expansion and Fock Space

Each transverse plane wave is an oscillator. Quantizing the field repeats [Chapter 3](03-canonical-quantization.md) with one extra label, the polarization, and one new feature, the transverse delta function.

#### The Mode Expansion

The quantized radiation field is

    A(x) = ∫ d³k/((2π)³√(2|k|)) Σ_{λ=1,2} ( ε_λ(k) a_{k,λ} e^{−ik·x} + ε_λ(k)* a†_{k,λ} e^{ik·x} ),    k⁰ = |k|,

    [a_{k,λ}, a†_{q,λ′}] = (2π)³δ³(k − q) δ_{λλ′},    [a_{k,λ}, a_{q,λ′}] = 0.

It is the massless scalar field of [§3.2.1](03-canonical-quantization.md#321-the-mode-expansion-of-the-field) with a polarization vector attached and summed over two values. In the picture of a field as a mattress of springs, the photon's springs vibrate only sideways. The gauge condition shows in the commutator. The naive `[A^i(x), −E^j(y)] = iδ^{ij}δ³(x − y)` at equal times contradicts `∇·A = 0`, since the left side has zero divergence and the right side does not. The mode expansion with `E = −∂_tA` gives instead

    [A^i(t, x), E^j(t, y)] = −iδ^{ij}_⊥(x − y),    δ^{ij}_⊥(x) = ∫ d³k/(2π)³ (δ^{ij} − k^ik^j/|k|²) e^{ik·x}.

The **transverse delta function** is the delta function with its longitudinal part projected out; in momentum space it is `P^{ij}(k)`, which is why the polarization sum appears in every commutator and propagator.

**Example 8.13** (Splitting a vector field mode into transverse and longitudinal parts). Every Fourier mode of a vector field splits into a part perpendicular to `k`, kept in Coulomb gauge, and a part along `k`, which a gradient produces and a gauge transformation removes: the Helmholtz decomposition mode by mode. The program applies `transverse_projector` to a seeded random vector:

```text
--- Example 8.13: Splitting a vector field mode into transverse and longitudinal parts
k = (0.3, -1.2, 0.5), random v = (+1.8268, -3.0783, +0.9581)
  P v = (+1.0311, +0.1044, -0.3681),  (1 - P) v = (+0.7957, -3.1827, +1.3261)
  k.(P v) = < 1e-14;  |(1 - P) v x k| = < 1e-14
  max |P^2 - P| = < 1e-14;  P (i k chi) = 0: < 1e-14
```

The projector annihilates `ikχ`, the transform of a gradient: in position space `δ^{ij}_⊥` removes gradients and keeps curls.

#### Photons: Energy, Momentum and Number

Inserting the expansion into `H = ½∫(E² + B²)` and `P = ∫E × B`, the terms with two `a` or two `a†` cancel between `E²` and `B²` as for the scalar field, and

    H = Σ_λ ∫ d³k/(2π)³ |k| ( a†_{k,λ}a_{k,λ} + ½[a_{k,λ}, a†_{k,λ}] ),    P = Σ_λ ∫ d³k/(2π)³ k a†_{k,λ}a_{k,λ}.

The one-photon state `|k, λ⟩ = √(2|k|)a†_{k,λ}|0⟩` has energy `|k|` and momentum `k`. The `a†` commute, so photons are bosons, which is what makes lasers possible. Restoring units, `ħω = hc/λ` and `ħk = h/λ`, the relations of the quantum mechanics book, §1.2.2.

**Example 8.14** (Counting the photons in a laser beam). A 1 mW green laser at 532 nm: the program computes the photon energy, the photon rate and the force on an absorber, checking that the force is the rate times `ħk`:

```text
--- Example 8.14: Counting the photons in a laser beam
P = 1 mW at 532 nm: hbar omega = 2.3305 eV = 3.7339e-19 J
  photons per second = 2.6782e+15;  radiation force if absorbed P/c = 3.3356 pN
```

With `2.7 × 10¹⁵` photons a second the occupation of the laser mode is enormous, and the field behaves classically.

#### The Zero-Point Energy

The term `½[a, a†] = ½(2π)³δ³(0)` is the zero-point energy `½|k|` of every mode, times the volume `(2π)³δ³(0)`. With a cutoff `Λ` on `|k|` the energy density is

    ρ₀ = 2 × ½ ∫_{|k|<Λ} d³k/(2π)³ |k| = (1/2π²) ∫₀^Λ k³ dk = Λ⁴/(8π²),

the 2 counting polarizations (compare the zero-point energy of one oscillator, the quantum mechanics book, §5.1.3). Normal ordering removes it, like setting the zero of a scale with an empty pan: legitimate whenever only energy differences are measured. What it cannot remove is the *difference* between two zero-point energies, with and without two plates. That is [Sub chapter 8.4](#84-the-casimir-effect).

**Example 8.15** (The zero-point energy density with a cutoff). The program checks `Λ⁴/(8π²)` by quadrature, then cuts off at a wavelength of 100 nm, roughly where metals stop reflecting, and compares with the Casimir energy per volume between plates 1 μm apart:

```text
--- Example 8.15: The zero-point energy density with a cutoff
rho_0 = 2 x (1/2) int_{|k|<L} d^3k/(2pi)^3 |k| = L^4/(8 pi^2):  L = 1 -> 0.01266515  vs 1/(8 pi^2) = 0.01266515
cutoff at wavelength 100 nm (L = 6.2832e+07 /m): rho_0 = hbar c L^4/(8 pi^2) = 6.2406e+03 J/m^3
  compare the Casimir energy per volume between plates 1 um apart: 4.3338e-04 J/m^3
```

The bulk zero-point energy exceeds the Casimir energy by about `10⁷` and grows as `Λ⁴`; the Casimir energy does not depend on `Λ`. Extracting the small fixed number from the huge variable one is the problem of [§8.4.2](#842-extracting-the-finite-part).

#### Exercises

**Exercise 8.12.** An FM transmitter radiates 50 kW at 100 MHz. How many photons per second, and why is radio never treated quantum mechanically?

<details><summary>Answer</summary>

`hf = 4.136 × 10⁻⁷ eV`, so `P/(hf) = 7.55 × 10²⁹` photons per second. The occupation numbers are vast and `hf` is far below `k_BT ≈ 0.025 eV`, so the field is classical.

</details>

**Exercise 8.13.** Derive `[A^i(t, x), E^j(t, y)] = −iδ^{ij}_⊥(x − y)` from the mode expansion.

<details><summary>Answer</summary>

With `E = −∂_tA`, the `a`–`a†` and `a†`–`a` pairs each give `−(i/2)∫d³k/(2π)³Σ_λε_λ^iε_λ^{j*}e^{±ik·(x−y)}`. The polarization sum is `P^{ij}(k)`, even in `k`, so the two add to `−iδ^{ij}_⊥(x − y)`.

</details>

**Exercise 8.14.** Why does the zero-point energy exert no net pressure on a single plate in empty space?

<details><summary>Answer</summary>

Both faces see the same half-infinite space of modes, so the pressures cancel. A second plate restricts `k_z = nπ/a` between them; the energy then depends on `a`, and its finite part is the Casimir energy.

</details>

## 8.3 Covariant Quantization

Coulomb gauge gives the right states, but its propagator is not covariant and loop calculations in it are painful. Covariant quantization keeps all four components of `A_μ` in plain view, at the cost of an indefinite norm. This sub chapter shows why that is harmless and derives the two results later chapters use: the rule `Σ ε^με^{ν*} → −g^{μν}` and the photon propagator.

### 8.3.1 Feynman Gauge and States of Negative Norm

The obstacle of [§8.1.2](#812-gauge-invariance-and-degrees-of-freedom) was `π⁰ = 0`. The cure is to add a term that gives `A₀` a time derivative, chosen so that the field equation becomes as simple as possible.

#### The Gauge-Fixing Term

Add to the Maxwell Lagrangian a **gauge-fixing term** with a real parameter `ξ`:

    ℒ = −¼F_{μν}F^{μν} − (1/2ξ)(∂_μA^μ)².

The new term is not gauge invariant; that is its purpose. It singles out, softly, potentials obeying the **Lorenz condition** `∂_μA^μ = 0`. Now `π^μ = −F^{0μ} − g^{0μ}(∂·A)/ξ`, so `π⁰ = −(∂·A)/ξ` is no longer zero. The choice `ξ = 1` is **Feynman gauge**. Expanding `F²` as in Exercise 8.1,

    −¼F² − ½(∂·A)² = −½∂_μA_ν∂^μA^ν + ½∂_μ(A_ν∂^νA^μ − A^μ∂_νA^ν),

and the total derivative does not change the action. What is left is four copies of the massless Klein–Gordon Lagrangian of [§2.1.2](02-classical-fields.md#212-the-kleingordon-field-and-its-hamiltonian), one for each `A_ν`, with the field equation `□A^μ = 0`. Feynman gauge turns the photon into four scalar fields, with one difference: the sign. For `ν = 0` the term `−½∂_μA_0∂^μA^0` has the opposite sign to the spatial components, because `A_0A^0 = +A_0²` while `A_iA^i = −A_i²`.

**Example 8.16** (In Feynman gauge the Lagrangian is four Klein–Gordon fields). On a periodic `6⁴` spacetime grid, the program builds a random `A_μ` from six Fourier modes with analytic derivatives and averages both Lagrangian densities over the grid, which integrates the trigonometric products exactly:

```text
--- Example 8.16: In Feynman gauge the Lagrangian is four Klein-Gordon fields
random periodic A_mu on a 6^4 grid (6 Fourier modes)
  <-F^2/4 - (d.A)^2/2> = -14.51213336
  <-(1/2) d_mu A_nu d^mu A^nu> = -14.51213336
  pointwise, the two densities differ by up to 38.3932: a total derivative
```

The densities differ by up to 38 at single points, but their integrals agree: the difference is a divergence, and a periodic box has no boundary.

#### Four Oscillators and a Negative Norm

Expanding `A_μ = ∫d³k/((2π)³√(2|k|))(a_{k,μ}e^{−ik·x} + a†_{k,μ}e^{ik·x})` and imposing `[A_μ(x), π^ν(y)] = iδ_μ^νδ³(x − y)` gives

    [a_{k,μ}, a†_{q,ν}] = −g_{μν}(2π)³δ³(k − q).

For the spatial components `−g_{ii} = +1`, the usual oscillator. For `μ = ν = 0`, `[a₀, a₀†] = −1`. The one-photon state `ε^μa†_μ|0⟩` then has the norm `⟨ε′|ε⟩ = −g_{μν}ε′^{μ*}ε^ν`, and the **timelike photon** `a₀†|0⟩` has norm `−1`. No probability is negative, so such a state cannot be physical. The opposite sign for `a₀` would give the timelike oscillator negative energy and the Hamiltonian no ground state: covariant quantization must choose between negative energies and negative norms, and it chooses negative norms, which can be confined.

**Example 8.17** (One-photon norms with `[a_μ, a_ν†] = −g_{μν}`). The program diagonalizes the module's `photon_gram_matrix(k)`, the matrix of inner products of the four one-photon states, and evaluates three polarizations:

```text
--- Example 8.17: One-photon norms with [a_mu, a_nu^dag] = -g_mu nu
Gram matrix <eps'|eps> = -g_mu nu: diagonal (-1, +1, +1, +1)
  eigenvalues for all 4 polarizations: -1.000000, +1.000000, +1.000000, +1.000000
  eps = (1, 0, 0, 0), timelike       norm -1.000000
  eps = (0, 0, 0, 1), longitudinal   norm +1.000000
  eps = (1, 0, 0, 1), along k        norm +0.000000
```

The full space has three positive directions and one negative. The combination `ε = (1, 0, 0, 1)`, proportional to `k^μ` for `k` along `z`, has norm zero, like a ledger in which a debit and a credit of the same size cancel.

#### The Gupta–Bleuler Condition

The Lorenz condition cannot hold as an operator identity: `∂·A = −π⁰` must have nonzero commutators. Gupta (1950) and Bleuler (1950) imposed half of it on the states instead,

    ∂^μA_μ^{(+)}(x)|ψ⟩ = 0,

where `A^{(+)}` is the positive-frequency part, the part with annihilation operators. Then `⟨ψ|∂·A|ψ⟩ = 0`: the Lorenz condition holds for expectation values. On one-photon states `ε^μa†_μ|0⟩` the condition reads `k·ε = 0`. In that three-dimensional subspace there are the two transverse photons, with norm 1, and the direction `ε ∝ k`, with norm 0. A zero-norm state of this kind is orthogonal to every state in the subspace, including itself. Adding it to a physical state changes no inner product and therefore no probability: `|ψ⟩` and `|ψ⟩ + |k⟩` are the same physical state. The physical Hilbert space is the set of these equivalence classes, which are the transverse photons of Coulomb gauge. The null polarization `∝ k^μ` is the pure-gauge direction of Example 8.3.

The negative-norm states are allowed in the larger space only because the physical subspace never reaches them. In the non-Abelian gauge theories of the Standard Model the same job needs Faddeev–Popov ghosts and BRST symmetry, the subject of a second course in quantum field theory.

**Example 8.18** (The Lorenz-condition subspace: norms 0, 1, 1). With `lorenz_subspace=True`, `photon_gram_matrix` restricts the Gram matrix to an orthonormal basis of the polarizations with `k·ε = 0`. The program diagonalizes it, compares the null direction with `k^μ`, and computes its overlap with the transverse photons:

```text
--- Example 8.18: The Lorenz-condition subspace: norms 0, 1, 1
k = (|k|, 0.3, -1.2, 0.5): with k.eps = 0, norms +0.000000, +1.000000, +1.000000
  null direction vs k^mu: cosine = 1.000000000000
  overlap of the null state with the transverse photons: < 1e-14
```

No negative norm survives, and the null direction is parallel to `k^μ` to twelve digits. One caution: the eigenvalues of a Gram matrix mean something only in an orthonormal basis, which is why the module builds one with `scipy.linalg.null_space`. What any basis preserves is the count of positive, zero and negative eigenvalues, by Sylvester's law of inertia (Exercise 8.17).

#### Exercises

**Exercise 8.15.** Compute the norms of the one-photon states with `ε = (1, 0, 0, 1)` and `ε = (1, 0, 0, 2)`. Which satisfies the Gupta–Bleuler condition for `k = (ω, 0, 0, ω)`?

<details><summary>Answer</summary>

`−g_{μν}ε^με^ν = −1 + 1 = 0` and `−1 + 4 = 3`, as the program confirms. `k·ε = ω(ε⁰ − ε³)` is 0 for the first and `−ω` for the second, so only the null state is admissible. The second has positive norm but is not physical.

</details>

**Exercise 8.16.** Show that the zero-norm state left after the Gupta–Bleuler condition has `ε^μ ∝ k^μ`, and that it does not contribute to physical amplitudes.

<details><summary>Answer</summary>

In the subspace `k·ε = 0`, `ε = c₁ε₁ + c₂ε₂ + c₃k` has norm `|c₁|² + |c₂|²`, since `k² = 0` and `ε_i·k = 0`. It vanishes only for `ε ∝ k`; Example 8.18 finds the null eigenvector parallel to `k^μ` with cosine 1 to `10⁻¹²`. Its amplitude is `k_μM^μ = 0` by the Ward identity.

</details>

**Exercise 8.17.** A Gram matrix `G` in a basis `B` becomes `BᵀGB`. Why do its eigenvalues depend on `B` unless `B` is orthonormal, and what does not depend on `B`?

<details><summary>Answer</summary>

`BᵀGB` is a congruence, not a similarity transformation, unless `Bᵀ = B⁻¹`. Its eigenvalues therefore change with `B`. Sylvester's law of inertia says that the numbers of positive, negative and zero eigenvalues do not: the signature `(2, 0, 1)` of the Lorenz subspace is basis independent.

</details>

### 8.3.2 The Ward Identity

The unphysical photons decouple from states. They must also decouple from amplitudes, or a calculation that sums over four polarizations would count the wrong things. The statement that they do is the Ward identity.

#### Current Conservation in Amplitudes

An amplitude with an external photon of momentum `k` has the form `M = ε_μ^*M^μ` (outgoing photon) or `ε_μM^μ` (incoming). Shifting `ε → ε + ck` is a gauge transformation of the external wave, which must not change any physical result. Hence

    k_μM^μ = 0.

Equivalently, the photon attaches to the conserved current, so `M^μ` is a matrix element of `J^μ(k)`, and `∂_μJ^μ = 0` becomes `k_μM^μ = 0`. The identity holds for the sum of all diagrams at a given order, not diagram by diagram; [§10.2.1](10-compton-mott-bhabha.md#1021-the-two-diagrams) meets this in Compton scattering, where each of the two diagrams alone violates it.

For `k = (ω, 0, 0, ω)` the identity reads `ωM⁰ − ωM³ = 0`, so `M⁰ = M³`: the timelike and longitudinal parts of the amplitude are equal.

**Example 8.19** (On the light cone the Ward identity says M⁰ = M³). The program builds a conserved amplitude `M = c₁ε₁ + c₂ε₂ + c₃k` with seeded complex coefficients for `k = (2, 0, 0, 2)`:

```text
--- Example 8.19: On the light cone the Ward identity says M^0 = M^3
k = (2, 0, 0, 2), M = c1 eps_1 + c2 eps_2 + c3 k with seeded complex c
  M^mu = (+0.8317-2.9001i, -0.3700-0.6182i, +0.9941+0.6721i, +0.8317-2.9001i)
  k_mu M^mu = < 1e-14;  M^0 - M^3 = < 1e-14
  |M^1|^2 + |M^2|^2 = 1.959010;  -g_mu nu M^mu M^nu* = 1.959010
```

The first and last components agree, and the covariant contraction equals the transverse sum `|c₁|² + |c₂|²`.

#### The −g Rule

Squaring and summing over the two physical polarizations,

    Σ_{λ=1,2}|ε_λ·M|² = |M¹|² + |M²|² = −|M⁰|² + |M¹|² + |M²|² + |M³|² = −g_{μν}M^μM^{ν*},

where the middle step adds `−|M⁰|² + |M³|² = 0`. So in any squared amplitude

    Σ_{λ=1,2} ε_λ^με_λ^{ν*} → −g^{μν}.

The left side is not covariant and depends on the frame through the choice of `ε_λ`. The right side is covariant and simple, and it turns polarization sums into traces in [§9.2.2](09-qed-tree-level.md#922-spin-sums-and-traces) and [§10.2.2](10-compton-mott-bhabha.md#1022-spin-sums-and-the-cross-section). In covariant language, `−g^{μν}` sums all four polarizations with their norms, and the timelike photon's `−|M⁰|²` cancels the longitudinal `+|M³|²`: debit and credit again.

**Example 8.20** (The −g rule needs the Ward identity). For `k = (|k|, 0.3, −1.2, 0.5)` and a seeded `M = c₁ε₁ + c₂ε₂ + c₃k`, the program compares the two sums, then breaks the identity by adding `3(1, 0, 0, 0)`:

```text
--- Example 8.20: The -g rule needs the Ward identity
Ward identity: |k.M| = < 1e-13 -> sum_pol |eps.M|^2 = 10.191900, -g_mu nu M^mu M^nu* = 10.191900
  with |k.M| = 4.002: 10.191900 vs 12.087557 (the -g_mu nu rule fails)
  |c1|^2 + |c2|^2 = 10.191900
```

The violation `|k·M| = 3|k| = 4.002` is checked. The physical sum does not change, since the transverse `ε_λ` have no time component, but the covariant rule does.

#### Where the Rule Fails

Adding a timelike piece `c(1, 0, 0, 0)` changes `−g_{μν}M^μM^{ν*}` by `−2c Re M⁰ − c²` and leaves the physical sum alone. Adding `ck` changes neither, because `k² = 0` and `k·M = 0`, so the amplitude stays conserved. Only violations of the Ward identity break the rule.

**Example 8.21** (Violations along the time axis and along k). The program sweeps `c` for both kinds of addition:

```text
--- Example 8.21: Violations along the time axis and along k
    c    timelike: phys      -g rule     -2c Re M^0 - c^2 + phys   along k: phys      -g rule
  -3.0    10.191900    -9.703757    -9.703757                  10.191900    10.191900
  -1.0    10.191900     5.560014     5.560014                  10.191900    10.191900
  +0.0    10.191900    10.191900    10.191900                  10.191900    10.191900
  +1.0    10.191900    12.823785    12.823785                  10.191900    10.191900
  +3.0    10.191900    12.087557    12.087557                  10.191900    10.191900
  Re M^0 = -1.815943: second agreement at c = -2 Re M^0 = +3.631886
```

With a timelike violation the covariant rule even turns negative at `c = −3`, and agrees with the physical sum again only by accident at `c = −2 Re M⁰ = 3.63`. Along `k` both columns are constant: a pure-gauge shift of a conserved amplitude is invisible.

#### Exercises

**Exercise 8.18.** For `M = c₁ε₁ + c₂ε₂ + c₃k` with real transverse `ε_λ = (0, ε_λ)` and `k² = 0`, show that both sums equal `|c₁|² + |c₂|²`.

<details><summary>Answer</summary>

`ε_λ·ε_{λ′} = −δ_{λλ′}`; `ε_λ·k` is minus the three-dimensional product of `ε_λ` and `k`, which vanishes; and `k·k = 0`. So `ε_λ·M = −c_λ` and the physical sum is `|c₁|² + |c₂|²`. Also `−M·M* = |c₁|² + |c₂|² − |c₃|²k² = |c₁|² + |c₂|²`.

</details>

**Exercise 8.19.** Show algebraically that `M → M + ck` leaves `−g_{μν}M^μM^{ν*}` unchanged when `k·M = 0`.

<details><summary>Answer</summary>

`−(M + ck)·(M + ck)* = −M·M* − c*(M·k) − c(k·M*) − |c|²k² = −M·M*`, since `k·M = 0` and `k² = 0`. This is the notebook's "try this" in closed form.

</details>

**Exercise 8.20.** The two Compton diagrams of [§10.2.1](10-compton-mott-bhabha.md#1021-the-two-diagrams) each violate `k_μM^μ = 0`. Why may the `−g` rule still be used for their sum, and not for one diagram alone?

<details><summary>Answer</summary>

The Ward identity expresses conservation of the full current, which at this order is the sum of both diagrams. For one diagram alone `−g^{μν}` would count the unphysical polarizations, as in Example 8.21; in the sum the violations cancel.

</details>

### 8.3.3 The Photon Propagator

The propagator is the inverse of the operator in the quadratic Lagrangian, as for the scalar field of [§4.3.1](04-propagators.md#431-a-greens-function-needs-a-boundary-condition). For the photon this inverse exists only after gauge fixing.

#### Inverting the Kinetic Operator

Integrating by parts, the gauge-fixed Lagrangian is `ℒ = ½A_μ[□g^{μν} − (1 − 1/ξ)∂^μ∂^ν]A_ν`. In momentum space (`∂ → −ik`) the operator is

    O^{μν}(k) = −k²g^{μν} + (1 − 1/ξ)k^μk^ν.

Its inverse is `D_{νρ} = −(g_{νρ} − (1 − ξ)k_νk_ρ/k²)/k²`: multiplying out, the terms proportional to `k^μk_ρ` have the coefficient `−(1 − ξ) − (1 − 1/ξ) + (1 − 1/ξ)(1 − ξ) = 0`. The propagator is `i` times the inverse, with the `iε` of [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced):

    ⟨0|T A_μ(x)A_ν(y)|0⟩ = ∫ d⁴k/(2π)⁴ · −i(g_{μν} − (1 − ξ)k_μk_ν/k²)/(k² + iε) · e^{−ik·(x−y)}.

In Feynman gauge (`ξ = 1`) it is `−ig_{μν}/(k² + iε)`, minus the metric times the massless scalar propagator; the opposite sign of its `00` component is the negative norm of the timelike photon. Landau gauge (`ξ → 0`) makes it transverse. Without gauge fixing (`1/ξ = 0`) the operator `−k²g^{μν} + k^μk^ν` annihilates `k_ν` and has no inverse. A gauge redundancy is a zero mode, a direction in field space with no restoring force, like solving for a position when only differences of positions enter.

**Example 8.22** (Inverting the photon's kinetic operator). For the off-shell `k = (1.3, 0.4, −0.2, 0.7)`, with `k² = 1`, the program multiplies `O` by the claimed inverse for three values of `ξ`, and then tries the operator without gauge fixing:

```text
--- Example 8.22: Inverting the photon's kinetic operator
k = (1.3, 0.4, -0.2, 0.7), k^2 = 1.000000
   xi     max |O D - 1|   D_00          D_11
   0.5   < 1e-14         -0.155000     +1.080000
   1.0   < 1e-14         -1.000000     +1.000000
   3.0   < 1e-14         -4.380000     +0.680000
no gauge fixing (1/xi = 0): det O = < 1e-13, O k_nu = < 1e-14
```

The product is the identity for every `ξ`, and the components depend on `ξ` (the program checks `D_11 = 1 + 0.16(1 − ξ)` by hand). Without gauge fixing the determinant vanishes and `k_ν` is the zero mode.

#### Gauge-Parameter Independence

Inside an amplitude the propagator connects two conserved currents, `J₁^μD_{μν}J₂^ν`. The `ξ`-dependent term is proportional to `k_μk_ν`, and `k_μJ^μ = 0` kills it: physical amplitudes do not depend on `ξ`. The Coulomb-gauge propagator, `i/|k|²` for `00` and `i(δ^{ij} − k^ik^j/|k|²)/(k² + iε)` for the spatial components, is not covariant, yet through `k⁰J⁰ = k·J` its instantaneous and transverse parts combine into the covariant `−J₁·J₂/k²`: the cancellation promised in [§8.2.1](#821-coulomb-gauge-and-transverse-photons).

**Example 8.23** (Conserved currents do not see the gauge parameter). The program builds two currents with `k·J = 0` by projecting out `k` from seeded random vectors, and two random currents, and evaluates `J₁^μD_{μν}J₂^ν/i` in three covariant gauges and in Coulomb gauge:

```text
--- Example 8.23: Conserved currents do not see the gauge parameter
J1 D J2 / i for conserved currents (k.J = 0) and for random ones:
   gauge                 conserved      random
  Landau,  xi = 0      +0.46428657   +0.31742271
  Feynman, xi = 1      +0.46428657   +1.45135068
  xi = 3               +0.46428657   +3.71920661
  Coulomb gauge        +0.46428657
  -J1.J2/k^2 = +0.46428657
```

For conserved currents all four gauges agree with `−J₁·J₂/k²`. For random currents the answer depends on the gauge, so computing in a general `ξ` and watching it drop out is a useful check of any calculation.

#### Exercises

**Exercise 8.21.** Show that the Landau-gauge propagator is transverse, `k^μD_{μν} = 0`.

<details><summary>Answer</summary>

With `ξ = 0`, `k^μ(g_{μν} − k_μk_ν/k²) = k_ν − k²k_ν/k² = 0`. The program finds `|k^μD_{μν}| < 10⁻¹⁴`.

</details>

**Exercise 8.22.** For two static point charges, `J_a^μ = (q_a, 0, 0, 0)` and `k = (0, k)`, show that `J₁^μD_{μν}J₂^ν/i = q₁q₂/|k|²` in every gauge, and identify its Fourier transform.

<details><summary>Answer</summary>

`k·J = 0` since `k⁰ = 0`, so the `ξ` term drops out. Then `−J₁·J₂/k² = −q₁q₂/(−|k|²) = q₁q₂/|k|²`, whose Fourier transform is `q₁q₂/(4πr)` (Example 8.10): the Coulomb energy, positive and repulsive for like charges. Vector exchange makes like charges repel; scalar exchange would make them attract.

</details>

## 8.4 The Casimir Effect

Normal ordering discards the zero-point energy, and nothing measurable is lost as long as the boundaries stay put. Move a boundary, and the zero-point energy changes by a finite amount. Casimir (1948) predicted that two uncharged, parallel conducting plates attract for this reason alone. This sub chapter computes the effect with the module's `casimir_mode_sum_finite_part` and turns it into laboratory numbers.

### 8.4.1 Zero-Point Energy Between Plates

The calculation is the three-dimensional version of the one in [§3.4.2](03-canonical-quantization.md#342-the-casimir-energy-in-one-dimension), with two polarizations and an integral over the momentum parallel to the plates.

#### From One Dimension to Three

[§3.4.2](03-canonical-quantization.md#342-the-casimir-energy-in-one-dimension) put a massless scalar field between two points a distance `L` apart. The modes `ω_n = nπ/L` have zero-point energy `½Σ_n ω_n`, which diverges. With a smooth damping `e^{−εω_n}`, and `t = επ/L`,

    E(L, ε) = (π/2L)[1/t² − 1/12 + t²/240 − …] = L/(2πε²) − π/(24L) + π³ε²/(480L³) + O(ε⁴).

The divergent term is proportional to `L`: it is an energy density times a length, the same density as the field outside, so it exerts no force. The finite remainder `−π/(24L)` is regulator independent; a lattice cutoff and zeta-function regularization gave the same number. Think of it as missing modes: the walls forbid the wavelengths that do not fit between them, and the energy those modes would have had is what changes with `L`.

**Example 8.24** (The one-dimensional Casimir energy, recalled). The program evaluates the module's `casimir_cutoff_finite_part` from [Chapter 3](03-canonical-quantization.md) at three cutoffs, and compares it with the first two terms of the expansion:

```text
--- Example 8.24: The one-dimensional Casimir energy, recalled
massless scalar between two points, L = 1: E(eps) - L/(2 pi eps^2) -> -pi/24 = -0.13089969
  eps = 0.10: -0.13025625   -pi/24 + pi^3 eps^2/480 = -0.13025373   difference -2.5e-06
  eps = 0.03: -0.13084158   -pi/24 + pi^3 eps^2/480 = -0.13084156   difference -2.0e-08
  eps = 0.01: -0.13089323   -pi/24 + pi^3 eps^2/480 = -0.13089323   difference -2.5e-10
```

The residual falls as `ε⁴`, and the program checks it against the next term, `−(π/2)(πε)⁴/6048`. Three dimensions will follow the same pattern: a bulk term proportional to the volume, a finite remainder, and corrections in powers of the cutoff.

#### Modes Between Conducting Plates

Take ideal conducting plates at `z = 0` and `z = a`, of area `A ≫ a²`. On an ideal conductor the tangential `E` and the normal `B` vanish. The modes between the plates have `k_z = nπ/a` and a free in-plane momentum `k`, with `ω_n = √(k² + (nπ/a)²)`. For `n ≥ 1` there are two polarizations: a TE mode, with `E` parallel to the plates and `∝ sin(nπz/a)`, which behaves like a Dirichlet scalar; and a TM mode, with `E_z ∝ cos(nπz/a)`, which behaves like a Neumann scalar. For `n = 0` the TE mode is `sin 0 = 0` and vanishes, while the TM mode, a uniform `E_z` between the plates, survives. So `n = 0` carries one polarization.

That single `n = 0` mode matters. Count the modes with `ω < Ω` per unit area: `N(Ω) = (1/2π)Σ′_n(Ω² − (nπ/a)²)`, where `Σ′` weights `n = 0` by `½`. Weyl's law says the count of a cavity grows like the volume, `aΩ³/(3π²)` here, plus a surface term `∝ Ω²` that depends on the boundary condition. A Dirichlet scalar has the surface term `−Ω²/(8π)` per unit area and a Neumann scalar `+Ω²/(8π)`. In the electromagnetic count they cancel.

**Example 8.25** (Counting modes between plates: no surface term). The program counts modes at `Ω = (M + ½)π/a`, between thresholds, for the electromagnetic field and for a single Dirichlet scalar:

```text
--- Example 8.25: Counting modes between plates: no surface term
modes with omega < Omega per unit area, a = 1, Omega = (M + 1/2) pi
     M    EM: N - a Omega^3/(3pi^2)   Omega/24     scalar (Dirichlet): (N - bulk)/Omega^2   -1/(8pi)
     10         1.374447              1.374447   -0.039157                         -0.039789
    100        13.155419             13.155419   -0.039723                         -0.039789
   1000       130.965144            130.965144   -0.039782                         -0.039789
```

At these `Ω` the sums close exactly, and the program checks them against the hand results: the electromagnetic excess is `Ω/24`, only linear in `Ω`, while the scalar's is `−Ω²/(8π) + Ω/48`, with a genuine surface term.

#### The Regulated Sum

The zero-point energy per unit area is a sum over `n` and an integral over the in-plane momentum, each mode contributing `½ω` per polarization:

    E/A = Σ′_{n≥0} ∫ d²k/(2π)² ω_n e^{−δω_n},

where the `n ≥ 1` terms carry `2 × ½ω` and the `½`-weighted `n = 0` term carries `1 × ½ω`. Polar coordinates in the plane and `k dk = ω dω` turn the integral into

    f(n) = (1/2π) ∫_{nπ/a}^∞ ω² e^{−δω} dω = (1/2π) e^{−δκ}(κ²/δ + 2κ/δ² + 2/δ³),    κ = nπ/a,

which is the closed form the module sums.

**Example 8.26** (The regulated in-plane integral f(n)). For `a = 1`, `δ = 0.1`, the program compares the closed form with two quadratures, over `ω` and over the in-plane `|k|`:

```text
--- Example 8.26: The regulated in-plane integral f(n)
a = 1, delta = 0.1: f(n) = (1/2pi) int_(n pi/a)^inf w^2 e^(-delta w) dw
   n    closed form       quadrature        2D integral int d^2k/(2pi)^2 w e^(-delta w)
   0   3.18309886e+02    3.18309886e+02    3.18309886e+02
   1   3.17007805e+02    3.17007805e+02    3.17007805e+02
   2   3.10032197e+02    3.10032197e+02    3.10032197e+02
   5   2.51744031e+02    2.51744031e+02    2.51744031e+02
```

Each term is about 300 and the sum about 3,000, while the answer we want is `−0.0137`. The terms change slowly with `n`, so the sum is close to an integral; the next section computes the difference.

#### Exercises

**Exercise 8.23.** Derive `E/A = −π²/(720a³)` by zeta-function regularization. Use `∫d²k/(2π)²(k² + κ²)^{1/2} = −κ³/(6π)` in dimensional regularization, the two polarizations of each `n ≥ 1`, and `ζ(−3) = −B₄/4 = 1/120`.

<details><summary>Answer</summary>

The `n = 0` term vanishes (`κ = 0`). Each `n ≥ 1` gives `2 × ½ × (−κ_n³/(6π)) = −π²n³/(6a³)`, so `E/A = −(π²/6a³)Σn³ → −(π²/6a³)ζ(−3) = −π²/(720a³)`. The program checks `ζ(−3) = 1/120` both from `B₄` and from `scipy.special.zeta`.

</details>

**Exercise 8.24.** The lattice regulator of [§3.4.3](03-canonical-quantization.md#343-a-lattice-regulator-and-regulator-independence) produced a boundary energy `−1/(2a)` independent of `L`. Why does the electromagnetic sum between plates have no such term, and why would it not matter if it did?

<details><summary>Answer</summary>

A term independent of the separation is a surface energy of the plates. For a Dirichlet scalar the sum starts at `n = 1`, and the missing `½f(0)` is such a term, cutoff dependent. In the electromagnetic sum the `n = 0` TM mode fills it in, as the mode count of Example 8.25 shows. Even if present, a term independent of `a` exerts no force.

</details>

### 8.4.2 Extracting the Finite Part

A sum of slowly varying terms is close to an integral. The Euler–Maclaurin formula makes "close" precise, term by term in the derivatives at the end point.

#### The Euler–Maclaurin Formula

For a smooth `f` that decays with all its derivatives,

    Σ′_{n=0}^∞ f(n) = ∫₀^∞ f(n) dn − Σ_{k≥1} (B_{2k}/(2k)!) f^{(2k−1)}(0),

with the Bernoulli numbers `B₂ = 1/6`, `B₄ = −1/30`, `B₆ = 1/42`. The ingredients come from `f′(n) = −(1/2π)(π/a)³n²e^{−cn}`, `c = δπ/a`. The integral is `(a/2π²)∫₀^∞ω³e^{−δω}dω = 3a/(π²δ⁴)`. The derivatives at zero are `f′(0) = 0`, `f‴(0) = −π²/a³` and `f⁽⁵⁾(0) = −6π⁴δ²/a⁵`. Therefore

    Σ′ f(n) = 3a/(π²δ⁴) − π²/(720a³) + π⁴δ²/(5040a⁵) + O(δ⁴).

The first term is `a` times the regulated vacuum energy density `2 × ½∫d³k/(2π)³ k e^{−δk} = 3/(π²δ⁴)`, the exponential-cutoff version of Example 8.15: the energy the slab would have without plates. It is proportional to `a`, so the field outside, with the same density, cancels its force. No term independent of `a` appears: the `n = 0` TM mode supplies exactly the half-weighted end term of the trapezoid, and the `B₂` correction multiplies `f′(0) = 0`. The finite `−π²/(720a³)` is the Casimir energy, and the rest vanishes with the regulator.

**Example 8.27** (The Euler–Maclaurin ingredients). The program computes `f′(0)` by a complex-step derivative, `f‴(0)` by central differences of `f′`, `f⁽⁵⁾(0)` from the Taylor series of `n²e^{−cn}`, and the integral by quadrature:

```text
--- Example 8.27: The Euler-Maclaurin ingredients
a = 1, delta = 0.1:
  f'(0) = < 1e-12    (the B2 term vanishes)
  f'''(0) = -9.869604   -pi^2/a^3 = -9.869604
  f^(5)(0) = -5.844545   -6 pi^4 delta^2/a^5 = -5.844545
  int_0^inf f(n) dn = 3039.6355   3a/(pi^2 delta^4) = 3039.6355
  terms: -B4/4! f'''(0) = -0.01370778   -B6/6! f^(5)(0) = 1.9327e-04
```

The `B₄` term alone is the Casimir energy, and the `B₆` term is the leading error at `δ = 0.1`. The integral, 3040, is the bulk term the module subtracts.

#### Convergence and Richardson Extrapolation

The module sums the closed form up to the mode where `e^{−δκ}` has fallen below `e^{−60}`, and subtracts the bulk term:

```python
n_max = int(60 * a / (np.pi * delta)) + 10
kappa = np.pi * np.arange(n_max + 1) / a
g = np.exp(-delta * kappa) * (kappa**2 / delta + 2 * kappa / delta**2 + 2 / delta**3)
weights = np.ones(n_max + 1)
weights[0] = 0.5
total = math.fsum(weights * g / (2 * np.pi))
return total - 3 * a / (np.pi**2 * delta**4)
```

At `δ = 0.025` the total is about `7.8 × 10⁵` and the answer `−0.0137`, so the subtraction cancels some eight digits. `math.fsum` adds the terms with a single rounding, so the sum itself loses nothing before that cancellation. The remaining error, `π⁴δ²/(5040a⁵)`, is a known power of `δ`, which is the situation Richardson extrapolation exploits (the computational-physics book, §1.3.2): `(4E(δ/2) − E(δ))/3` removes the `δ²` term.

**Example 8.28** (The Casimir energy from the regulated mode sum). The program tabulates the finite part against `δ`, extrapolates, and checks the `a⁻³` scaling at `a = 2`:

```text
--- Example 8.28: The Casimir energy from the regulated mode sum
Casimir energy per area between plates, a = 1: exact -pi^2/720 = -0.01370778
  delta    finite part   minus exact   predicted pi^4 delta^2/5040
  0.400  -0.01089929  2.808e-03     3.092e-03
  0.200  -0.01295342  7.544e-04     7.731e-04
  0.100  -0.01351570  1.921e-04     1.933e-04
  0.050  -0.01365954  4.824e-05     4.832e-05
  0.025  -0.01369571  1.207e-05     1.208e-05
  Richardson from delta = 0.05, 0.025: -0.01370777
  error / prediction at delta = 0.05: 0.9985
  a = 2, delta = 0.05: -0.00171196   -pi^2/(720 x 8) = -0.00171347
```

Each halving of `δ` divides the error by four, and at `δ = 0.05` it matches the predicted `π⁴δ²/5040` to 0.2 %; the remaining 0.2 % is the `O(δ⁴)` term. Richardson extrapolation gives `−π²/720` to `2 × 10⁻⁸`. At `a = 2` the finite part is one eighth of the `a = 1` value, up to its own `δ²` correction, `π⁴δ²/(5040 · 32)`.

#### Exercises

**Exercise 8.25.** Predict the error of the finite part at `δ = 0.1` and compare with the table.

<details><summary>Answer</summary>

`π⁴(0.1)²/5040 = 1.933 × 10⁻⁴`; the table shows `1.921 × 10⁻⁴`, within 0.6 %. The difference is the next, `δ⁴`, term, which is relatively four times larger at `δ = 0.1` than at `0.05`.

</details>

**Exercise 8.26.** Derive the Richardson weights `(4E(δ/2) − E(δ))/3` from `E(δ) = E₀ + Cδ² + O(δ⁴)`. How large should the residual be?

<details><summary>Answer</summary>

`4E(δ/2) − E(δ) = 3E₀ + (C − C)δ² + O(δ⁴)`. The residual is of order the `δ⁴` term at `δ = 0.05`, a few times `10⁻⁸`; the program finds `1.9 × 10⁻⁸`.

</details>

### 8.4.3 The Casimir Force in the Laboratory

With `ħ` and `c` restored, the Casimir energy and force become laboratory quantities. They are small, but they grow as `a⁻⁴` as the gap closes.

#### Restoring ħ and c

The energy per unit area must be `ħc` divided by a length cubed, so

    E/A = −π²ħc/(720a³),    P = −∂(E/A)/∂a = −π²ħc/(240a⁴).

The negative sign means attraction: fewer modes fit between the plates than outside, and the outside zero-point field pushes them together.

**Example 8.29** (The Casimir pressure in SI units). The program evaluates `casimir_energy_per_area_si` and `casimir_pressure_si`, and checks the pressure against a central-difference derivative of the energy:

```text
--- Example 8.29: The Casimir pressure in SI units
hbar c = 3.161527e-26 J m
a = 1 um: E/A = -0.4334 nJ/m^2; pressure -d(E/A)/da = -1.3001 mPa (attractive), |P| = pi^2 hbar c/(240 a^4) = 1.3001 mPa
a = 100 nm: P = 13.00 Pa
a = 10 nm:  P = 1.283 atm
```

At 1 μm the pressure is 1.30 mPa, about a hundred-millionth of an atmosphere. The `a⁻⁴` law multiplies it by `10⁴` at 100 nm and would reach an atmosphere near 10 nm, if the plates were still ideal there.

#### Sphere Against Plate

Parallel plates must be aligned to a small fraction of their gap, which Bressi et al. (2002) achieved. Lamoreaux (1997) measured the force between a sphere and a plate in the range 0.6 to 6 μm. For a sphere of radius `R ≫ a`, the **proximity-force approximation** treats each ring of the sphere as a small parallel plate at the local gap `h(ρ) = a + R − √(R² − ρ²)`. With `u = h − a` the ring area is `2πρ dρ = 2π(R − u)du`, and for `R ≫ a`

    F = ∫ 2πρ P(h) dρ ≈ 2πR ∫₀^∞ P(a + u) du = 2πR |E/A|(a) = π³ħcR/(360a³).

The sphere–plate force is `2πR` times the plate energy, not the plate pressure, and falls as `a⁻³`.

**Example 8.30** (Sphere against plate: the proximity-force approximation). For `R = 10 cm`, the program integrates the ring forces over the hemisphere and compares with `2πR|E/A|`:

```text
--- Example 8.30: Sphere against plate: the proximity-force approximation
sphere of radius R = 10 cm above a plate; F = int 2 pi rho P(h(rho)) d rho, h = a + R - sqrt(R^2 - rho^2)
    a        integrated force       2 pi R |E/A|(a)      ratio
   0.5 um    2.178374e-09 N        2.178382e-09 N     0.999997
   1.0 um    2.722961e-10 N        2.722977e-10 N     0.999994
   3.0 um    1.008495e-11 N        1.008510e-11 N     0.999985
```

The two agree to a few parts in `10⁶`, with a deviation that grows like `a/R`: nearly all the force comes from the part of the sphere within a few gaps of the plate. Forces of `10⁻¹⁰` N need a torsion pendulum or a cantilever.

#### Where the Ideal Formula Fails

Ideal plates reflect every mode, however high its frequency. A real metal reflects only below its **plasma frequency** `ω_p` and becomes transparent above it. The metal supplies a physical cutoff, as `e^{−δω}` did, and the finite part does not care about the cutoff as long as its wavelength is much shorter than the separation. The ideal formula holds for `a ≫ λ_p = 2πc/ω_p`; at smaller separations the true force falls well below it.

**Example 8.31** (Where real metals stop being mirrors). Taking a plasma energy of about 9 eV for gold, the program computes the plasma wavelength and compares it with three separations, the last being where the ideal pressure would reach one atmosphere (Exercise 8.27):

```text
--- Example 8.31: Where real metals stop being mirrors
gold, plasma energy hbar omega_p = 9.0 eV: plasma wavelength 2 pi c/omega_p = 137.8 nm
  a = 1000.00 nm: a / lambda_p =  7.259
  a =  100.00 nm: a / lambda_p =  0.726
  a =   10.64 nm: a / lambda_p =  0.077
```

At 1 μm the ideal formula is a good first approximation; at 10.64 nm the gap is less than a tenth of `λ_p`, and the "one atmosphere" is no prediction for real metals. Experiments compare with the Lifshitz theory, which uses the measured dielectric function of the metal and, at large separations, the thermal photons of the room.

#### Exercises

**Exercise 8.27.** At what separation would the ideal-plate pressure reach one atmosphere? Is the ideal formula trustworthy there?

<details><summary>Answer</summary>

`a = (π²ħc/(240 × 101325 Pa))^{1/4} = 10.64 nm`. That is far below the plasma wavelengths of metals (about 100 nm), so real plates are nowhere near ideal there, and the true pressure is much smaller.

</details>

**Exercise 8.28.** What force acts on plates of area 1 cm² that are 1 μm apart?

<details><summary>Answer</summary>

`F = 1.30 mPa × 10⁻⁴ m² = 1.30 × 10⁻⁷ N`, about the weight of 13 μg.

</details>

**Exercise 8.29.** A gold film 100 nm thick (density 19.3 g/cm³) lies above a gold plate. Compare its weight per unit area with the Casimir pressure at a 1 μm gap.

<details><summary>Answer</summary>

`ρgt = 19300 × 9.807 × 10⁻⁷ Pa = 18.93 mPa`, against 1.30 mPa: the Casimir pull is 6.9 % of the weight at 1 μm. Since it grows as `a⁻⁴`, it equals the weight near `a = (1.30/18.93)^{1/4} μm ≈ 0.51 μm`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- F. Mandl and G. Shaw, *Quantum Field Theory*, 2nd ed., Wiley, 2010.
- S. N. Gupta, *Theory of longitudinal photons in quantum electrodynamics*, Proceedings of the Physical Society A, 1950.
- K. Bleuler, *Eine neue Methode zur Behandlung der longitudinalen und skalaren Photonen*, Helvetica Physica Acta, 1950.
- H. B. G. Casimir, *On the attraction between two perfectly conducting plates*, Proceedings of the Koninklijke Nederlandse Akademie van Wetenschappen, 1948.
- S. K. Lamoreaux, *Demonstration of the Casimir force in the 0.6 to 6 μm range*, Physical Review Letters, 1997.
- G. Bressi, G. Carugno, R. Onofrio and G. Ruoso, *Measurement of the Casimir force between parallel metallic surfaces*, Physical Review Letters, 2002.
