# Chapter 8 — The Electromagnetic Field and Photons

The photon is the oldest quantum in physics. Planck's oscillators, Einstein's light quanta and the spontaneous emission of atoms all needed it long before anyone could write down its field theory. It is also the hardest of the free fields of this book to quantize. A scalar field has one component and one kind of particle. A Dirac field has four components and two spin states each for the particle and the antiparticle, and the Dirac equation itself removes the extra components. The vector potential `A_μ` has four components too, but a photon has only two polarizations, and nothing in a naive treatment of `A_μ` tells you which two. The other two components are not dynamical at all. One is fixed by a constraint, Gauss's law, and the other is pure redundancy: it can be changed at will without changing any electric or magnetic field. That redundancy, gauge invariance, is the central fact of this chapter and of the rest of the book.

There are two ways to deal with the redundancy, and this chapter takes both. The first fixes the gauge by the condition `∇·A = 0`, keeps only the two transverse polarizations, and quantizes them as two families of oscillators exactly as in Chapter 3. Every state has a positive norm, and the price is that Lorentz covariance is hidden. The second keeps all four components and manifest covariance, and the price is a space of states that includes states of negative norm. Gupta and Bleuler showed how to wall those off. The bridge between the two pictures is the **Ward identity**, `k_μM^μ = 0`. It is what allows every QED calculation in Chapters 9 to 11 to replace the sum over two physical polarizations by the simple covariant rule `Σ ε^με^{ν*} → −g^{μν}`, and the program of this chapter shows numerically that the rule fails the moment the identity is broken.

The chapter ends with a measurable consequence of the photon field's zero-point energy. Between two conducting plates the allowed modes change, and the change in their zero-point energy pulls the plates together. This is the **Casimir effect**, the three-dimensional version of the one-dimensional calculation of Chapter 3. A regulated mode sum, the Euler–Maclaurin formula and a Richardson extrapolation give `E/A = −π²/(720a³)` to eight digits, and restoring `ħc` gives a pressure of 1.30 mPa at a separation of 1 μm.

After this chapter you will be able to derive Maxwell's equations from a Lagrangian and count the photon's degrees of freedom, quantize the photon in Coulomb gauge and in Feynman gauge, explain why the negative-norm states of covariant quantization do no harm, derive the photon propagator in a general covariant gauge and show that its gauge-dependent part drops out, write down the QED Lagrangian by minimal coupling, and compute the Casimir energy and pressure. The units are Heaviside–Lorentz natural units, `ħ = c = 1` with `α = e²/4π`, and the metric is `(+, −, −, −)`. Here `e` is the charge of the Dirac particle the field describes: for the electron it is negative, `e = −|e|`, as in Peskin and Schroeder (1995). The spinors are those of Chapter 7, in the Dirac representation, normalized to `ūu = 2m`. Where the totally antisymmetric symbol appears, `ε^{0123} = +1`. The course module is `qft.py`. The functions of this chapter are `photon_polarizations`, `transverse_projector`, `photon_gram_matrix`, `casimir_mode_sum_finite_part`, `casimir_energy_per_area_si` and `casimir_pressure_si`, and the chapter's program `book/examples/ch08.py` checks every number quoted below. The notebook `notebooks/ch08-photons.ipynb` plots what the text describes in tables.

## 8.1 The Classical Maxwell Field

Before quantizing anything, we need the classical field theory in a form that quantization can start from: a Lagrangian density, its field equations and its canonical momenta. This sub chapter builds that Lagrangian from the field-strength tensor, counts the degrees of freedom it really carries, and couples it to the Dirac field of Chapter 7. The result, the QED Lagrangian, is the starting point of Chapter 9.

### 8.1.1 Maxwell's Equations from a Lagrangian

Chapter 2 introduced the Maxwell Lagrangian as an example of Noether's theorem and of the Belinfante improvement of the energy–momentum tensor. Here we take it as the theory to be quantized, and we first make sure that it really gives Maxwell's equations, in the units the rest of the book uses.

#### The Field-Strength Tensor

The electromagnetic potential is a four-vector field `A^μ = (φ, A)`, with the scalar potential `φ` and the vector potential `A`. Its lower-index form is `A_μ = (φ, −A)`. The fields are built from it as in any electromagnetism course,

    E = −∇φ − ∂_t A,    B = ∇ × A.

Both are packed into one antisymmetric tensor, the **field strength**,

    F_{μν} = ∂_μA_ν − ∂_νA_μ.

Its six independent components are exactly the six components of `E` and `B`. Take `μ = 0`, `ν = i`: `F_{0i} = ∂_tA_i − ∂_iA_0 = −∂_tA^i − ∂_iφ = E^i`. Take two spatial indices: `F_{12} = ∂_1A_2 − ∂_2A_1 = −(∂_xA^y − ∂_yA^x) = −B^z`, and in general `F_{ij} = −ε_{ijk}B^k`. Raising both indices with the metric flips the sign of the mixed components only, so `F^{0i} = −E^i` while `F^{ij} = F_{ij}`.

From a tensor one can form Lorentz scalars, and a scalar is what a Lagrangian density must be. With one `F` there is nothing (its trace vanishes by antisymmetry). With two there are two possibilities:

    F_{μν}F^{μν} = 2(B² − E²),    F_{μν}F̃^{μν} = −4 E·B,

where `F̃^{μν} = ½ε^{μνρσ}F_{ρσ}` is the **dual** tensor, which swaps the roles of `E` and `B`. The sign of the second invariant depends on the convention for `ε^{0123}`; with `ε^{0123} = +1` it is `−4E·B`. The first is a scalar, the second a pseudoscalar: it changes sign under parity, because `E` is a polar vector and `B` an axial one. A Lagrangian that should respect parity uses the first. In addition, `F F̃` is a total derivative, `∂_μ(ε^{μνρσ}A_ν∂_ρA_σ)`, so in an Abelian theory it would not change the field equations anyway.

**Example 8.1** (E, B and the invariants of F). The program builds the gradient `∂_μA_ν` of a static potential with the uniform fields `E = (0.3, −0.4, 1.2)` and `B = (0.5, 0.1, −0.7)`, using the module's `em_gradient_for_fields` (`A⁰ = −E·x`, `A = ½B × x`). It forms `F` with `em_field_strength`, reads `E` and `B` back off its components, and evaluates the two invariants and the Belinfante energy density of Chapter 2:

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

The top row of `F` is `E`, and the spatial block holds `B` with the pattern `F_{23} = −B^x`, `F_{31} = −B^y`, `F_{12} = −B^z`. Here `E² = 1.69` exceeds `B² = 0.75`, so `F_{μν}F^{μν}` is negative. In a frame where only an electric field exists the invariant is `−2E²`, in a frame where only a magnetic field exists it is `+2B²`, and no boost can turn one into the other: the sign of `F²` tells you which kind of field you have. The energy density `½(E² + B²) = 1.22` is the familiar one, and the Lagrangian density `½(E² − B²)` is its "kinetic minus potential" partner, with `E²` playing the role of the velocity squared.

#### Heaviside–Lorentz Natural Units

In SI units Coulomb's law reads `V = q₁q₂/(4πε₀r)`. Particle physicists use **Heaviside–Lorentz** units, in which `ε₀ = 1` and the factor `4π` stays in Coulomb's law instead of in Maxwell's equations. With `ħ = c = 1` as well, the potential energy of two unit charges is

    V(r) = e²/(4πr) = α/r,    α = e²/(4π) ≈ 1/137.036.

The dimensionless **fine-structure constant** `α` is the same number in every system of units. Only the relation between `e` and `α` changes: in Heaviside–Lorentz units `e = √(4πα) ≈ 0.303`, in Gaussian units `e = √α ≈ 0.085`. Whenever a formula in this book contains `e²`, it can be traded for `4πα`, and every QED cross section in Chapters 9 and 10 ends up as a power of `α`. To turn `α/r` into a laboratory energy, multiply by `ħc = 197.327 MeV·fm`.

The rationale is that Maxwell's equations become free of `4π`'s, as we will see in a moment, while Coulomb's law keeps the `4π` that belongs to it: it is the area of the unit sphere through which the flux of a point charge spreads. A metre stick graduated in centimetres or in inches measures the same table. Gaussian and Heaviside–Lorentz units likewise describe the same physics and only move the factor `4π` from one place to another.

**Example 8.2** (Heaviside–Lorentz charge and Coulomb energies). The program computes `e` from the CODATA value of `α` and evaluates `α ħc/r` at a nuclear distance and at the Bohr radius `a₀`. At the Bohr radius the Coulomb energy of two unit charges is, by definition, one Hartree:

```text
--- Example 8.2: Heaviside-Lorentz charge and Coulomb energies
alpha = 1/137.035999;  e = sqrt(4 pi alpha) = 0.30282212  (Gaussian units: e = sqrt(alpha) = 0.08542454)
V(r) = e^2/(4 pi r) = alpha hbar c / r:  r = 1 fm -> 1.43996 MeV;  r = a_0 -> 27.21139 eV
Hartree energy (CODATA) = 27.21139 eV
```

The program also checks `1.43996 MeV` against the SI form `e²/(4πε₀ · 1 fm)`. One formula spans six orders of magnitude: 1.44 MeV for two protons in contact in a nucleus, 27.2 eV for an electron and a proton an atom apart. The number `α ħc = 1.44 MeV·fm = 1.44 eV·nm` is worth remembering.

#### The Field Equations

The Maxwell Lagrangian density, coupled to an external current `J^μ = (ρ, J)`, is

    ℒ = −¼F_{μν}F^{μν} − J^μA_μ.

The first term is `½(E² − B²)` by Example 8.1. The second is `−ρφ + J·A`, the familiar interaction of a charge density with the scalar potential and of a current with the vector potential. To get the field equation, vary `A_ν`. The Euler–Lagrange equation of Chapter 2 needs two derivatives. The first is `∂ℒ/∂A_ν = −J^ν`. For the second, `F_{μν}F^{μν}` contains `∂_μA_ν` once in each `F`, and the two places contribute equally:

    ∂(F_{αβ}F^{αβ})/∂(∂_μA_ν) = 2F^{αβ} ∂F_{αβ}/∂(∂_μA_ν) = 2F^{αβ}(δ^μ_αδ^ν_β − δ^μ_βδ^ν_α) = 4F^{μν},

so `∂ℒ/∂(∂_μA_ν) = −F^{μν}`. The Euler–Lagrange equation `∂_μ(∂ℒ/∂(∂_μA_ν)) − ∂ℒ/∂A_ν = 0` becomes

    ∂_μF^{μν} = J^ν.

For `ν = 0` this is `∂_iF^{i0} = ∇·E = ρ`, Gauss's law. For `ν = i` it is `∂_tF^{0i} + ∂_jF^{ji} = J^i`, which is `−∂_tE + ∇ × B = J`, the Ampère–Maxwell law. No `4π` appears: that is the point of Heaviside–Lorentz units. The other two Maxwell equations, `∇·B = 0` and Faraday's law, are not field equations at all. They follow identically from `F = ∂A − ∂A`, as the **Bianchi identity**

    ∂_λF_{μν} + ∂_μF_{νλ} + ∂_νF_{λμ} = 0,

in which the six second derivatives of `A` cancel in pairs. Writing `E` and `B` in terms of potentials solves the homogeneous equations once and for all, and only the inhomogeneous ones remain to be imposed.

Taking `∂_ν` of the field equation gives `∂_ν∂_μF^{μν} = ∂_νJ^ν`. The left side vanishes, because a symmetric pair of derivatives is contracted with an antisymmetric tensor. So the equations are consistent only if the current is conserved, `∂_νJ^ν = 0`. Maxwell's equations do not allow charge to appear or vanish, and this is our first glimpse of the gauge invariance of the next section.

In vacuum, the field equation for `A` reads `□A^ν − ∂^ν(∂_μA^μ) = 0`, with `□ = ∂_μ∂^μ = ∂_t² − ∇²`. Insert a plane wave `A_μ = ε_μ cos(k·x)`. Each derivative brings down a `k`, and

    ∂_μF^{μν} = −(k²ε^ν − k^ν(k·ε)) cos(k·x).

The right side vanishes in two ways: if `k² = 0` and `k·ε = 0`, a light-like wave with a polarization orthogonal to `k`; or if `ε ∝ k`, whatever `k` is. The second solution has `F = 0` identically. It is not a wave at all but a disguised zero, a point the next section makes precise.

**Example 8.3** (Which plane waves solve the Maxwell equation). The program computes `∂_μF^{μν}` by nested central differences, with no use of the closed form, for four plane waves, and compares it with the prediction above:

```text
--- Example 8.3: Which plane waves solve the Maxwell equation
A_mu = eps_mu cos(k.x);  d_mu F^{mu nu} vs -(k^2 eps^nu - k^nu k.eps) cos(k.x)
  k^2 = 0, eps = (0, 1, 0, 0)  |d.F| = 0.0000   predicted 0.0000
  k^2 = 0, eps = (1, 0, 0, 0)  |d.F| = 0.8776   predicted 0.8776
  k^2 = 1, eps = (0, 1, 0, 0)  |d.F| = 1.1595   predicted 1.1595
  k^2 = 1, eps = k             |d.F| = 0.0000   predicted 0.0000
```

The light-like wave along `z` with a polarization along `x` is a solution: a light wave. With a timelike polarization the same `k` fails, because `k·ε ≠ 0`. An off-shell wave vector (`k² = 1`, a "massive" wave) fails too: Maxwell's equations have no massive solutions. The last line has `ε = k` and solves the equation trivially, with a vanishing field strength. Of the four possible polarizations of a light-like `k`, the field equation itself removes the one with `k·ε ≠ 0`. Another, `ε ∝ k`, survives the field equation but carries no field. That leaves two.

#### Exercises

**Exercise 8.1.** Derive `∂ℒ/∂(∂_μA_ν) = −F^{μν}` for `ℒ = −¼F_{αβ}F^{αβ}` by writing `F_{αβ}F^{αβ} = 2(∂_αA_β∂^αA^β − ∂_αA_β∂^βA^α)` first. Then show that the field equation in vacuum can be written `□A^ν − ∂^ν(∂·A) = 0`.

<details><summary>Answer</summary>

Expanding the product of the two antisymmetric combinations gives four terms that pair up into the form shown. Differentiating, `∂(∂_αA_β∂^αA^β)/∂(∂_μA_ν) = 2∂^μA^ν` and `∂(∂_αA_β∂^βA^α)/∂(∂_μA_ν) = 2∂^νA^μ`. So `∂(F²)/∂(∂_μA_ν) = 4(∂^μA^ν − ∂^νA^μ) = 4F^{μν}`, and `∂ℒ/∂(∂_μA_ν) = −F^{μν}`. Then `∂_μF^{μν} = ∂_μ∂^μA^ν − ∂^ν∂_μA^μ = □A^ν − ∂^ν(∂·A)`, which must vanish in vacuum.

</details>

**Exercise 8.2.** Write out the Bianchi identity for `(λ, μ, ν) = (1, 2, 3)` and for `(0, 1, 2)` in terms of `E` and `B`, and identify the two homogeneous Maxwell equations.

<details><summary>Answer</summary>

With `F_{ij} = −ε_{ijk}B^k`, the case `(1, 2, 3)` gives `−(∂_1B^1 + ∂_2B^2 + ∂_3B^3) = 0`, that is `∇·B = 0`. With `F_{0i} = E^i`, the case `(0, 1, 2)` gives `∂_0F_{12} + ∂_1F_{20} + ∂_2F_{01} = −∂_tB^z − ∂_xE^y + ∂_yE^x = 0`, the `z` component of `∇ × E = −∂_tB`. The cases `(0, 2, 3)` and `(0, 3, 1)` give the other two components of Faraday's law.

</details>

**Exercise 8.3.** Two protons touch in a nucleus, 1 fm apart. What is their Coulomb energy? Write the result in Gaussian units as well, and explain why the number is the same.

<details><summary>Answer</summary>

`V = α ħc/r = 197.327/137.036 MeV = 1.44 MeV`. In Gaussian units `V = e²/r` with `e² = αħc`; in Heaviside–Lorentz units `V = e²/(4πr)` with `e² = 4παħc`. The charge is defined differently, the energy is not. The program prints `1.4400 MeV`.

</details>

### 8.1.2 Gauge Invariance and Degrees of Freedom

The potential `A_μ` has four components at every point. The fields `E` and `B` have six, but they obey constraints. How many independent quantities does the electromagnetic field really carry, and which of them become photons? This section answers by two routes: by the redundancy of the potential, and by the structure of the canonical momenta.

#### Gauge Transformations

Replace the potential by

    A_μ → A_μ + ∂_μλ,

with any smooth function `λ(x)`. The field strength changes by `∂_μ∂_νλ − ∂_ν∂_μλ = 0`, because partial derivatives commute. So `E` and `B`, and with them the Maxwell term of the Lagrangian, do not change at all. This is a **gauge transformation**. The interaction term changes by `−J^μ∂_μλ = −∂_μ(J^μλ) + λ∂_μJ^μ`. The first piece is a total derivative, which does not change the action, and the second vanishes if the current is conserved. The whole Lagrangian is therefore gauge invariant exactly when `∂_μJ^μ = 0`, the condition the field equations already demanded.

It helps to think of `A_μ` as a description and of `F_{μν}` as the thing described. Altitude is measured from sea level, but one could measure it from the floor of the valley instead: every altitude changes, and no slope does. The potential is like the altitude, the field like the slope. A gauge transformation is a change of the reference level that may differ from point to point, and the physics lives in the quantities that do not care. In quantum mechanics the analogy becomes literal, as Section 8.1.3 shows: `λ` is tied to the choice of the phase of a charged wavefunction at each point of spacetime.

A gauge transformation is not a symmetry in the sense of Noether's theorem of Chapter 2. A symmetry maps one physical state to a different physical state with the same energy, such as a rotated configuration. A gauge transformation maps a description to another description of the *same* state. It is a **redundancy**, and a quantization that treats `A_μ` as four independent physical fields will count too many states. Sections 8.2 and 8.3 are two ways to avoid counting them, or to make them cancel.

**Example 8.4** (A gauge transformation leaves F unchanged). The program takes a polynomial potential `A_μ(x)` and the gauge function `λ = sin(1.1t − 0.4x) cos(0.8y + 0.3z) + 0.2xz`. It computes the gradient of `λ` and the field strengths of `A` and of `A + ∂λ` by central differences at one spacetime point:

```text
--- Example 8.4: A gauge transformation leaves F unchanged
at x = (0.2, -0.5, 0.3, 0.7): max |A' - A| = 0.9044, max |dA' - dA| = 0.4443
  max |F' - F| = < 1e-06   (E and B unchanged)
```

The potential changes by almost one unit and its derivatives by almost half a unit; the program checks that the change of `∂_μA_ν` is the Hessian `∂_μ∂_νλ` of the gauge function. The field strength is unchanged to the accuracy of the finite differences, because the Hessian is symmetric and `F` keeps only the antisymmetric part of `∂_μA_ν`. Everything measurable sits in that antisymmetric part.

#### The Missing Momentum of A₀

The canonical route of Chapter 3 begins with the momentum conjugate to each field. For the Maxwell field it is

    π^μ = ∂ℒ/∂(∂_0A_μ) = −F^{0μ}.

Since `F^{00} = 0` by antisymmetry, `π⁰ = 0` identically. The Lagrangian contains no time derivative of `A₀` at all: the scalar potential is not a dynamical variable with its own equation of motion, but an auxiliary field. Its "equation of motion" is Gauss's law `∇·E = ρ`, which contains no second time derivative and is therefore a **constraint** on the initial data rather than an evolution equation. The spatial components have `π^i = −F^{0i} = E^i`. Because `A_i = −A^i`, this means that the momentum conjugate to the vector potential `A` is `−E`: the electric field plays the role of a momentum and the vector potential the role of a coordinate, just as the velocity term `E² = (∂_tA + ∇φ)²` suggests.

The vanishing of `π⁰` is fatal to the naive canonical rule. One cannot impose `[A₀(x), π⁰(y)] = iδ³(x − y)` when `π⁰` is zero as an operator. This is the first sign that `A_μ` cannot be quantized as four independent fields, and both quantization schemes of this chapter begin by dealing with it.

**Example 8.5** (Canonical momenta: π⁰ = 0). The program differentiates the Maxwell Lagrangian of Example 8.1 numerically with respect to each `∂_0A_ν`:

```text
--- Example 8.5: Canonical momenta: pi^0 = 0
fields of Example 8.1: E = (+0.30, -0.40, +1.20)
pi^nu = dL/d(d_0 A_nu) = (+0.000000, +0.300000, -0.400000, +1.200000)
  pi^0 = 0: A_0 has no momentum;  pi^i = -F^{0i} = E^i
```

Since `ℒ` is quadratic in the gradients, the central difference is exact up to rounding. The momentum conjugate to `A₀` is exactly zero, and the momenta conjugate to the spatial components are the components of the electric field.

#### Counting Polarizations

Now count. Of the four components of `A_μ`, `A₀` has no momentum and is fixed in terms of the charges by Gauss's law. Of the remaining three, one combination can be changed at will by a gauge transformation: in momentum space, a gauge transformation shifts `A(k)` by a multiple of `k` itself. What remains are the components of `A(k)` perpendicular to `k`, two of them. The photon has two polarizations, as optics has always said.

A projector makes the count precise. The **transverse projector**

    P^{ij}(k) = δ^{ij} − k^ik^j/|k|²

removes from a vector its component along `k`. It satisfies `P² = P` and `Pk = 0`, its eigenvalues are 0 (eigenvector `k`) and 1 (every vector perpendicular to `k`), and its trace, the number of unit eigenvalues, is the number of physical polarizations. In `d` spacetime dimensions there are `d − 1` spatial directions, one of which is along `k`, so a gauge field has `d − 2` polarizations. In 4 dimensions that is 2; in 3 dimensions a photon has a single polarization; in the 11 dimensions of supergravity a gauge field has 9.

The counting is the reason a photon has no rest frame. A massive spin-1 particle at rest has three spin states, `m = −1, 0, +1`, and rotations mix all three. A massless particle has no rest frame in which to rotate it freely, and only the states of helicity `±1` survive (Section 8.2.1). Exercise 8.5 shows how a mass term restores the third state and destroys the gauge invariance at the same time.

**Example 8.6** (Counting polarizations in d dimensions). The program builds `δ^{ij} − k^ik^j/|k|²` in `d − 1` space dimensions for a seeded random `k` and finds its rank and trace:

```text
--- Example 8.6: Counting polarizations in d dimensions
  d   components   rank of delta^ij - k^i k^j/k^2   physical polarizations
   3       3            1                             1
   4       4            2                             2
   5       5            3                             3
   6       6            4                             4
  11      11            9                             9
```

The rank is always `d − 2`, and the trace agrees. Two of the `d` components are lost in every dimension, one to the constraint and one to the redundancy. The same "two fewer" will reappear in covariant quantization as two unphysical polarizations, timelike and longitudinal, whose effects cancel each other.

#### Exercises

**Exercise 8.4.** Show that a gauge field in `d` spacetime dimensions has `d − 2` polarizations, by counting components, constraints and gauge freedom, and by the rank of the Coulomb-gauge projector.

<details><summary>Answer</summary>

There are `d` components. `A₀` has no conjugate momentum and is fixed by Gauss's law, and one combination, the component of `A(k)` along `k`, is pure gauge. That leaves `d − 2`. In Coulomb gauge the polarization sum is the projector `δ^{ij} − k̂^ik̂^j` in `d − 1` space dimensions, which has rank `d − 2`: one eigenvalue 0 along `k̂` and `d − 2` eigenvalues 1. Example 8.6 checks this for `d = 3` to 11.

</details>

**Exercise 8.5.** Add a mass term to the Maxwell Lagrangian, `ℒ = −¼F² + ½m²A_μA^μ` (the Proca Lagrangian). Show that the mass term is not gauge invariant, derive the field equation, and show that it implies `∂_μA^μ = 0`. How many polarizations does a massive vector carry?

<details><summary>Answer</summary>

Under `A → A + ∂λ`, `A_μA^μ` changes by `2A^μ∂_μλ + (∂λ)²`, which is not a total derivative: the mass term breaks gauge invariance. The field equation is `∂_μF^{μν} + m²A^ν = 0`. Taking `∂_ν` kills the first term by antisymmetry and leaves `m²∂_νA^ν = 0`, so for `m ≠ 0` the Lorenz condition holds as a consequence. Of the four components, one is removed by that condition and none by gauge freedom, so a massive vector has three polarizations, the `2s + 1 = 3` of spin 1. Chapter 12 shows how a gauge field can acquire a mass without an explicit mass term, through the Higgs mechanism, and where its third polarization then comes from.

</details>

**Exercise 8.6.** Gauss's law contains no second time derivative. Show that if it holds at one time, the Ampère–Maxwell law and current conservation keep it true at all times.

<details><summary>Answer</summary>

Take the divergence of `∂_tE = ∇ × B − J`: `∂_t(∇·E) = −∇·J`, since the divergence of a curl vanishes. Current conservation, `∂_tρ + ∇·J = 0`, gives `∂_t(∇·E − ρ) = 0`. So the constraint, once imposed on the initial data, is preserved by the evolution. This is why it can be treated as a condition on states rather than as an equation of motion.

</details>

### 8.1.3 Minimal Coupling

So far the current `J^μ` was an external source. In QED it is the current of the Dirac field of Chapter 7, and the field equations of electrons and photons must be solved together. The rule that couples them is called **minimal coupling**, and it is forced on us by a single demand: that the phase of the electron field can be chosen independently at every point of spacetime.

#### The Covariant Derivative

The Dirac Lagrangian `ψ̄(iγ^μ∂_μ − m)ψ` of Chapter 7 is invariant under a global phase change `ψ → e^{iα}ψ`, with the same `α` everywhere. Its Noether current is `ψ̄γ^μψ`, conserved. Now let the phase depend on position, `α = α(x)`. The mass term `ψ̄ψ` is still invariant, since the phases cancel, but the derivative is not:

    ∂_μ(e^{iα}ψ) = e^{iα}(∂_μψ + i(∂_μα)ψ).

The extra term `i(∂_μα)ψ` spoils the invariance. To cancel it, introduce a vector field `A_μ` that shifts when the phase changes, and replace `∂_μ` by the **covariant derivative**

    D_μ = ∂_μ + ieA_μ,    with    ψ → e^{iα(x)}ψ,    A_μ → A_μ − (1/e)∂_μα.

Then `D_μψ → e^{iα}(∂_μψ + i(∂_μα)ψ + ieA_μψ − i(∂_μα)ψ) = e^{iα}D_μψ`: the covariant derivative of the field transforms exactly like the field itself, and anything built from `ψ̄` and `D_μψ` the way the free Lagrangian is built from `ψ̄` and `∂_μψ` is invariant. The new field shifts by a gradient, which is a gauge transformation of Section 8.1.2 with `λ = −α/e`. The field that local phase invariance requires is the electromagnetic potential.

The parameters-file analogy is apt here: gauge invariance is the freedom to choose a reference phase at each point. Imagine every observer in spacetime carrying a private clock that measures the phase of the electron field, with no agreement on where each clock's zero lies. Comparing the phase at two neighbouring points requires a rule for transporting a clock reading from one point to the other, and `A_μ` is that rule. The covariant derivative compares `ψ(x + dx)` with the transported `ψ(x)`, not with the raw value, and the comparison then means the same thing to every observer. The same idea appeared in the advanced quantum mechanics book, §5.3.1, where the Berry connection transports the phase of an eigenstate along a path in parameter space, and in §5.4.2 there, where the Aharonov–Bohm phase `e∮A·dx` is the observable remnant of the vector potential.

**Example 8.7** (The covariant derivative transforms like the field). The program takes a Dirac spinor field `ψ(x) = u(p) e^{−ip·x}(1 + 0.3 sin(x − z))`, with `u(p)` from the module's `dirac_spinor_u`, a non-uniform potential `A_μ(x)`, and the local phase `α(x) = 0.7 sin(t + 2x) + 0.4yz`. It computes `D_μψ` before and after the transformation by finite differences:

```text
--- Example 8.7: The covariant derivative transforms like the field
e = 0.30282, alpha(x) = 0.7 sin(t + 2x) + 0.4 y z, at x = (0.2, -0.5, 0.3, 0.7)
  max |D'psi' - e^(i alpha) D psi| = < 1e-08
  max |d psi' - e^(i alpha) d psi| = 1.0471  (the ordinary derivative is not covariant)
```

The covariant derivative picks up only the phase, to the accuracy of the differences. The ordinary derivative is off by a term of order one, which the program checks is exactly `i(∂_μα)ψ'`. That term is what the gauge field absorbs.

#### Curvature: [D_μ, D_ν] = ieF_{μν}

Two covariant derivatives do not commute. Acting on any charged field,

    [D_μ, D_ν]ψ = (∂_μ + ieA_μ)(∂_ν + ieA_ν)ψ − (μ ↔ ν) = ie(∂_μA_ν − ∂_νA_μ)ψ = ieF_{μν}ψ.

The second derivatives of `ψ` cancel, and so do the `A_μA_ν` terms and the terms with one `∂` on `ψ`; only the derivative of `A` survives. The field strength is the **curvature** of the connection `A_μ`. Transport a phase around a small parallelogram spanned by `dx^μ` and `dx^ν`: by Stokes's theorem `∮A_λdx^λ = F_{μν}dx^μdx^ν`, so the phase comes back multiplied by `exp(−ieF_{μν}dx^μdx^ν)`, just as a vector carried around a small loop on a sphere comes back rotated by an angle set by the curvature enclosed. This also explains why the Maxwell term is the natural kinetic term for `A_μ`: `F_{μν}` is the only first-derivative quantity of the connection that is gauge invariant, because the commutator of two covariant operators is covariant.

**Example 8.8** (The commutator of covariant derivatives is the field strength). For a charged scalar function and the potential of Example 8.7, the program evaluates all sixteen commutators `[D_μ, D_ν]φ` by nested finite differences and compares them with `ieF_{μν}φ`, where `F` is computed from the same `A_μ`:

```text
--- Example 8.8: The commutator of covariant derivatives is the field strength
[D_mu, D_nu] phi vs i e F_mu nu phi at x0: max deviation < 1e-06
  F_xz = -0.1000  ([D_x, D_z] phi)/(i e phi) = -0.1000
```

The potential contains `A_x = 0.5tz` in its lower components, so `F_{xz} = −∂_zA_x = −0.5t = −0.1` at `t = 0.2`, which the commutator reproduces. A pure-gauge potential `A_μ = ∂_μλ` would make every commutator vanish: a connection without curvature carries no field.

#### The QED Lagrangian and Its Current

Putting the pieces together gives the Lagrangian of quantum electrodynamics,

    ℒ_QED = ψ̄(iγ^μD_μ − m)ψ − ¼F_{μν}F^{μν} = ψ̄(i∂̸ − m)ψ − eψ̄γ^μψA_μ − ¼F_{μν}F^{μν}.

It is invariant under `ψ → e^{iα(x)}ψ`, `A_μ → A_μ − ∂_μα/e`. Comparing with the Lagrangian `−J^μA_μ` of Section 8.1.1 identifies the electromagnetic current,

    J^μ = eψ̄γ^μψ,

which is `e` times the Noether current of the global phase symmetry. Chapter 2 derived the analogous current `i(φ*∂^μφ − φ∂^μφ*)` for a complex scalar. The current is conserved by the Dirac equation, as the consistency of Maxwell's equations requires. The structure is rigid: once the matter field and its charge are given, local phase invariance fixes the coupling completely, with one constant `e` and no freedom to add, say, a term `ψ̄ψA_μA^μ` (which would not be gauge invariant). Only one interaction term appears, `−eψ̄γ^μψA_μ`, with three fields at one point. Chapter 9 turns it into the vertex `−ieγ^μ` of the Feynman rules.

The word "minimal" means that only the gauge-invariant terms of lowest dimension appear. One could add `ψ̄σ^{μν}ψF_{μν}`, a Pauli term that gives the electron an anomalous magnetic moment. It is gauge invariant but has a coupling of dimension `1/mass`, and in QED it is not put in by hand: Chapter 11 obtains the anomalous moment `α/2π` from loops of the minimal theory.

**Example 8.9** (The current of a Dirac plane wave). For a plane wave `ψ = u(p)e^{−ip·x}`, the current is `e ū(p)γ^μu(p)`. With the normalization `ūu = 2m` of Chapter 7, the Gordon decomposition gives `ūγ^μu = 2p^μ`. The program evaluates it for `p = (0.3, −0.2, 0.6)` and `m = 1`, using the module's `dirac_spinor_u`, `dirac_bar` and `dirac_gamma_matrices`:

```text
--- Example 8.9: The current of a Dirac plane wave
  spin 0: ubar gamma^mu u = (2.441311, 0.600000, -0.400000, 1.200000);  2 p^mu = (2.441311, 0.600000, -0.400000, 1.200000)
  spin 1: ubar gamma^mu u = (2.441311, 0.600000, -0.400000, 1.200000);  2 p^mu = (2.441311, 0.600000, -0.400000, 1.200000)
  charge density e ubar gamma^0 u = e u^dag u = 2 E e = 0.739283
```

Both spin states carry the current `2p^μ` per unit normalization: a charge density `2E` and a current `2p`, so the charge moves with the velocity `p/E`, as a classical charge would. The factor `2E` is the relativistic normalization of Chapter 3, which makes the density transform as the time component of a four-vector.

#### Exercises

**Exercise 8.7.** Verify directly that `ℒ_QED` is invariant under the local transformation, term by term. Which term would fail if the photon field did not shift?

<details><summary>Answer</summary>

`ψ̄ → ψ̄e^{−iα}`, and `D_μψ → e^{iα}D_μψ`, so `ψ̄iγ^μD_μψ` and `mψ̄ψ` are invariant. `F_{μν}` is invariant under `A → A − ∂α/e` (Example 8.4). Without the shift of `A`, the kinetic term would change by `−ψ̄γ^μψ ∂_μα`, which is `∂_μα` times the Noether current, and is not a total derivative for general `α`.

</details>

**Exercise 8.8.** A complex scalar field of charge `q` has `ℒ = (D_μφ)*(D^μφ) − m²|φ|²` with `D_μ = ∂_μ + iqA_μ`. Find its electromagnetic current `J^ν = −∂ℒ/∂A_ν`, and compare it with the Noether current of Chapter 2. What is new?

<details><summary>Answer</summary>

`∂ℒ/∂A_ν = (−iqφ*)(D^νφ) + (D^νφ)*(iqφ)`, so `J^ν = iq(φ*D^νφ − φ(D^νφ)*)`. At `A = 0` it is `q` times the Noether current `i(φ*∂^νφ − φ∂^νφ*)`. What is new is that the current depends on `A` itself: it contains the term `−2q²A^ν|φ|²`. Scalar QED therefore has a two-photon "seagull" vertex `φ*φA_μA^μ`, which spinor QED does not.

</details>

**Exercise 8.9.** Compute `[D_μ, D_ν]` for a pure-gauge potential `A_μ = ∂_μλ`, and interpret the result as a statement about transporting a phase around a closed loop.

<details><summary>Answer</summary>

`F_{μν} = 0`, so the commutator vanishes. The phase acquired around any contractible closed loop is `exp(−ie∮A_μdx^μ) = exp(−ie∮dλ) = 1`, so a pure-gauge potential can be removed everywhere (on a simply connected region) by redefining the phase of `ψ`. The Aharonov–Bohm setup of the advanced quantum mechanics book, §5.4.2, evades this only because its region is not simply connected.

</details>

## 8.2 Quantizing the Photon in Coulomb Gauge

The most direct way to quantize a theory with a redundancy is to remove the redundancy first. Fix the gauge completely, solve the constraint, and quantize only what is left. For electromagnetism the convenient choice is the **Coulomb gauge**, `∇·A = 0`. What remains is two transverse polarizations for every wave vector, each an oscillator of frequency `|k|`, and the photon is the quantum of those oscillators. This is the picture of the quantum mechanics book, §1.1.1, where black-body radiation was counted as two polarizations per cavity mode, and of the advanced quantum mechanics book, §4.4.2, where the same oscillators made atoms decay. Here it is derived from the Lagrangian.

### 8.2.1 Coulomb Gauge and Transverse Photons

Choosing a gauge means choosing one description from each family of equivalent potentials. The Coulomb gauge chooses the one whose vector potential has no divergence. Any potential can be brought to this form: if `∇·A ≠ 0`, apply a gauge transformation with `∇²λ = −∇·A`, which a Poisson solver always provides.

#### Fixing ∇·A = 0 and the Instantaneous Coulomb Potential

In Coulomb gauge Gauss's law, `∇·E = ρ` with `E = −∇A⁰ − ∂_tA`, becomes

    −∇²A⁰ = ρ,    A⁰(t, x) = ∫ d³y ρ(t, y)/(4π|x − y|),

because `∇·∂_tA = ∂_t(∇·A) = 0`. The scalar potential is not an independent field at all: at every instant it is the Coulomb potential of the charges at that instant. In momentum space the solution is `A⁰(k) = ρ(k)/|k|²`, and the factor `1/|k|²` is the Fourier transform of `1/(4πr)`. Substituting it back, the Hamiltonian splits into two pieces,

    H = ½∫ d³x (E_⊥² + B²) + ½∫ d³x d³y ρ(x)ρ(y)/(4π|x − y|),

where `E_⊥ = −∂_tA` is the transverse part of the electric field. The first piece is the energy of the radiation, which we are about to quantize. The second is the Coulomb energy of the charges, an instantaneous action at a distance between them.

The instantaneous potential seems to contradict relativity: move a charge here, and `A⁰` changes everywhere at once. But `A⁰` is not observable by itself. The fields `E` and `B` are, and the transverse field `A` also responds to a moving charge, through a term that exactly cancels the instantaneous part of `E` outside the light cone. The cancellation is not visible in Coulomb gauge, which is the price of the gauge: covariance and causality are present, but hidden. Section 8.3.3 shows the cancellation at work in the photon propagator, where the Coulomb-gauge and covariant propagators give the same answer for every conserved current.

**Example 8.10** (The Coulomb potential from 1/k²). The program checks the Fourier pair `1/|k|² ↔ 1/(4πr)` with a smeared charge, a Gaussian cloud of unit charge and width `σ = 0.2`, for which `ρ(k) = e^{−k²σ²/2}`. It evaluates `∫d³k/(2π)³ e^{ik·r}ρ(k)/k²` with the module's `radial_fourier_3d` from Chapter 1, multiplies by `4πr`, and compares with the potential of a Gaussian cloud from Gauss's law, `erf(r/(σ√2))/(4πr)`:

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

Inside the cloud, `4πrV` grows as more of the charge is enclosed; beyond a few `σ` it is 1, and the potential is the pure Coulomb `1/(4πr)`. The smearing keeps the Fourier integral convergent. Without it the integrand `sin(kr)/k` decays only like `1/k` and the integral converges slowly and conditionally. The equivalence holds to eight digits, and it is the same statement as Gauss's law: `1/|k|²` in momentum space is a point charge's potential in position space.

#### Two Transverse Polarizations

With the charges removed (or their Coulomb energy set aside), the vector potential obeys `□A = 0` and `∇·A = 0`. A plane wave `ε e^{−ik·x}` solves the first if `k² = 0`, that is `k⁰ = |k|`, and the second if `k·ε = 0`. For each `k` there are two independent transverse **polarization vectors** `ε_λ(k)`, `λ = 1, 2`. Chosen real and orthonormal, they form with `k̂ = k/|k|` an orthonormal basis of space, and completeness of that basis gives the **polarization sum**

    Σ_{λ=1,2} ε_λ^i ε_λ^j = δ^{ij} − k^ik^j/|k|² = P^{ij}(k),

the transverse projector of Section 8.1.2. The module builds the two vectors by the Gram–Schmidt process:

```python
def photon_polarizations(k3):
    k = np.asarray(k3, dtype=float)
    khat = k / np.linalg.norm(k)
    trial = np.array([1.0, 0.0, 0.0]) if abs(khat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = trial - (trial @ khat) * khat
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(khat, e1)
    return np.array([e1, e2])
```

A trial vector that is not nearly parallel to `k` is stripped of its component along `k̂` and normalized, and `ε₂ = k̂ × ε₁` completes the right-handed triad `(ε₁, ε₂, k̂)`. The test on `|k̂_x|` avoids subtracting two nearly equal vectors, which would lose digits when `k` lies close to the `x` axis.

**Example 8.11** (Two transverse polarizations). For `k = (0.3, −1.2, 0.5)` the program computes the two vectors, their dot products, their outer-product sum against `transverse_projector`, and the eigenvalues of the projector. These are the numbers of the worked example in THEORY.md:

```text
--- Example 8.11: Two transverse polarizations
k = (0.3, -1.2, 0.5), |k| = 1.334166
  eps_1 = (+0.974391, +0.207563, -0.086484),  eps_2 = (+0.000000, +0.384615, +0.923077)
  eps_a . eps_b = [[1.000000, 0.000000], [0.000000, 1.000000]]
  max |sum eps^i eps^j - (delta^ij - k^i k^j/k^2)| = < 1e-13, max |eps.k| = < 1e-13
  eigenvalues of the transverse projector: +0.000000, +1.000000, +1.000000 -> 2 physical polarizations
```

The trial vector `x̂` gave `ε₁`, mostly along `x`. Then `ε₂ = k̂ × ε₁` has no `x` component, by the geometry of this particular `k`. The two vectors are orthonormal and orthogonal to `k`, and their outer products add up to the projector to rounding. The projector's spectrum `0, 1, 1` is the count of Section 8.1.2 once more: one direction removed, two kept. The choice of `ε₁` and `ε₂` is not unique: any rotation of the pair about `k̂` gives an equally good basis, and the sum `P^{ij}` is the same for all of them. Physical results depend only on the sum, or on a particular polarization the experiment selects.

#### Helicity

Linear polarizations are not the only basis. The combinations

    ε_± = (ε₁ ± iε₂)/√2

describe circularly polarized light, and they are the natural basis for spin. The spin-1 matrices acting on three-vectors are `(S_i)_{jk} = −iε_{ijk}`, and the **helicity** is the component of spin along the direction of motion, `h = k̂·S`. Acting on a vector `v`, `(k̂·S)v = ik̂ × v`. With `k̂ × ε₁ = ε₂` and `k̂ × ε₂ = −ε₁`, one finds `(k̂·S)ε_± = ±ε_±`. The photon states have helicity `+1` and `−1`. The third eigenvector of `k̂·S`, `k̂` itself with helicity 0, is exactly the longitudinal polarization that the transversality condition removes. A rotation by an angle `φ` about `k̂` multiplies a state of helicity `h` by `e^{−ihφ}`, which is how a quantum state of definite angular momentum must transform.

The two helicities are the photon's spin states, but they are not two of three states of a spin-1 multiplet, as they would be for a massive particle. For a massless particle, helicity is Lorentz invariant: no boost can overtake a photon and reverse its direction of motion relative to its spin. Each helicity is therefore separately invariant, and only parity relates the two. A theory that violates parity could even contain only one of them; neutrinos come close.

**Example 8.12** (Helicity of the circular polarizations). For the same `k`, the program builds `k̂·S`, applies it to `ε_±` and to `k̂`, and rotates `ε₊` by `φ = 0.7` about `k̂` with the module's `rotation_matrix`:

```text
--- Example 8.12: Helicity of the circular polarizations
eigenvalues of k.S (spin-1 matrices (S_i)_jk = -i eps_ijk): -1.000000, +0.000000, +1.000000
  (k.S) eps_+ = +1.000000 eps_+,  (k.S) eps_- = -1.000000 eps_-
  (k.S) khat  = +0.000000 khat  (the longitudinal state, absent for a photon)
  rotation by phi = 0.7 about k: eps_+ -> +0.764842-0.644218i times eps_+  (e^(-i phi) = +0.764842-0.644218i)
```

The helicity operator has the three eigenvalues of spin 1, and the photon uses the outer two. Under a rotation about its own direction of motion a circular polarization does not change its shape. It only picks up the phase `e^{−iφ}`, the signature of one unit of angular momentum along `k`. A rotated linear polarization, by contrast, turns into a mixture of `ε₁` and `ε₂`.

#### Exercises

**Exercise 8.10.** Prove the polarization sum `Σ_λ ε_λ^iε_λ^j = δ^{ij} − k̂^ik̂^j` from the completeness of the orthonormal basis `(ε₁, ε₂, k̂)`. Does it also hold for the circular basis `ε_±` if the sum is written `Σ_λ ε_λ^i ε_λ^{j*}`?

<details><summary>Answer</summary>

For any orthonormal basis `e_a` of three-space, `Σ_a e_a^ie_a^j = δ^{ij}`. Remove the term `a = k̂` to get the result. For a complex orthonormal basis the completeness relation is `Σ_a e_a^ie_a^{j*} = δ^{ij}`; the `ε_±` are orthonormal in the Hermitian sense and span the same plane as `ε₁, ε₂`, so `Σ_± ε_±^iε_±^{j*} = δ^{ij} − k̂^ik̂^j` as well. The complex conjugate is essential: without it, `Σ_± ε_±^iε_±^j = ε₁^iε₁^j·0 + …` gives a different matrix.

</details>

**Exercise 8.11.** Derive the potential of a Gaussian charge cloud of unit charge and width `σ`, `ρ(r) = e^{−r²/(2σ²)}/(2πσ²)^{3/2}`, from Gauss's law, and confirm the column `erf(r/(σ√2))` of Example 8.10.

<details><summary>Answer</summary>

The radial field at `r` is `Q(r)/(4πr²)`, where `Q(r)` is the enclosed charge. For a Gaussian `Q(r) = erf(r/(σ√2)) − √(2/π)(r/σ)e^{−r²/(2σ²)}`. Integrating `−dV/dr = Q/(4πr²)` from infinity gives `V(r) = erf(r/(σ√2))/(4πr)`, as one checks by differentiating: `d/dr[erf(r/(σ√2))/r] = −Q(r)/r²`. So `4πrV = erf(r/(σ√2))`, which is 0.68268949 at `r = σ`, the familiar one-standard-deviation probability of a Gaussian.

</details>

**Exercise 8.12.** Show that `(k̂·S)ε₋ = −ε₋`. A massive spin-1 particle moving along `k̂` also has a state of helicity 0. Which polarization vector does it have, and why is that state missing for the photon?

<details><summary>Answer</summary>

`(k̂·S)ε₋ = ik̂ × (ε₁ − iε₂)/√2 = i(ε₂ + iε₁)/√2 = (−ε₁ + iε₂)/√2 = −ε₋`. The helicity-0 state of a massive vector has the longitudinal polarization `ε_L = (|k|, Ek̂)/m`, which satisfies `k·ε_L = 0` and `ε_L² = −1`. For a photon the transversality condition `k·ε = 0` in Coulomb gauge excludes it; in covariant language, as `m → 0`, `ε_L` approaches `k^μ/m`, a pure-gauge direction that decouples from conserved currents (Section 8.3.2).

</details>

### 8.2.2 Mode Expansion and Fock Space

Each transverse plane wave is a harmonic oscillator, and quantizing the field means quantizing every one of them. The construction repeats Chapter 3 almost line by line, with one extra label, the polarization, and with one new feature in the commutator, the transverse delta function.

#### The Mode Expansion

The quantized radiation field in Coulomb gauge is

    A(x) = ∫ d³k/((2π)³√(2|k|)) Σ_{λ=1,2} ( ε_λ(k) a_{k,λ} e^{−ik·x} + ε_λ(k)* a†_{k,λ} e^{ik·x} ),    k⁰ = |k|,

with

    [a_{k,λ}, a†_{q,λ′}] = (2π)³δ³(k − q) δ_{λλ′},    [a_{k,λ}, a_{q,λ′}] = 0.

Compare it with the scalar field of Chapter 3. The measure `d³k/((2π)³√(2|k|))` is the same with `m = 0`, and the positive-frequency part `e^{−ik·x}` comes with the annihilation operator, as before. What is new is the polarization vector, which carries the vector index of `A`, and the sum over two polarizations. In the parameters-file picture of a field as a mattress of springs, the photon field is a mattress whose springs can only vibrate sideways: each spring has two transverse directions of motion and no longitudinal one.

The canonical commutator is where the gauge condition shows. The naive rule `[A^i(x), −E^j(y)] = iδ^{ij}δ³(x − y)` at equal times is inconsistent with `∇·A = 0`: the divergence of the left side with respect to `x` vanishes, and that of the right side does not. The mode expansion, with `E = −∂_tA`, gives instead

    [A^i(t, x), E^j(t, y)] = −i δ^{ij}_⊥(x − y),    δ^{ij}_⊥(x) = ∫ d³k/(2π)³ (δ^{ij} − k^ik^j/|k|²) e^{ik·x}.

The **transverse delta function** is the ordinary delta function with the longitudinal part projected out. Its divergence vanishes, so the commutator respects the gauge condition. In momentum space it is just the projector `P^{ij}(k)`, which is why the polarization sum of Section 8.2.1 appears whenever a commutator or a propagator is computed.

**Example 8.13** (Splitting a vector field mode into transverse and longitudinal parts). Every Fourier mode of a vector field splits into a part perpendicular to `k`, which survives in Coulomb gauge, and a part along `k`, which a gradient can produce and a gauge transformation can remove. This is the Helmholtz decomposition, mode by mode. The program applies `P = transverse_projector(k)` to a seeded random vector:

```text
--- Example 8.13: Splitting a vector field mode into transverse and longitudinal parts
k = (0.3, -1.2, 0.5), random v = (+1.8268, -3.0783, +0.9581)
  P v = (+1.0311, +0.1044, -0.3681),  (1 - P) v = (+0.7957, -3.1827, +1.3261)
  k.(P v) = < 1e-14;  |(1 - P) v x k| = < 1e-14
  max |P^2 - P| = < 1e-14;  P (i k chi) = 0: < 1e-14
```

The transverse part is orthogonal to `k`, the longitudinal part is parallel to it, and the two add up to `v` with their squared lengths adding as well, which the program checks. The projector is idempotent and annihilates the Fourier transform `ikχ` of any gradient `∇χ`. In position space this is the statement that `δ^{ij}_⊥` removes gradients and keeps curls.

#### Photons: Energy, Momentum and Number

Insert the mode expansion into `H = ½∫d³x(E² + B²)` and `P = ∫d³x E × B`. The spatial integrals produce delta functions that set the two wave vectors equal or opposite, the polarization vectors combine through their orthonormality, and the terms with two creation or two annihilation operators cancel between `E²` and `B²`, exactly as for the scalar field. The result is

    H = Σ_λ ∫ d³k/(2π)³ |k| ( a†_{k,λ}a_{k,λ} + ½[a_{k,λ}, a†_{k,λ}] ),    P = Σ_λ ∫ d³k/(2π)³ k a†_{k,λ}a_{k,λ}.

The vacuum `|0⟩` is annihilated by every `a_{k,λ}`. The one-photon state `|k, λ⟩ = √(2|k|) a†_{k,λ}|0⟩` has energy `|k|`, momentum `k` and helicity or linear polarization `λ`. Since the `a†` commute, multi-photon states are symmetric: photons are bosons, which is what makes lasers and black-body radiation possible. The number operator `N = Σ_λ∫d³k/(2π)³ a†a` counts photons, and in the free theory it commutes with `H`. In QED it does not, since the vertex `−eψ̄γ^μψA_μ` creates and destroys single photons.

Restoring units, a photon of wavelength `λ` has energy `ħω = hc/λ` and momentum `ħk = h/λ`, Einstein's and de Broglie's relations of the quantum mechanics book, §1.2.2. A classical light wave is a coherent state with an enormous number of photons, in which the quantum graininess is invisible.

**Example 8.14** (Counting the photons in a laser beam). A green laser pointer emits `P = 1 mW` at 532 nm. The program computes the photon energy, the photon rate `P/ħω` and the force `P/c` the beam exerts on an absorber, which must equal the photon rate times the momentum per photon:

```text
--- Example 8.14: Counting the photons in a laser beam
P = 1 mW at 532 nm: hbar omega = 2.3305 eV = 3.7339e-19 J
  photons per second = 2.6782e+15;  radiation force if absorbed P/c = 3.3356 pN
```

The program checks the photon energy against `1239.84 eV·nm/λ`. About `2.7 × 10¹⁵` photons leave the pointer every second, and in a nanosecond pulse of the same power there would still be millions. This is why the occupation numbers of a laser mode are huge and the field behaves classically. The force, 3.3 pN, is the summed momentum of the photons, `N ħk`, and it is used in optical tweezers to hold micron-sized beads.

#### The Zero-Point Energy

The term `½[a, a†] = ½(2π)³δ³(0)` in `H` is the zero-point energy `½|k|` of every mode, times the volume `V = (2π)³δ³(0)` of space. It is infinite twice over: because space is infinite, which is harmless since an energy density is what matters, and because the modes go up to arbitrarily high `|k|`. With a cutoff `Λ` on `|k|`, the zero-point energy density of the photon field is

    ρ₀ = 2 × ½ ∫_{|k|<Λ} d³k/(2π)³ |k| = (1/2π²) ∫₀^Λ k³ dk = Λ⁴/(8π²).

The factor 2 counts the polarizations. As in Chapter 3, normal ordering removes it: `:H:` puts every `a†` to the left and has `:H:|0⟩ = 0`. This is like setting the zero of a scale with an empty pan, legitimate whenever only energy differences are measured, which is always the case without gravity. What normal ordering cannot remove is a *difference* between two zero-point energies, for example between the field with and without two conducting plates in it. That difference is the subject of Section 8.4.

**Example 8.15** (The zero-point energy density with a cutoff). The program checks `Λ⁴/(8π²)` by numerical integration at `Λ = 1`. It then puts in a cutoff at a wavelength of 100 nm, about where real metals stop reflecting (Section 8.4.3), and compares the result with the Casimir energy per unit volume between two plates 1 μm apart, `|E/A|/a`:

```text
--- Example 8.15: The zero-point energy density with a cutoff
rho_0 = 2 x (1/2) int_{|k|<L} d^3k/(2pi)^3 |k| = L^4/(8 pi^2):  L = 1 -> 0.01266515  vs 1/(8 pi^2) = 0.01266515
cutoff at wavelength 100 nm (L = 6.2832e+07 /m): rho_0 = hbar c L^4/(8 pi^2) = 6.2406e+03 J/m^3
  compare the Casimir energy per volume between plates 1 um apart: 4.3338e-04 J/m^3
```

Even with this modest cutoff the zero-point energy density, `6.2 × 10³ J/m³`, exceeds the Casimir energy density by a factor of about `10⁷`. It grows as the fourth power of the cutoff, while the Casimir energy does not depend on it at all. Finding the small, cutoff-independent number inside the huge, cutoff-dependent one is the technical problem of Section 8.4.2.

#### Exercises

**Exercise 8.13.** An FM radio transmitter radiates 50 kW at 100 MHz. How many photons per second does it emit, and what is the energy of each? Why is a quantum description of radio waves never needed in practice?

<details><summary>Answer</summary>

`ħω = hf = 4.136 × 10⁻⁷ eV`, so the rate is `P/(hf) = 5 × 10⁴ W/(6.626 × 10⁻³⁴ J s × 10⁸ Hz) = 7.55 × 10²⁹` photons per second. The occupation numbers of the radiated modes are enormous, and the photon energy is far below the thermal energy `k_BT ≈ 0.025 eV` at room temperature, so the field is classical in every practical sense.

</details>

**Exercise 8.14.** Derive the commutator `[A^i(t, x), E^j(t, y)] = −iδ^{ij}_⊥(x − y)` from the mode expansion, with `E = −∂_tA` for the free field.

<details><summary>Answer</summary>

`E = ∫d³k/((2π)³√(2|k|)) Σ_λ(i|k|ε_λa e^{−ik·x} − i|k|ε_λ*a† e^{ik·x})`. In the commutator only the `a`–`a†` and `a†`–`a` pairs survive. At equal times each gives `−(i/2)∫d³k/(2π)³ Σ_λ ε_λ^iε_λ^{j*} e^{±ik·(x−y)}`. Using `Σ_λε_λ^iε_λ^{j*} = P^{ij}(k)`, which is even in `k`, the two terms add to `−i∫d³k/(2π)³P^{ij}(k)e^{ik·(x−y)} = −iδ^{ij}_⊥(x − y)`.

</details>

**Exercise 8.15.** The zero-point energy density `Λ⁴/(8π²)` fills all of space. Why does it exert no pressure on a single conducting plate in empty space, and what changes when a second plate is added?

<details><summary>Answer</summary>

A single plate has the same infinite half-space of modes on both sides, so the zero-point pressures on its two faces are equal and cancel. With a second plate a distance `a` away, the modes between the plates are restricted to `k_z = nπ/a`, while those outside are not. The difference in the zero-point energy as `a` changes no longer cancels, and its finite, cutoff-independent part is the Casimir energy of Section 8.4.

</details>

