# Chapter 11 — Anomalies, Instantons and Topology

Everything in this book so far has been built from perturbation theory and its repairs: a loop diverges, a counterterm absorbs the divergence, the renormalization group resums the logarithms, and the answer is a power series in a coupling. This chapter is about three effects that do not fit that pattern. An *anomaly* is a symmetry of the classical action that the quantum theory cannot keep, whatever regulator is chosen; it appears at one loop and never changes again. An *instanton* is a classical solution in imaginary time that describes tunnelling. Its contribution goes like `e^{−S₀}` with `S₀ ∝ 1/λ`, a function whose Taylor series in the coupling `λ` is zero at every order. *Topology* links the two. The integrated anomaly counts zero modes of the Dirac operator, the instanton carries a winding number, and both are integers that no small change of the fields can alter.

After this chapter you will be able to derive the axial anomaly from the triangle diagram, from the flow of energy levels and from the Jacobian of the fermion measure; compute `Γ(π⁰ → γγ)` and the anomaly sums of a Standard-Model generation; build the double-well instanton, its fluctuation operator and determinant, and test the dilute-instanton-gas splitting against exact diagonalization; and compute winding numbers and lattice topological charges. The chapter uses the Euclidean path integral of [Chapter 2](02-euclidean-lattice.md), the power counting and surface terms of [Chapter 4](04-loops-regularization.md), the BRST invariance of [Chapter 9](09-gauge-theories.md) and the running coupling of [Chapter 10](10-asymptotic-freedom.md). [Chapter 12](12-lattice-field-theory.md) returns to the lattice charge and to fermion doubling.

**Conventions.** Natural units `ħ = c = 1`. For the anomaly in Minkowski space the metric is `(+, −, −, −)`, `γ⁵ = iγ⁰γ¹γ²γ³`, `ε^{0123} = +1`, `F̃^{μν} = ½ε^{μνρσ}F_ρσ`, `E^i = F^{i0}` and `B^i = −½ε^{ijk}F^{jk}`, as in the quantum field theory book (§7.1.1 and §7.3.1 for `γ⁵` and `ε`, §8.1.1 for `E` and `B`). The index theorem is stated in Euclidean signature with `ε_{1234} = +1`. The double well uses `ħ = m = 1`, the pion MeV and eV, and lattice link angles are radians in lattice units. The functions are those of Chapter 11 of `qfd.py`. The program `book/examples/ch11.py` prints and checks every number below, and the notebook `notebooks/ch11-anomalies-instantons.ipynb` draws the figures described in words.

## 11.1 The Axial Anomaly

A massless Dirac fermion has two conserved charges at the classical level: the number of particles minus antiparticles, and the same count weighted by handedness. The quantum theory keeps only one. This sub chapter finds the failure three times: in a Feynman diagram whose value depends on how its loop momentum is labelled, in a Dirac sea whose levels flow in an electric field, and in a path-integral measure that is not invariant under a chiral rotation. The last picture explains why the coefficient is an integer in disguise.

### 11.1.1 Two Currents and One Triangle

The classical symmetry comes first, then the diagram that breaks it.

#### Chiral Symmetry of a Massless Fermion

The Dirac Lagrangian `𝓛 = ψ̄(iγ^μ∂_μ − m)ψ` is invariant under `ψ → e^{iα}ψ`, with the conserved *vector current* `j^μ = ψ̄γ^μψ`, the current the photon couples to. When `m = 0` there is a second symmetry, the *chiral* or *axial* rotation

    ψ → e^{iαγ⁵}ψ,     ψ̄ = ψ†γ⁰ → ψ†e^{−iαγ⁵}γ⁰ = ψ̄ e^{+iαγ⁵},

where the sign flips because `γ⁵` is Hermitian and anticommutes with `γ⁰`. Since `e^{iαγ⁵}γ^μe^{iαγ⁵} = γ^μ`, the kinetic term is invariant, and its Noether current is the *axial current* `j⁵^μ = ψ̄γ^μγ⁵ψ`. The mass term is not: `ψ̄ψ → ψ̄e^{2iαγ⁵}ψ`. With the Dirac equation `γ^μ∂_μψ = −imψ` and its conjugate `∂_μψ̄γ^μ = imψ̄`,

    ∂_μ j⁵^μ = (∂_μψ̄)γ^μγ⁵ψ − ψ̄γ⁵γ^μ∂_μψ = 2im ψ̄γ⁵ψ,

so `j⁵` is conserved exactly when the fermion is massless. This is the classical statement the sub chapter overturns.

With the projectors `P_{R,L} = (1 ± γ⁵)/2` (the quantum field theory book, §7.1.1), a Dirac field splits into right- and left-handed Weyl fields. The kinetic term and the photon coupling never mix them; only the mass does (its §7.3.2). Then `j = j_R + j_L` and `j⁵ = j_R − j_L`. A massless fermion keeps two separate bank accounts, one per handedness, and the vector and axial charges are their sum and difference. A mass is a teller who moves money between them.

**Example 11.1** (A chiral rotation of the bilinears). The program draws two random spinors, rotates both by `e^{iαγ⁵}` with `α = 0.3`, and compares the bilinears, including the scalar `S = ψ̄ψ` and pseudoscalar `P = ψ̄iγ⁵ψ`:

```text
--- Example 11.1: A chiral rotation of the bilinears
psi -> exp(i alpha gamma5) psi, alpha = 0.3:
  max change of chibar gamma^mu psi:        < 1e-12
  max change of chibar gamma^mu gamma5 psi: < 1e-12
  psibar psi: -4.554231 -> -5.947950   cos(2a) S + sin(2a) P = -5.947950
  psibar i gamma5 psi: -3.877110 -> -0.628405   cos(2a) P - sin(2a) S = -0.628405
  S^2 + P^2: 35.772999 -> 35.772999
```

The vector and axial bilinears do not move; `(S, P)` turns through `2α` like a vector in a plane. The angle of the quark mass in this plane returns in [§11.4.2](#1142-θ-vacua), where it mixes with the vacuum angle `θ`.

#### The Triangle and the Shift Ambiguity

The symmetry first fails in the one-loop amplitude `Γ^{μνλ}(k₁, k₂)` with one axial and two vector currents, the *triangle diagram*: a fermion loop with vertices `γ^μγ⁵`, `γ^ν`, `γ^λ`, plus the diagram with the photons crossed. By the power counting of [§4.1.1](04-loops-regularization.md#411-loops-lines-and-mass-dimensions) its superficial degree is `D = 4 − 3 = 1`: four powers of momentum from `d⁴k`, minus one per fermion propagator. The integral is *linearly* divergent.

A linear divergence has a property that logarithmic ones lack, met in [§4.3.2](04-loops-regularization.md#432-shifting-the-loop-momentum) (Example 4.21): shifting the integration variable changes the value by a finite amount. In one dimension, if `g(x)` tends to different constants at `±∞`,

    ∫_{−∞}^{∞}[g(x + a) − g(x)] dx = a [g(+∞) − g(−∞)],

because the difference is `a g′(x) + ½a²g″(x) + …` and only the first term survives integration. In four dimensions Gauss's theorem does the same job, `∫d⁴k [f(k + a) − f(k)] = a^ν∮dS_ν f`. For `f^μ = k^μ/k⁴` the surface integral gives `a^μ · 2π² · ¼ = π²a^μ/2`, from the area `2π²` of the unit three-sphere and the average `⟨k̂^μk̂^ν⟩ = δ^{μν}/4` over it (Euclidean signature).

**Example 11.2** (Shifting a linearly divergent integral). The program integrates the 1D difference for `g = x/√(x² + 1)` (jump 2), and the 4D integral of `f^μ = k^μ/(k² + 1)²` over a ball of radius `K`, shifted by `a = 0.3`; the unshifted 4D integral vanishes by symmetry:

```text
--- Example 11.2: Shifting a linearly divergent integral
1D: int_-L^L [g(x + a) - g(x)] dx, g = x/sqrt(x^2 + 1), a = 0.3; surface term a[g(+inf) - g(-inf)] = 0.6
  L =     10: 0.59701968
  L =    100: 0.59997000
  L =   1000: 0.59999970
4D: int_(|k|<K) d^4k [f^0(k + a) - f^0(k)], f^mu = k^mu/(k^2 + 1)^2; surface term pi^2 a/2 = 1.480441
  K =     10: 1.451245
  K =    100: 1.480145
  K =   1000: 1.480438
```

The results tend to `2a = 0.6` and `π²a/2 = 1.480441` whatever the cutoff. The value sits on the surface at infinity, and relabelling the loop momentum adds or removes it.

In the triangle, nothing fixes how the external momenta are routed through the loop. Two routings differ by a shift `a = αk₁ + βk₂` and hence by a finite term proportional to `ε^{μνλρ}a_ρ`. The amplitude is ambiguous by two free parameters, and this freedom decides which current is conserved.

#### The Anomaly Equation

Conservation of `j^ν` and `j^λ` means `k₁_νΓ^{μνλ} = k₂_λΓ^{μνλ} = 0`, and conservation of `j⁵` means `(k₁ + k₂)_μΓ^{μνλ} = 0`. The two routing parameters can impose two of these conditions, not three. Gauge invariance is not negotiable, since without it the Ward identities and the decoupling of unphysical polarizations ([§9.3.2](09-gauge-theories.md#932-gauge-independence-and-unitarity)) are lost, so the routing is fixed to conserve the vector current, and the axial divergence is what it has to be. Adler (1969) and Bell and Jackiw (1969) found, for one Dirac fermion of charge `e`,

    ∂_μ j⁵^μ = 2im ψ̄γ⁵ψ + (e²/2π²) E·B.

The second term is the *axial anomaly*. Every regulator agrees once the vector current is conserved. In Pauli–Villars regularization a heavy fermion's mass term `2iMψ̄_Mγ⁵ψ_M` tends to the anomaly as `M → ∞`; in dimensional regularization no `γ⁵` anticommutes with all `d` gamma matrices ('t Hooft and Veltman 1972), and the leftover components produce the same term.

With this book's conventions the program checks that

    F_μν F̃^{μν} = ½ ε^{μνρσ}F_μνF_ρσ = −4 E·B,     F_μνF^{μν} = 2(B² − E²),

so the anomaly reads `∂_μj⁵^μ = 2imψ̄γ⁵ψ − (e²/8π²)F_μνF̃^{μν}`. The sign of this `FF̃` form depends on the signs chosen for `ε^{0123}`, for `γ⁵` and for `E` in terms of `F`. Books differ in all three, so the anomaly appears in print with either sign. The `E·B` form does not depend on them, and [§11.1.2](#1112-spectral-flow) derives it, sign included, by counting levels. `E·B` is a pseudoscalar, as the divergence of an axial current must be.

**Example 11.3** (The γ⁵ trace and FF̃). The anomaly needs a trace of four gamma matrices and a `γ⁵`, `Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}` (the quantum field theory book, §7.3.1). The program checks all 256 index sets and evaluates the field invariants for one `E` and `B`:

```text
--- Example 11.3: The gamma5 trace and F Ftilde
Tr(g^mu g^nu g^rho g^sigma g5) = -4i eps^(mu nu rho sigma), eps^0123 = +1: 256 of 256 index sets
E = (0.3, -1.2, 0.5), B = (0.7, 0.4, -0.9): E.B = -0.7200
  F_mn F^mn = -0.6400   2(B^2 - E^2) = -0.6400
  F_mn Ftilde^mn = 2.8800   -4 E.B = 2.8800   eps FF = 5.7600
```

Only the `γ⁵` trace can produce an `ε` tensor, and only an `ε` tensor can produce the parity-odd `E·B`.

#### Exercises

**Exercise 11.1.** Show that `S = ψ̄ψ` and `P = ψ̄iγ⁵ψ` rotate into each other by `2α`, and that a mass term `m(S cos β + P sin β)` can be made real by a chiral rotation. By how much must `α` turn?

<details><summary>Answer</summary>

`ψ̄e^{2iαγ⁵}ψ = S cos 2α + P sin 2α`, and similarly `P → P cos 2α − S sin 2α`, as Example 11.1 confirms. Then `S cos β + P sin β → S cos(β − 2α) + P sin(β − 2α)`, so `α = β/2` removes the pseudoscalar part. With the anomaly this rotation shifts the vacuum angle `θ` ([§11.4.2](#1142-θ-vacua)).

</details>

**Exercise 11.2.** Evaluate `∫_{−∞}^{∞}[arctan(x + a) − arctan(x)]dx` from the surface-term rule, and check it numerically for `a = 0.5`.

<details><summary>Answer</summary>

`arctan` jumps by `π`, so the integral is `πa = 1.5708`. Over `[−10⁴, 10⁴]` the program finds `1.5707`; the deficit is the `a/x²` tail beyond the cutoff, `2a/10⁴`.

</details>

**Exercise 11.3.** Compute `F_μνF̃^{μν}` for `E = 2ẑ`, `B = 3ẑ`, and for `E = 2ẑ`, `B = 3x̂`. What happens to the sign if `ε^{0123} = −1` is used?

<details><summary>Answer</summary>

Parallel: `−4·6 = −24`. Crossed: `E·B = 0`, and the anomaly does nothing. With `ε^{0123} = −1`, `FF̃ = +4E·B` and the anomaly is written `+(e²/8π²)FF̃`; the physical statement `∂j⁵ = (e²/2π²)E·B` is unchanged.

</details>

### 11.1.2 Spectral Flow

The diagram says *that* the axial charge changes. The Dirac sea says *how*: levels flow through zero energy and carry chirality with them.

#### Chiral Fermions on a Ring

Take a massless fermion in one space dimension, on a ring of circumference `L`. It splits into a right mover with `E = p` and a left mover with `E = −p`. A constant vector potential `A` shifts `p = 2πn/L` to `p − eA`; write the shift as a flux in units of the flux quantum, `Φ = −eAL/2π`. The levels are

    right movers:  E_n = (2π/L)(n + Φ),      left movers:  E_n = −(2π/L)(n + Φ),      n ∈ ℤ.

At `Φ = 0` and `Φ = 1` the spectra are the same set of numbers, related by the gauge transformation `ψ → e^{2πix/L}ψ`. But following the levels continuously, every right-mover level rises by one spacing and every left-mover level falls by one. In the vacuum every negative level is filled. After one flux quantum the top filled right-mover level has risen to positive energy, a particle, and the bottom empty left-mover level has sunk below zero, a hole. `Q = Q_R + Q_L` is unchanged, and `Q₅ = Q_R − Q_L` has grown by 2. An electric field `E = −∂_tA` changes the flux at the rate `dΦ/dt = eEL/2π`, so in 1 + 1 dimensions

    dQ₅/dt = 2 dΦ/dt = eEL/π,     ∂_μ j⁵^μ = eE/π.

The creation is due to the infinite depth of the sea, as in Hilbert's hotel: in a full hotel with infinitely many rooms every guest moves up one room, the hotel is still full, yet one guest is now above the waterline.

To count precisely, regulate: `Q_R = Σ_n (occ_n − ½) e^{−ε|E_n|}`, with `occ_n` 1 or 0, and the `−½` making the empty and filled seas symmetric. The regulator depends only on energies, which are gauge invariant. Following the state that starts as the vacuum just above `Φ = 0` (levels `n ≤ −1` filled), the sums are geometric,

    Σ_{n≥0} e^{−ε(n+Φ)} = 1/ε + ½ − Φ + O(ε),     Σ_{m≥1} e^{−ε(m−Φ)} = 1/ε − ½ + Φ + O(ε),

and `Q_R = ½[(1/ε − ½ + Φ) − (1/ε + ½ − Φ)] = Φ − ½`, which is `−ζ(0, Φ)` with the Hurwitz zeta function. The divergent `1/ε` cancels, and what survives grows with the flux without bound.

**Example 11.4** (Spectral flow on a ring). The program sums the regulated charges with `ε = 10⁻⁵` over `|n| ≤ 3 × 10⁶` for the evolved state of each chirality, and for the instantaneous vacuum, the lowest state at each `Φ`:

```text
--- Example 11.4: Spectral flow on a ring
right movers E_n = (2 pi/L)(n + Phi), left movers E_n = -(2 pi/L)(n + Phi); regulator exp(-eps|E|), eps = 1e-5
  Phi    Q_R(evolved)  Q_L(evolved)  Q = Q_R + Q_L  Q5 = Q_R - Q_L   Q_R(vacuum at Phi)
  0.25  -0.2500       +0.2500       +0.0000        -0.5000          -0.2500
  0.50  +0.0000       +0.0000       +0.0000        +0.0000          +0.0000
  0.75  +0.2500       -0.2500       +0.0000        +0.5000          +0.2500
  1.25  +0.7500       -0.7500       +0.0000        +1.5000          -0.2500
  1.50  +1.0000       -1.0000       +0.0000        +2.0000          +0.0000
  1.75  +1.2500       -1.2500       +0.0000        +2.5000          +0.2500
  2.25  +1.7500       -1.7500       +0.0000        +3.5000          -0.2500
```

`Q` stays 0 and `Q₅` rises by 2 per flux quantum. The vacuum charge is the periodic sawtooth `Φ − ½ − ⌊Φ⌋`, as it must be, since `Φ` and `Φ + 1` are the same physics. The evolved state leaves the vacuum behind: at `Φ = 1.25` it is one right mover above it.

#### One Regulator, One Symmetry

Why not regulate by the label, `e^{−ε|n|}`? Then each level keeps its weight as it moves, and the evolved `Q_R` never changes. The price is gauge invariance: the large gauge transformation `Φ → Φ + 1` relabels `n → n + 1`, and a cutoff on `|n|` is a different cutoff afterwards.

**Example 11.5** (One regulator, one symmetry). Both regulators, for the vacuum and the evolved state:

```text
--- Example 11.5: One regulator, one symmetry
  Phi    energy regulator: Q_R(vacuum)  Q_R(evolved)    label regulator: Q_R(vacuum)  Q_R(evolved)
  0.25            -0.2500         -0.2500                    -0.5000        -0.5000
  0.75            +0.2500         +0.2500                    -0.5000        -0.5000
  1.25            -0.2500         +0.7500                    -1.5000        -0.5000
  1.75            +0.2500         +1.2500                    -1.5000        -0.5000
```

With the energy regulator the vacuum at `Φ + 1` equals the vacuum at `Φ` (gauge invariance), and the evolved state gains a unit of `Q_R` per flux quantum (the anomaly). With the label regulator `Q_R = −½` is conserved, but the vacuum at `Φ + 1` has one unit less charge than at `Φ`, although the two are gauge equivalent. Each regulator keeps one symmetry: the triangle's routing ambiguity in another language.

A lattice gives the same lesson in a third form. On a lattice a right mover's dispersion must bend over at the edge of the Brillouin zone and come back as a left mover. Nielsen and Ninomiya (1981) proved that for a local, Hermitian, translation-invariant lattice action chiral fermions always come in pairs of opposite handedness, the *doublers* of [§12.4.2](12-lattice-field-theory.md#1242-fermions-and-the-doubling-problem), which cancel the anomaly.

#### Landau Levels in Four Dimensions

In 3 + 1 dimensions the same mechanism needs a magnetic field. For a massless fermion of charge `q` in `B ẑ`, the square of the transverse Dirac operator is the Pauli operator (the advanced quantum mechanics book, §12.3.1),

    (σ·π_⊥)² = π_⊥² − qBσ_z,     π = p − qA,

because `π × π = iqB`. The operator `π_⊥²` is an oscillator with levels `(2n + 1)|qB|`, so `(σ·π_⊥)²` vanishes only for `n = 0` and `σ_z = sign(qB)`: the *lowest Landau level* (LLL), with `|qB|/2π` states per unit area. On it only `H = α_z p_z` remains, and with `α_z = γ⁰γ³ = γ⁵Σ_z` and `Σ_z = +1` (for `qB > 0`),

    H_LLL = γ⁵ p_z:     right-handed states (γ⁵ = +1) have E = p_z,   left-handed E = −p_z.

The LLL is a bundle of one-dimensional chiral channels, `|qB|/2π` per unit area. An electric field along `B` acts on each exactly as on the ring, so `dQ₅/dt = 2 (qEL_z/2π)(qBA/2π)`, or

    ∂_μ j⁵^μ = (q²/2π²) E·B.

For `q < 0` both `Σ_z` and the force reverse, and the result is the same. This is the argument of Nielsen and Ninomiya (1983), and it fixes the sign without any convention for `ε`.

**Example 11.6** (The lowest Landau level is chiral). The program diagonalizes `p_x² + (qBx)²` with the shared `fd_hamiltonian` (which builds `−½d²/dx² + V`, so it is doubled), subtracts `qBσ_z`, checks `α_z = γ⁵Σ_z`, and evaluates the rate for `eE = 0.2`, `eB = 1`:

```text
--- Example 11.6: The lowest Landau level is chiral
p_x^2 + (qB x)^2, qB = 1, finite differences: 0.99999, 2.99996, 4.99988   [(2n+1)|qB|: 1, 3, 5]
  (sigma.pi)^2 = that - qB sigma_z: sigma_z = +1: -0.00001, 1.99996, 3.99988; sigma_z = -1: 1.99999, 3.99996, 5.99988
  alpha_z = gamma5 Sigma_z: max difference < 1e-12  -> on the LLL (Sigma_z = +1) H = gamma5 p_z
  eE = 0.2, eB = 1.0: dQ5/dt per volume = 2 (eE/2pi)(eB/2pi) = 0.0101321   (e^2/8pi^2)|F Ftilde| = 0.0101321
```

Only `σ_z = +1` reaches zero. The rate from counting channels equals `(e²/8π²)|FF̃|` with `|FF̃| = 4EB`: a one-loop Feynman integral and a count of Landau levels give the same number.

#### Exercises

**Exercise 11.4.** On a ring of length `L = 50` with `eE = 0.1`, how fast does `Q₅` grow, and how long does one flux quantum take?

<details><summary>Answer</summary>

`dQ₅/dt = eEL/π = 1.591549`, and one flux quantum takes `2π/(eEL) = 1.256637`, in which `Q₅` grows by 2.

</details>

**Exercise 11.5.** A student regulates the ring by keeping only the levels with `|n| ≤ N`. Why is `Q_R` then exactly conserved, and which symmetry is lost?

<details><summary>Answer</summary>

With a fixed set of labels no level enters or leaves the set, so the number of filled right movers cannot change. The set is not mapped to itself by the large gauge transformation `n → n + 1`, so gauge invariance is lost, as for the label regulator of Example 11.5.

</details>

**Exercise 11.6.** How many lowest-Landau-level channels thread one square metre at `B = 1` T for a particle of charge `e`? (The density is `eB/h`.)

<details><summary>Answer</summary>

`eB/h = 2.417989 × 10¹⁴` per m², one per flux quantum `h/e = 4.1357 × 10⁻¹⁵` Wb. In Weyl semimetals this channel counting produces a measurable negative magnetoresistance for parallel `E` and `B`.

</details>

### 11.1.3 The Anomaly in the Measure

The third derivation (Fujikawa 1979) locates the anomaly in the path integral itself, and explains why its coefficient cannot change.

#### Fujikawa's Jacobian

In the Euclidean path integral `∫DψDψ̄ e^{−S_E}` ([§2.1.1](02-euclidean-lattice.md#211-rotating-the-time-contour)), let the chiral angle depend on position, `ψ → e^{iα(x)γ⁵}ψ`, `ψ̄ → ψ̄e^{iα(x)γ⁵}`. The action changes by a term proportional to `∫α ∂_μj⁵_μ`. If the measure were invariant, the change of variables would show `⟨∂_μj⁵_μ⟩ = 0`. It is not invariant. Expand `ψ = Σ_n a_nφ_n` in eigenmodes of the Hermitian Euclidean Dirac operator, `iD̸φ_n = λ_nφ_n`. For Grassmann variables a change of variables multiplies the measure by the *inverse* of the ordinary Jacobian (Berezin integration, [§1.4.1](01-path-integrals.md#141-anticommuting-numbers)), and for `ψ` and `ψ̄` together

    J = exp(−2i ∫d⁴x α(x) 𝒜(x)),     𝒜(x) = Σ_n φ_n†(x) γ⁵ φ_n(x).

Formally `𝒜 = tr γ⁵ δ⁴(0)`, zero times infinity. Fujikawa regulates it gauge invariantly, weighting each mode by its own eigenvalue:

    𝒜(x) = lim_{M→∞} tr⟨x|γ⁵ e^{−(iD̸)²/M²}|x⟩,     (iD̸)² = −D² − (e/2)σ_μνF_μν.

The free part gives the heat kernel `M⁴/16π²`, and the trace with `γ⁵` needs four gamma matrices, which the spin term `σF` supplies at second order. That term survives the limit and all others vanish:

    𝒜(x) = (e²/32π²) ε_μνρσ F_μνF_ρσ

(in magnitude; the sign follows the orientation conventions). The Jacobian contributes `2𝒜` to `∂_μj⁵_μ`, the anomaly again. The symmetry that fails is the one the regulator cannot respect: `e^{−(iD̸)²/M²}` does not commute with a local chiral rotation.

In two Euclidean dimensions the computation is exact for a constant field. With chirality `σ₃`, `(iD̸)²` in `eB > 0` has levels `2eBn` (`n ≥ 0`) for one chirality and `2eB(n + 1)` for the other, each with `eB/2π` states per area. The per-area traces are geometric series,

    T₊(t) = (eB/2π)/(1 − e^{−2eBt}),     T₋(t) = (eB/2π) e^{−2eBt}/(1 − e^{−2eBt}),     T₊ − T₋ = eB/2π,

for every `t = 1/M²`. Each diverges as `t → 0` like the free 2D heat kernel `1/(4πt)`, but the difference is the finite 2D anomaly density.

**Example 11.7** (The regulated Jacobian in two dimensions). The program sums the levels explicitly for `eB = 1`:

```text
--- Example 11.7: The regulated Jacobian in two dimensions
2D, constant eB = 1: per-area traces of exp(-t (iDslash)^2) by chirality (sums over Landau levels)
     t       chirality +     chirality -     difference      free 1/(4 pi t)
    0.01       8.037590       7.878435     0.15915494       7.957747
    0.10       0.878003       0.718848     0.15915494       0.795775
    1.00       0.184065       0.024911     0.15915494       0.079577
   10.00       0.159155       0.000000     0.15915494       0.007958
```

At `t = 0.01` each chirality has nearly the free `1/(4πt) = 7.96` modes per area, but the difference is `1/2π` exactly. At `t = 10` only the zero modes survive, all of chirality `+`, and the difference is the same.

#### Zero Modes, the Index and Adler–Bardeen

That the large- and small-`t` limits agree is no coincidence. For `λ_n ≠ 0`, `γ⁵φ_n` is an eigenmode with eigenvalue `−λ_n`, hence orthogonal to `φ_n`, so `∫φ_n†γ⁵φ_n = 0` whatever its weight. Only zero modes, of definite chirality, survive:

    ∫d⁴x 𝒜(x) = n₊ − n₋     for every M.

This is the McKean–Singer argument. Equating the two limits gives the Atiyah–Singer index theorem for the Dirac operator,

    n₊ − n₋ = (e²/32π²) ∫d⁴x ε_μνρσ F_μνF_ρσ  (4D),     n₊ − n₋ = (e/2π) ∫d²x F₁₂  (2D).

The left side is an integer, so the smooth integral on the right can take only integer values and no small change of `F` alters it: it is *topological* ([§11.4](#114-topology)). It also explains the theorem of Adler and Bardeen (1969) that the anomaly has no corrections beyond one loop. A factor `1 + ce² + …` would make the integrated anomaly non-integer for fields of integer index. A count cannot be renormalized.

**Example 11.8** (The four-dimensional index from two Landau problems). On a Euclidean four-torus with constant fields in the 12- and 34-planes, `(iD̸)²` splits into two 2D Landau problems; the 4D chirality is the product of the 2D ones and the levels add. With fluxes `N₁₂ = 2`, `N₃₄ = 3`:

```text
--- Example 11.8: The four-dimensional index from two Landau problems
Euclidean T^4, fluxes N12 = 2, N34 = 3: (e^2/32pi^2) int eps FF d^4x = 6.00000000
     t      Tr gamma5 exp(-t Dslash^2)  (gamma5 = s12 s34, levels add)
   0.05      6.00000000
   0.50      6.00000000
   5.00      6.00000000
```

The index is 6 at every `t`, and so is `(e²/32π²)∫εFF`. The factor `1/32π²` that the triangle produced through a divergent loop integral is, from this angle, a product of two Landau degeneracies.

#### Exercises

**Exercise 11.7.** Show that `d/dt Tr γ⁵ e^{−t(iD̸)²} = 0` for a discrete spectrum, using only `{γ⁵, iD̸} = 0`.

<details><summary>Answer</summary>

The derivative is `−Σ_n λ_n² e^{−tλ_n²}⟨φ_n|γ⁵|φ_n⟩`. For `λ_n ≠ 0` the matrix element vanishes because `γ⁵φ_n` has eigenvalue `−λ_n`; for `λ_n = 0` the factor `λ_n²` does. So the trace equals its `t → ∞` value `n₊ − n₋`.

</details>

**Exercise 11.8.** A colleague finds a nonzero two-loop correction to the anomaly coefficient. Without checking the calculation, what can you say?

<details><summary>Answer</summary>

Either the axial current was defined differently (a renormalized current differing by a finite factor), or the calculation is wrong. For the current whose integrated divergence is the index, a coupling-dependent coefficient would make `n₊ − n₋` non-integer. This is the Adler–Bardeen theorem.

</details>

## 11.2 Anomalies in Nature

An anomaly in a *global* symmetry is a prediction; an anomaly in a *gauge* symmetry is a contradiction. The axial isospin current of the light quarks is not gauged, and its anomaly fixes the rate of `π⁰ → γγ` with no free parameter. The currents of the Standard Model's gauge fields are gauged, and their anomalies must cancel among the fermions of each generation, which they do only for the charges nature uses.

### 11.2.1 The Neutral Pion Counts Colours

The neutral pion lives about `8.4 × 10⁻¹⁷` s and decays into two photons 98.8% of the time. Before the anomaly was understood, current algebra predicted that this decay should be strongly suppressed.

#### Current Algebra and the Sutherland–Veltman Puzzle

The pions are the pseudo-Goldstone bosons of the chiral symmetry of QCD with light `u` and `d` quarks (the quantum field theory book, §12.2.2). The broken currents are the axial isospin currents `j⁵^{μa} = q̄γ^μγ⁵(τ^a/2)q`, `q = (u, d)`, and the amplitude with which they create pions defines the *pion decay constant*:

    ⟨0| j⁵^{μa}(x) |π^b(p)⟩ = i f_π p^μ δ^{ab} e^{−ip·x},     f_π ≈ 92 MeV.

Its divergence, `f_π m_π²`, vanishes in the chiral limit: the axial current is "partially conserved" (PCAC). The other convention in use, the Particle Data Group's, is `f_π√2 ≈ 130` MeV.

Lorentz invariance, parity (the pion is a pseudoscalar) and gauge invariance allow one form for the decay amplitude,

    𝓜 = g ε^{μνρσ} ε₁*_μ ε₂*_ν k₁_ρ k₂_σ,

with `g` of dimension 1/mass: each photon enters through its field strength, and the `ε` tensor makes the pair a pseudoscalar. Sutherland and Veltman (1967) showed that a conserved axial current would force `g → 0` in the chiral limit, since the two powers of momentum in the field strengths leave no room for a pion pole to survive. The pion would be nearly stable against this decay. It is not.

The anomaly resolves the puzzle. Summed over the quarks in the loop, with their colours and charges `Q_q e`,

    ∂_μ j⁵^{μ3} = f_π m_π² π³ + N_c Tr[(τ³/2) Q²] (e²/2π²) E·B,     N_c Tr[(τ³/2)Q²] = (N_c/2)(Q_u² − Q_d²) = N_c/6.

(For the current `ūγ^μγ⁵u − d̄γ^μγ⁵d` without the ½ the factor is `N_c(Q_u² − Q_d²) = N_c/3`.) In the chiral limit only the anomaly remains, and matching the pion pole to it gives

    g = α N_c / (3π f_π),     Γ(π⁰ → γγ) = g² m_π³ / 64π = (α² m_π³ / 64π³ f_π²) (N_c/3)².

The whole decay is anomaly, with no free parameter and a rate quadratic in `N_c`.

**Example 11.9** (The colour factor and the two-photon amplitude). The program computes the colour factor in fractions, sums `|ε^{μνρσ}ε₁_με₂_νk₁_ρk₂_σ|²` over linear polarizations of back-to-back photons, and converts to a width with phase space `1/8π`, flux `1/2m` and ½ for identical photons:

```text
--- Example 11.9: The colour factor and the two-photon amplitude
Q_u^2 - Q_d^2 = 4/9 - 1/9 = 1/3;  N_c (Q_u^2 - Q_d^2) = N_c/3;  N_c Tr(t3 Q^2) = N_c/6
sum over photon polarizations |eps k1 k2 e1 e2|^2 = 0.500000 m^4   (m^4/2)
g = alpha N_c/(3 pi f_pi) = 0.025221 GeV^-1;  Gamma = (1/2)(1/2m)(1/8pi) g^2 sum = 7.7796 eV
closed form alpha^2 m^3/(64 pi^3 f^2): 7.7796 eV
```

Only perpendicular polarizations contribute, each with `|𝓜/g| = m²/2`, so `Γ = ½ · (1/2m) · (1/8π) · g²m⁴/2 = g²m³/64π`, the closed form of `pi0_two_photon_width`.

#### The Width Against Experiment

`pi0_two_photon_width(n_c, f_pi, m_pi, alpha)` evaluates the formula with `m_π⁰ = 134.9768` MeV, `f_π = 92.1` MeV and `α` from CODATA 2022, vectorized in `n_c`:

```python
anomaly = np.asarray(n_c, dtype=float) * (Fraction(4, 9) - Fraction(1, 9)).__float__()
width_mev = alpha**2 * m_pi**3 / (64 * np.pi**3 * f_pi**2) * anomaly**2
return width_mev * 1e6
```

**Example 11.10** (The width against the number of colours). The PrimEx-II experiment measured `7.80 ± 0.12` eV (Larin et al. 2020), by producing pions from photons in the Coulomb field of a nucleus:

```text
--- Example 11.10: The width against the number of colours
m_pi0 = 134.9768 MeV, f_pi = 92.1 MeV, 1/alpha = 137.035999; PrimEx-II: 7.80 +- 0.12 eV
  N_c   Gamma (eV)   (Gamma - measured)/error
   1      0.8644        -57.80
   2      3.4576        -36.19
   3      7.7796         -0.17
   4     13.8305        +50.25
   5     21.6101       +115.08
  partial lifetime hbar/Gamma(N_c = 3) = 8.4607e-17 s
```

Three colours give 7.78 eV, 0.17 errors from the measurement; every other `N_c` is excluded by more than 36 errors. The partial lifetime `ħ/Γ` is `8.46 × 10⁻¹⁷` s, and the 1.2% of decays to `e⁺e⁻γ` make the total lifetime correspondingly shorter. The strong dynamics enters only through `f_π`, measured independently in `π⁺ → μ⁺ν`.

#### Exercises

**Exercise 11.9.** Recompute `Γ(π⁰ → γγ)` with `f_π = 130.2/√2` MeV and show that `Γ ∝ 1/f_π²`.

<details><summary>Answer</summary>

`130.2/√2 = 92.065` MeV and `Γ = 7.7855` eV, larger by `(92.1/92.065)² = 1.000754`, a difference well inside the 1.5% measurement.

</details>

**Exercise 11.10.** Evaluate the width with the charged-pion mass 139.57039 MeV and explain why it scales as `m_π³`.

<details><summary>Answer</summary>

`Γ = 8.6013` eV. The coupling `g` has dimension 1/mass, `|𝓜|² ∝ g²m⁴`, and dividing by the flux `2m` leaves `g²m³`.

</details>

**Exercise 11.11.** Why must the `π⁰γγ` amplitude contain the `ε` tensor, while a scalar `σ → γγ` would use `F_μνF^{μν}`?

<details><summary>Answer</summary>

`F_μνF^{μν} = 2(B² − E²)` is parity even and couples to scalars; `F_μνF̃^{μν} = −4E·B` is parity odd and couples to pseudoscalars. A scalar decays to parallel linear polarizations, a pseudoscalar to perpendicular ones, which is why only perpendicular pairs contributed in Example 11.9.

</details>

### 11.2.2 Gauge Anomalies Must Cancel

Had the isospin current been gauged, the same equation would mean that a gauge symmetry fails at one loop, and that is fatal.

#### The Anomaly Coefficient of a Gauge Group

If a gauge current is anomalous, the effective action changes under a gauge transformation by `∫α^a∂_μ⟨J^{μa}⟩ ≠ 0`. The Ward identities fail, the BRST charge of [§9.3.1](09-gauge-theories.md#931-the-brst-transformation) is no longer conserved, the unphysical polarizations stop decoupling and unitarity is lost; renormalizability goes with it (Gross and Jackiw 1972). To state the condition, write every fermion as a left-handed Weyl field: a right-handed field is the conjugate of a left-handed one in the conjugate representation, with generators `−T*`. The triangle of three gauge currents is proportional to

    A^{abc} = Σ_{left-handed Weyl fields} Tr(T^a {T^b, T^c}),

symmetrized by the two orientations of the loop, and it must vanish for every triple. A representation equivalent to its conjugate contributes `A = −A* = −A`, that is nothing. The SU(2) doublet is pseudo-real (`σ₂Tσ₂ = −T*`), so SU(2) has no cubic anomaly. The SU(3) triplet has `Tr(T^a{T^b, T^c}) = ½d^{abc}`, with the symmetric `d`-symbols of the Gell-Mann matrices, and the antitriplet the opposite sign.

**Example 11.11** (The anomaly coefficient of a gauge group). The program evaluates `A^{abc}` with `sun_generators(2)`, `gell_mann_matrices()/2` and their conjugates `−T*`:

```text
--- Example 11.11: The anomaly coefficient of a gauge group
SU(2) doublet:  max |Tr(T^a{T^b,T^c})| = < 1e-12
SU(3) triplet:  Tr(T1{T1,T8}) = 0.288675  Tr(T8{T8,T8}) = -0.288675  max = 0.288675
SU(3) antitriplet: Tr(T1{T1,T8}) = -0.288675;  triplet + antitriplet: max = < 1e-12
```

The triplet gives `d₁₁₈/2 = 1/(2√3)` and `d₈₈₈/2 = −1/(2√3)`. QCD is safe because it is *vectorlike*: each flavour has a left-handed triplet (`q_L`) and a left-handed antitriplet (the conjugate of `q_R`), and they cancel. A Dirac fermion with a vector coupling never has a gauge anomaly; only theories that treat left and right differently, like the electroweak theory, have anything to check.

#### One Standard-Model Generation

One generation as left-handed Weyl fields, with SU(3) and SU(2) dimensions and hypercharge `Y` (`Q = T₃ + Y`), is the module's `SM_GENERATION`:

    Q (3, 2, 1/6),   u^c (3̄, 1, −2/3),   d^c (3̄, 1, 1/3),   L (1, 2, −1/2),   e^c (1, 1, 1).

`u^c`, `d^c`, `e^c` are the conjugates of the right-handed fields. The independent conditions are `ΣY³ = 0` (each field weighted by colours × SU(2) components); `ΣY = 0` (the triangle with two gravitons); `SU(3)²U(1)`, the sum of `Y` over coloured fields weighted by SU(2) dimension; `SU(2)²U(1)`, the sum of `Y` over doublets weighted by colours; and `SU(3)³`, triplets minus antitriplets. Triangles with one non-Abelian generator vanish because `Tr T^a = 0`. `sm_anomaly_sums(fields, n_c)` evaluates the five sums in exact `Fraction`s, with the number of doublets.

**Example 11.12** (One Standard-Model generation).

```text
--- Example 11.12: One Standard-Model generation
left-handed Weyl fields (name, colours, SU(2) dim, Y), Q = T3 + Y:
  Q(3,2,1/6), u^c(3,1,-2/3), d^c(3,1,1/3), L(1,2,-1/2), e^c(1,1,1)
  Sum Y^3 term by term: (1/36) + (-8/9) + (1/9) + (-1/4) + (1) = 0
  U1^3: 0, grav^2 U1: 0, SU3^2 U1: 0, SU2^2 U1: 0, SU3^3: 0, SU2 Witten: 4
```

The cubic sum is `1/36 − 8/9 + 1/9 − 1/4 + 1 = 0`, a cancellation among five unrelated-looking numbers, and every other sum vanishes. The hypercharges were measured long before anyone checked; they could have failed.

#### Quarks Against Leptons, and the Global Anomaly

The quarks give `ΣY³ = −3/4` and the leptons `+3/4`; the quark contributions carry a factor `N_c` and the lepton ones do not. One more condition is invisible to triangles. Witten (1982) showed that an SU(2) gauge theory with an odd number of doublets is inconsistent: under a gauge transformation that cannot be deformed to the identity (`π₄(SU(2)) = ℤ₂`), a single doublet's fermion determinant changes sign, and the path integral cancels itself. The sign is the Pfaffian sign of [§1.4.2](01-path-integrals.md#142-determinants-propagators-and-pfaffians), which a determinant cannot see. One generation has `N_c + 1` doublets.

**Example 11.13** (Quarks against leptons, and the number of colours). The program splits the generation, then keeps the hypercharges and varies `N_c`:

```text
--- Example 11.13: Quarks against leptons, and the number of colours
N_c = 3: Sum Y^3 quarks -3/4, leptons 3/4;  SU(2)^2U(1) quarks 1/2, leptons -1/2
  N_c   Sum Y^3   Sum Y   SU3^2U1   SU2^2U1   doublets
   1       1/2       0        0      -1/3      2
   2       1/4       0        0      -1/6      3
   3         0       0        0         0      4
   4      -1/4       0        0       1/6      5
   5      -1/2       0        0       1/3      6
```

`ΣY³ = (3 − N_c)/4` and `SU(2)²U(1) = (N_c − 3)/6`; the linear sums vanish for every `N_c`. Both nonzero conditions select `N_c = 3`, and Witten's excludes even `N_c`. With the observed hypercharges, quarks and leptons are consistent only together and only with three colours.

#### Charges Fixed by Consistency

Turn the question around: given `N_c`, which quark hypercharges make one generation anomaly free, with the lepton charges kept? The solution is

    Y_Q = 1/(2N_c),     Q_u = ½(1 + 1/N_c),     Q_d = ½(−1 + 1/N_c),

with `Y_{u^c} = −Q_u`, `Y_{d^c} = −Q_d`. Then `Q_u − Q_d = 1`, the `W` charge, and `N_c(Q_u + Q_d) = 1` is fixed by the leptons: the anomaly conditions tie the quark charges to the electron's, one explanation of why hydrogen is exactly neutral.

**Example 11.14** (Charges fixed by anomaly cancellation).

```text
--- Example 11.14: Charges fixed by anomaly cancellation
  N_c   Q_u      Q_d      all gauge anomalies   N_c(Q_u^2 - Q_d^2)   doublets
   1        1        0        all zero            1              2
   2      3/4     -1/4        all zero            1              3
   3      2/3     -1/3        all zero            1              4
   4      5/8     -3/8        all zero            1              5
   5      3/5     -2/5        all zero            1              6
```

Every perturbative anomaly cancels for every `N_c`, and then `N_c(Q_u² − Q_d²) = N_c(Q_u − Q_d)(Q_u + Q_d) = 1`: in such a world the `π⁰` width would not count colours at all (Bär and Wiese 2001). What `Γ(π⁰ → γγ)` measures is `N_c(Q_u² − Q_d²)`, and it says "three" only together with the quark charges `2/3` and `−1/3`, which other measurements, deep-inelastic scattering among them, determine. Witten's condition still requires odd `N_c`.

#### Exercises

**Exercise 11.12.** Add a right-handed neutrino (`Y = 0`) to the generation. Do any sums change? Now gauge `B − L`, with charges `1/3, −1/3, −1/3, −1, +1` for `Q, u^c, d^c, L, e^c` and `+1` for `ν^c`, and evaluate `Σ(B − L)³` and `Σ(B − L)` with and without `ν^c`.

<details><summary>Answer</summary>

A singlet with `Y = 0` changes nothing. Without `ν^c`, `Σ(B − L)³ = 6/27 − 3/27 − 3/27 − 2 + 1 = −1` and `Σ(B − L) = 2 − 1 − 1 − 2 + 1 = −1`; with it both are 0. Gauged `B − L` requires a right-handed neutrino in every generation.

</details>

**Exercise 11.13.** For gauged `B − L`, evaluate `SU(2)²(B − L)` and `SU(3)²(B − L)` without `ν^c`.

<details><summary>Answer</summary>

`SU(2)²(B − L) = 3·(1/3) − 1 = 0` and `SU(3)²(B − L) = 2·(1/3) − 1/3 − 1/3 = 0`. Only the cubic and gravitational conditions need `ν^c`, a singlet of both non-Abelian groups.

</details>

**Exercise 11.14.** Show that adding a vectorlike pair of lepton doublets, `L′ (1, 2, −1/2)` and `L̄′ (1, 2, +1/2)`, keeps the theory consistent.

<details><summary>Answer</summary>

Every sum is odd in `Y`, so the pair cancels term by term: it is a Dirac doublet with a vector coupling. It adds two doublets, 4 → 6, still even.

</details>

## 11.3 Instantons

Tunnelling is the textbook effect that perturbation theory cannot see, yet in the path integral it has a classical description, as motion in imaginary time. This sub chapter builds it for the double well `V = λ(x² − a²)²` (`ħ = m = 1`), computes the prefactor from a fluctuation determinant, and tests the result against exact diagonalization. The advanced quantum mechanics book treats the splitting with WKB (§7.4.3) and the imaginary-time path (§8.3.3); here the emphasis is on what carries over to field theory: the zero mode, the determinant and the dilute gas.

### 11.3.1 Tunnelling in Imaginary Time

#### The Inverted Potential

In Euclidean time `τ = it` ([§2.1.1](02-euclidean-lattice.md#211-rotating-the-time-contour)) a path is weighted by `e^{−S_E}` with `S_E = ∫(½ẋ² + V)dτ`. The potential enters with a plus sign, so the stationary paths obey `ẍ = +V′(x)`: Newton's law in the *inverted* potential `−V`. The two minima of `V` at `±a` become hilltops. A ball balanced on the hill at `−a` with exactly zero energy rolls off, crosses the valley and comes to rest on the hill at `+a`; leaving and arriving take forever, but the crossing takes a time of order `1/ω`. The zero-energy condition `½ẋ² = V` is a first integral, `ẋ = √(2λ)(a² − x²)`, and one quadrature gives the *instanton*

    x(τ) = a tanh(ωτ/2),     ω = √(V″(a)) = √(8λ) a.

It is an event localized at an "instant" `τ₀` (here 0; any shift is also a solution) lasting about `2/ω`. `double_well_parameters(S₀)` returns the `λ` and `ω` for a chosen action with `a = 1`, and `double_well_instanton(tau, lam)` evaluates the solution.

**Example 11.15** (The instanton solves the inverted-potential equation). For `S₀ = 4` the program checks the equation of motion by finite differences and the zero-energy condition with the exact derivative `ẋ = (ω/2)sech²(ωτ/2)`:

```text
--- Example 11.15: The instanton solves the inverted-potential equation
V = lam (x^2 - 1)^2 with S0 = 4: lam = 4.5000, omega = sqrt(8 lam) = 6.0000
  x(tau) = tanh(omega tau/2) on 13 points of [-3, 3]: max |xddot - V'(x)| = < 1e-05
  zero Euclidean energy: max |xdot^2/2 - V(x)| = < 1e-12
  x(0) = 0.0;  x(+-1/omega) = +-0.462117 = tanh(1/2)
```

#### The Instanton's Action

On the instanton `½ẋ² = V`, so the two terms of the action are equal and

    S₀ = ∫ẋ² dτ = ∫_{−a}^{a} √(2V) dx = √(2λ) ∫_{−a}^{a}(a² − x²)dx = (4√2/3) √λ a³.

The middle form is the WKB barrier integral `∫|p|dx` at zero energy, so the exponent agrees with WKB. Eliminating `a` gives `S₀ = ω³/(12λ) = ωd²/6`, with `d = 2a`: at fixed well frequency a weak coupling means a large action, and `1/λ` plays the part of `1/ħ`. For `a = 1`, `ω = 3S₀/2`.

**Example 11.16** (The instanton's action three ways). The program integrates `ẋ²` over `τ` and `√(2V)` over `x`, and evaluates the closed forms and `double_well_instanton_action`:

```text
--- Example 11.16: The instanton's action three ways
  S0    lam       omega    int xdot^2 dtau   int sqrt(2V) dx   omega^3/(12 lam)   omega d^2/6
     4   4.5000    6.000     4.00000000       4.00000000       4.00000000        4.00000000
     8  18.0000   12.000     8.00000000       8.00000000       8.00000000        8.00000000
    12  40.5000   18.000     12.00000000       12.00000000       12.00000000        12.00000000
```

The advanced quantum mechanics book's well `V = (x² − a²)²/(8a²)` is the member `λ = 1/(8a²)`, `ω = 1`, of this family, and `ωd²/6 = 2a²/3` is the action it quotes.

#### Fluctuations Around the Instanton

Expanding `S_E` to second order about `x_cl` gives the fluctuation operator `M = −∂²_τ + V″(x_cl(τ))`. For the double well `V″ = λ(12x² − 4a²)`, and on the instanton

    M = −∂²_τ + ω² [1 − (3/2) sech²(ωτ/2)].

With `s = ωτ/2` this is `(ω²/4)[−∂_s² + 4 − 6 sech² s]`, a Pöschl–Teller well `ℓ(ℓ + 1)sech² s` with `ℓ = 2`, whose bound states sit at `−4` and `−1`. So `M` has eigenvalues `0` and `3ω²/4`, then a continuum from `ω²`. The zero has a reason: differentiating `ẍ_cl = V′(x_cl)` with respect to `τ` gives `Mẋ_cl = 0`. Shifting the instanton in time costs no action; `ẋ_cl` is this *zero mode*, with norm `∫ẋ_cl² = S₀`. Every other direction raises the action, so the instanton is a minimum up to translations. (The "bounce" of a metastable state has one negative mode instead, which turns its contribution into a decay rate.)

**Example 11.17** (The fluctuation operator around the instanton). The program builds `M` with `fd_hamiltonian` and diagonalizes it with a tridiagonal solver:

```text
--- Example 11.17: The fluctuation operator around the instanton
-d^2/dtau^2 + V''(x_cl) = -d^2 + omega^2 (1 - (3/2) sech^2(omega tau/2)), S0 = 4, box 40/omega, 4000 points:
  eigenvalues / omega^2: 0.0000, 0.7500, 1.0085, 1.0338   [Poschl-Teller: 0, 3/4, then continuum from 1]
  |<lowest eigenvector, xdot_cl>| / |xdot_cl| = 1.00000000
```

The lowest eigenvector is `ẋ_cl` to eight digits; the eigenvalues just above `ω²` are the continuum, discretized by the box.

#### Exercises

**Exercise 11.15.** Repeat the action integral for general `a` and evaluate `S₀` for `λ = 2`, `a = 1.5`.

<details><summary>Answer</summary>

`√(2V) = √(2λ)(a² − x²)` between the minima, so `S₀ = √(2λ)(2a³ − 2a³/3) = (4√2/3)√λ a³`. For `λ = 2`, `a = 1.5`: `(4√2/3)·√2·3.375 = 9.000000`.

</details>

**Exercise 11.16.** Integrate `ẋ = √(2λ)(a² − x²)` to obtain `x(τ) = a tanh(ωτ/2)`, and confirm that the instanton is localized: how far is `x` from `a` at `τ = 5/ω`?

<details><summary>Answer</summary>

`∫dx/(a² − x²) = (1/a) artanh(x/a)`, so `artanh(x/a) = √(2λ)aτ = ωτ/2`. At `τ = 5/ω`, `1 − tanh(2.5) = 0.0134`: the approach to the minimum is exponential, `x → a(1 − 2e^{−ωτ})`, at the rate `ω` of small oscillations in the well.

</details>

### 11.3.2 The Dilute Instanton Gas

One instanton connects the wells. The splitting comes from summing all paths built from many of them.

#### Odd and Even Chains

Consider the Euclidean amplitude `⟨+a|e^{−βH}|−a⟩` for a long time `β`. Besides the single instanton, any alternating chain of `n` instantons and anti-instantons (the reverse kinks `+a → −a`), with `n` odd, also starts at `−a` and ends at `+a`. If the events are far apart compared with their width, they do not interact. Each contributes a factor `K e^{−S₀}dτ_i`, where `K` collects the fluctuations, and between events the particle sits in a well, contributing the harmonic factor `e^{−βω/2}`. Integrating over ordered positions gives `β^n/n!`, so

    ⟨±a|e^{−βH}|−a⟩ ∝ e^{−βω/2} Σ_{n odd/even} (βKe^{−S₀})^n/n! = e^{−βω/2} {sinh, cosh}(βKe^{−S₀}).

Comparing with the spectral sum `Σ e^{−βE_n}ψ_n(±a)ψ_n(−a)` reads off two levels `E_{0,1} = ω/2 ∓ Ke^{−S₀}`, split by

    E₁ − E₀ = 2Ke^{−S₀}.

It is a Poisson process in imaginary time: tunnelling events occur independently at a rate `Ke^{−S₀}`, like radioactive decays, and the parity of their number decides the final well. It is self-consistent if the mean spacing `2/(E₁ − E₀)` is much larger than the width `2/ω`.

**Example 11.18** (How dilute is the instanton gas?). The program measures the diluteness with the exact splitting:

```text
--- Example 11.18: How dilute is the instanton gas?
  S0   omega   E1-E0 (exact)   density n = (E1-E0)/2   spacing 1/n   width 2/omega   spacing/width
    4    6.0   4.145071e-01    2.072536e-01                 4.83     0.3333            14.5
    8   12.0   2.717059e-02    1.358529e-02                73.61     0.1667           441.7
   12   18.0   9.664523e-04    4.832261e-04              2069.42     0.1111         18624.8
```

Even at `S₀ = 4` the events are 14 widths apart, at `S₀ = 12` nearly 19,000.

#### The Determinant and the Zero Mode

The prefactor is a Gaussian integral over fluctuations, normalized by the same integral in one well:

    K = √(S₀/2π) · [det(−∂² + ω²) / det′(−∂² + V″(x_cl))]^{1/2}.

The prime means that the zero eigenvalue is left out. The zero mode is not Gaussian: it moves the instanton along `τ`, and its integral is the `∫dτ₀` already used in the chain sum. The Jacobian from the zero-mode coordinate `c₀` to the position, `dc₀ = |ẋ_cl| dτ₀ = √S₀ dτ₀`, together with the `1/√(2π)` normalization of each Gaussian mode, gives the factor `√(S₀/2π)`. This collective-coordinate method recurs wherever a solution breaks a symmetry: the BPST instanton of [§11.4.1](#1141-winding-numbers) has eight such modes (position, size, orientation).

The determinant ratio is computed by regulating the zero mode with a mass, `M → M + μ²`. For the reflectionless Pöschl–Teller operator the ratio on the infinite line is known in closed form,

    det(M + μ²) / det(M₀ + μ²) = (k − 1)(k − 2) / ((k + 1)(k + 2)),     k = 2√(1 + μ²/ω²),

with `M₀ = −∂² + ω²`. As `μ → 0`, `k − 2 ≈ μ²/ω²`, so the ratio tends to `μ²/(12ω²)`: one factor `μ²` from the zero mode, and `det′/det₀ = 1/(12ω²)`. Then `K = √(S₀/2π)·√12 ω = ω√(6S₀/π)` and

    E₁ − E₀ = 2ω √(6S₀/π) e^{−S₀},

the dilute-gas formula of `double_well_splitting_instanton` (Coleman 1985; Zinn-Justin 2002).

**Example 11.19** (The determinant ratio and the 12). The program evaluates the determinants of the tridiagonal lattice operators by their three-term recursion, a discrete form of the Gel'fand–Yaglom method:

```text
--- Example 11.19: The determinant ratio and the 12
det(-d^2 + V'' + mu^2)/det(-d^2 + omega^2 + mu^2), S0 = 4 (omega = 6), box 40/omega, 16000 points
  mu^2/omega^2   lattice ratio    (k-1)(k-2)/((k+1)(k+2)), k = 2 sqrt(1 + mu^2/omega^2)   12 omega^2 ratio / mu^2
       1.000     8.19421076e-02   8.19418755e-02                                  0.98331
       0.100     8.44152465e-03   8.44151510e-03                                  1.01298
       0.001     8.33411319e-05   8.33471881e-05                                  1.00009
```

The lattice agrees with the closed form at every `μ`, and `12ω² × ratio/μ²` tends to 1: the 12 in `√(6S₀/π) = √(S₀/2π)·√12` is a property of the instanton's shape.

#### Exact Against Semiclassical

`double_well_splitting_exact(lam)` diagonalizes the finite-difference Hamiltonian with `fd_hamiltonian` on `[−3, 3]` (1600 points) and makes one Richardson step from 800 points. The dilute-gas formula has corrections in powers of `1/S₀`, from the interactions between fluctuations (two-loop diagrams around the instanton); the first is the factor `1 − 71/(72S₀)` (Zinn-Justin 2002).

**Example 11.20** (Exact splitting against the dilute gas).

```text
--- Example 11.20: Exact splitting against the dilute gas
double well V = lam (x^2 - 1)^2, hbar = m = 1:
  S0    omega    E1-E0 (exact)   dilute gas      ratio   (ratio-1) S0   with 1-71/(72 S0)
     4   6.000   4.145071e-01    6.074828e-01   0.6823   -1.2707        0.9056
     6   9.000   1.219138e-01    1.510365e-01   0.8072   -1.1569        0.9659
     8  12.000   2.717059e-02    3.147031e-02   0.8634   -1.0930        0.9848
    10  15.000   5.318836e-03    5.952195e-03   0.8936   -1.0641        0.9914
    12  18.000   9.664523e-04    1.058912e-03   0.9127   -1.0478        0.9944
```

`(ratio − 1)S₀` approaches `−71/72 = −0.986` slowly. With the two-loop factor the error is below 1% from `S₀ = 10` on. The row `S₀ = 6` reproduces the advanced quantum mechanics book's Example 7.24 at `a = 3`, ratio 0.8072: with `ħ = m = 1`, `(E₁ − E₀)/ω` depends on `S₀` alone, and `0.1219138/9 = 0.0135460` is that book's splitting.

#### Exercises

**Exercise 11.17.** For what `S₀` is the dilute-gas splitting `10⁻⁶ ω`?

<details><summary>Answer</summary>

Solve `2√(6S₀/π)e^{−S₀} = 10⁻⁶`: `S₀ = 16.2255`. The prefactor `2√(6S₀/π) = 11.1` costs about 2.4 units of action relative to `e^{−S₀} = 10⁻⁶` alone.

</details>

**Exercise 11.18.** At `S₀ = 6`, how large is the two-loop factor, and what error remains? Compare with Example 11.20.

<details><summary>Answer</summary>

`1 − 71/432 = 0.835648`. The table gives exact/corrected `= 0.9659`: the corrected formula is 3.5% high, an error of order `1/S₀² ≈ 0.03`, the same as the advanced quantum mechanics book's Example 7.26.

</details>

**Exercise 11.19.** What does the Pöschl–Teller ratio tend to for `μ ≫ ω`, and why?

<details><summary>Answer</summary>

For large `k` the ratio `(k − 1)(k − 2)/((k + 1)(k + 2)) → 1 − 6/k`; at `μ = 100ω` it is 0.970. Large `μ²` swamps the localized potential `−(3/2)ω²sech²`, so the two operators become indistinguishable, and the ratio of their determinants tends to 1.

</details>

### 11.3.3 Beyond Every Order

#### A Function with a Vanishing Taylor Series

At a fixed well frequency `ω`, `e^{−S₀} = e^{−ω³/(12λ)}`. Every derivative of `e^{−c/λ}` with respect to `λ` is `e^{−c/λ}` times a polynomial in `1/λ`, and `e^{−c/λ}` beats any power as `λ → 0⁺`. The Taylor series of the splitting in `λ` is identically zero. Perturbation theory expands about one minimum and sees an anharmonic oscillator; about the other minimum it gives the same series. To every order the two lowest levels are degenerate.

**Example 11.21** (A function with a vanishing Taylor series). With `ω = 1`, the program tabulates `e^{−S₀}` divided by powers of `λ`:

```text
--- Example 11.21: A function with a vanishing Taylor series
omega = 1 fixed, S0 = 1/(12 lam): the splitting carries e^(-S0) = e^(-1/(12 lam))
   lam        S0     e^(-S0)        e^(-S0)/lam^2    e^(-S0)/lam^10   e^(-S0)/lam^20
  0.008333    10   4.5400e-05     6.5376e-01       2.8110e+16       1.7405e+37
  0.004167    20   2.0612e-09     1.1872e-04       1.3068e+15       8.2858e+38
  0.002083    40   4.2484e-18     9.7882e-13       2.7582e+09       1.7908e+36
  0.001042    80   1.8049e-35     1.6634e-29       1.1999e-05       7.9775e+24
```

Each column eventually falls to zero, even `e^{−S₀}/λ²⁰`, which first rises by a factor of 50. A perturbative coefficient of order `λ^k` would make the corresponding column tend to a constant. The two kinds of physics are related in a subtler way: the perturbation series for `E₀` diverges factorially (Bender and Wu 1969 found the same for the quartic oscillator), and the ambiguity in resumming it is of order `e^{−2S₀}`, the size of an instanton–anti-instanton pair. Perturbative and nonperturbative contributions are two halves of one function, as the zero-dimensional model of [§3.4.3](03-generating-functional.md#343-instantons-and-large-orders) showed exactly.

#### Trusting the Exact Number

Testing a 1% correction needs an "exact" splitting far better than 1%, although at `S₀ = 12` it is a difference of two levels near 9.

**Example 11.22** (Trusting the exact number).

```text
--- Example 11.22: Trusting the exact number
S0 = 12 (lam = 40.5000): E1 - E0 on [-3, 3]
  n = 1600, no extrapolation:     9.666224089e-04
  n = 800 and 1600, Richardson:   9.664522589e-04   (rel. change 1.8e-04)
  n = 2400 on [-3.6, 3.6]:        9.664521181e-04   (rel. difference < 1e-06)
  dense eigvalsh, n = 1600:       9.666224143e-04
```

The grid error is a relative `1.8 × 10⁻⁴`; one Richardson step removes it, and a larger grid in a wider box changes the result by less than `10⁻⁶`. A dense solver agrees with the tridiagonal one to eight digits.

#### Exercises

**Exercise 11.20.** Show that all derivatives of `f(λ) = e^{−1/λ}` vanish as `λ → 0⁺`.

<details><summary>Answer</summary>

By induction `f^{(n)}(λ) = P_n(1/λ)e^{−1/λ}` with a polynomial `P_n`, since differentiating gives `(−P_n′(1/λ)/λ² + P_n(1/λ)/λ²)e^{−1/λ}`. With `u = 1/λ → ∞`, `u^m e^{−u} → 0` for every `m`, so each derivative tends to 0.

</details>

**Exercise 11.21.** Why does `double_well_splitting_exact` add `(fine − coarse)/3`?

<details><summary>Answer</summary>

The finite-difference error is `c h² + O(h⁴)`. Halving `h` quarters it, so `fine − coarse = −(3/4)c h²_coarse = −3 c h²_fine`, and `fine + (fine − coarse)/3` removes the `h²` term. This is Richardson extrapolation, as in the computational-physics book, §1.3.2.

</details>

## 11.4 Topology

The index `n₊ − n₋` and the instanton number are examples of one idea: an integral over smooth fields that can take only integer values, and so cannot change under continuous deformation. This sub chapter makes it concrete with winding numbers, classifies the vacua of Yang–Mills theory, and measures a topological charge on a lattice.

### 11.4.1 Winding Numbers

#### Maps from a Circle to a Circle

A U(1) phase `e^{iφ(s)}` around a closed loop is a map from a circle to a circle. Its *winding number* is the number of times the phase goes around as the loop is traversed once,

    w = (1/2π) ∮ dφ ∈ ℤ.

It is an integer because the phase returns to its start, and a continuous integer-valued function is constant: a rubber band wound three times around a pole stays so however it is stretched, unless it is cut. On a computer the loop is sampled at points `φ_k`, and `winding_number(phases)` adds the steps reduced to `(−π, π]`:

    w = (1/2π) Σ_k arg e^{i(φ_{k+1} − φ_k)}.

This is an integer for any input, and equals the continuum winding when every step is smaller than `π`.

**Example 11.23** (Winding numbers of a circle map). The program samples `e^{ikφ}` at 50 points, adds noise, and then undersamples:

```text
--- Example 11.23: Winding numbers of a circle map
e^(ik phi) on 50 points, k = -2, 0, 1, 3: [-2, 0, 1, 3]
  with 0.3 rad of random noise added:     [-2, 0, 1, 3]
  k = 24, 26, 30 (steps 2 pi k/50 near or above pi): [24, -24, -20]
```

Noise of 0.3 rad changes nothing. For `k = 26` and `30` the steps exceed `π` and are read as negative, giving `k − 50`: aliasing, the lattice's way of cutting the rubber band. [§11.4.3](#1143-topological-charge-on-a-lattice) meets the same limit.

#### Vacua of Yang–Mills and the BPST Instanton

In Yang–Mills theory in the gauge `A₀ = 0`, a classical vacuum has zero field strength, so the spatial gauge field is a pure gauge, `A_i = (i/g)U∂_iU⁻¹`, with `U(x)` an SU(2) matrix at each point of space. If `U → 1` at spatial infinity, space is effectively a three-sphere, and `U` is a map `S³ → SU(2) ≅ S³`. Such maps have a winding number `n ∈ π₃(SU(2)) = ℤ`, the number of times `U` covers the group. Vacua with different `n` are related only by *large* gauge transformations, not deformable to the identity, and are separated by energy barriers like the wells of [§11.3](#113-instantons).

The tunnelling solution between them is the BPST instanton (Belavin, Polyakov, Schwartz and Tyupkin 1975), a solution of the Euclidean equations with `F = ±F̃` (self-dual). Its topological charge

    Q = (g²/32π²) ∫d⁴x F^a_μν F̃^a_μν

is the change of winding number between `τ = −∞` and `τ = +∞`, and equals 1. The Bogomolny argument, `∫(F ∓ F̃)² ≥ 0`, gives `S = (1/4)∫F² ≥ (8π²/g²)|Q|`, with equality for self-dual fields: the instanton has the smallest action in its sector, `S = 8π²/g²`. The charge density is

    (g²/32π²) F^a F̃^a = (6/π²) ρ⁴ / (x² + ρ²)⁴,

for an instanton of size `ρ` centred at the origin. The size `ρ` is arbitrary, since classical Yang–Mills theory has no length scale. The factor `1/32π²` is the index density of [§11.1.3](#1113-the-anomaly-in-the-measure), and a fermion in an instanton background has `|Q|` zero modes.

**Example 11.24** (The BPST instanton's topological charge). The program integrates the density over `d⁴x = 2π²r³dr` for three sizes, and evaluates the tunnelling factor `e^{−8π²/g²} = e^{−2π/α_s}`:

```text
--- Example 11.24: The BPST instanton's topological charge
charge density (g^2/32pi^2) F Ftilde = (6/pi^2) rho^4/(x^2 + rho^2)^4:
  rho = 0.5: Q = 1.0000000000   fraction inside |x| < rho: 0.5000000000
  rho = 1.0: Q = 1.0000000000   fraction inside |x| < rho: 0.5000000000
  rho = 2.0: Q = 1.0000000000   fraction inside |x| < rho: 0.5000000000
  action 8 pi^2/g^2 = 2 pi/alpha_s; tunnelling factor e^(-2 pi/alpha_s):
    alpha_s = 0.118: 2 pi/alpha_s =  53.247   e^(-2 pi/alpha_s) = 7.499e-24
    alpha_s = 0.300: 2 pi/alpha_s =  20.944   e^(-2 pi/alpha_s) = 8.020e-10
    alpha_s = 0.500: 2 pi/alpha_s =  12.566   e^(-2 pi/alpha_s) = 3.487e-06
```

`Q = 1` for every size, half of it inside `|x| < ρ`. The tunnelling factor is negligible at `α_s(M_Z)` but not at `α_s = 0.5`. Through asymptotic freedom ([§10.4.3](10-asymptotic-freedom.md#1043-where-perturbation-theory-ends)) `α_s` grows with `ρ`, so large instantons are not suppressed, and the dilute gas fails for the instantons that matter most.

#### Exercises

**Exercise 11.22.** Electroweak instantons violate baryon number ('t Hooft 1976) with a rate proportional to `e^{−16π²/g²} = e^{−4π/α_W}`. Evaluate it for `α_W = 1/30`.

<details><summary>Answer</summary>

`e^{−120π} = 10^{−163.7}`. Baryon-number violation by tunnelling exists, but at zero temperature it is far too slow ever to be seen.

</details>

**Exercise 11.23.** Use the Bogomolny bound to give the smallest action of a configuration with `Q = 2` at `α_s = 0.3`.

<details><summary>Answer</summary>

`S ≥ 8π²|Q|/g² = 2π|Q|/α_s = 41.8879`, reached by two instantons, dilute or not, which is also the action of a widely separated pair.

</details>

### 11.4.2 θ Vacua

#### Bloch Waves in the Space of Vacua

Label the classical vacua `|n⟩` by their winding number. Instantons connect `|n⟩` to `|n ± 1⟩`, as the double-well instanton connected `−a` to `+a`, but now the "wells" form an infinite periodic chain. A large gauge transformation `T` maps `|n⟩` to `|n + 1⟩` and commutes with the Hamiltonian, so the energy eigenstates are eigenstates of `T`, with eigenvalue `e^{−iθ}`:

    |θ⟩ = Σ_n e^{inθ} |n⟩.

This is Bloch's theorem, with the winding number as lattice site and `θ` as crystal momentum; the dilute gas gives a band `E(θ) = E₀ − 2Ke^{−S₀} cos θ`, like a tight-binding electron's. Unlike a crystal momentum, no gauge-invariant operator changes `θ`: each value labels a separate world.

A pendulum shows the structure exactly. In `H = (p_φ − θ/2π)²/2I + V₀(1 − cos φ)` the minima `φ = 2πn` are one physical point, and `θ` is a flux threading the ring, as in the Aharonov–Bohm effect (the advanced quantum mechanics book, §5.4.2): no classical equation changes, but a path winding once picks up `e^{iθ}`. The instanton is the pendulum swinging over the top in imaginary time, with `S₀ = ∫√(2IV)dφ = 8√(IV₀)` and well frequency `ω = √(V₀/I)`; the same determinant method as in [§11.3.2](#1132-the-dilute-instanton-gas), with the `ℓ = 1` Pöschl–Teller operator `ω²[1 − 2 sech²(ωτ)]` and `det′/det₀ = 1/(4ω²)`, gives `K = ω√(2S₀/π)`.

**Example 11.25** (A θ band: the pendulum). The program diagonalizes the rotor in the basis `e^{inφ}`, `|n| ≤ 60`, where the kinetic term is diagonal and the cosine couples neighbours:

```text
--- Example 11.25: A theta band: the pendulum
H = (p_phi - theta/2pi)^2/2 + V0 (1 - cos phi), I = 1: S0 = 8 sqrt(V0), omega = sqrt(V0)
   V0    S0      W = E(pi) - E(0)   4 omega sqrt(2 S0/pi) e^-S0   ratio    [E(pi/2)-E(0)]/W
     1   8.000    2.666990e-03       3.028232e-03               0.8807   0.49724
     2  11.314    1.701371e-04       1.852833e-04               0.9183   0.49987
     4  16.000    2.710235e-06       2.873283e-06               0.9433   0.50000
     8  22.627    6.142520e-09       6.395878e-09               0.9604   0.49996
```

The width approaches the instanton value, and `E(π/2) − E(0)` is half of it: a pure cosine band, the signature of independent instanton events. The program also checks periodicity in `θ`.

#### The θ Term, the Quark Masses and the η′

In Yang–Mills theory the same physics appears as a term in the Lagrangian,

    𝓛_θ = θ (g²/32π²) F^a_μν F̃^{aμν},

whose integral is `θQ`. It is a total derivative, changes no Feynman diagram, weights the sectors by `e^{iθQ}`, and violates `P` and `CP`. With quarks, the anomaly links it to the quark masses: a chiral rotation of a quark by `α`, which rotates the phase of its mass by `2α` (Exercise 11.1), also shifts `θ` by `2α` (with a sign fixed by the conventions) through the anomaly's Jacobian. Only the combination `θ̄ = θ − arg det M_q` is physical. The unseen neutron electric dipole moment bounds `θ̄ ≲ 10⁻¹⁰`; why it is so small is the strong CP problem.

With light quarks QCD would also have a `U(1)_A` symmetry, and its breaking by the quark condensate would give another light pseudoscalar, with a mass below `√3 m_π` (Weinberg 1975). There is none. 't Hooft (1976) explained why: the `U(1)_A` current is anomalous, and instantons, through their fermion zero modes, make the anomaly act and lift the η′ mass.

**Example 11.26** (The U(1)_A problem in numbers).

```text
--- Example 11.26: The U(1)_A problem in numbers
Weinberg's bound without the anomaly: m < sqrt(3) m_pi0 = 233.79 MeV
  eta: 547.862 MeV = 2.34 x bound;  eta': 957.78 MeV = 4.10 x bound
```

The η′ is four times the bound: its mass is an effect of topology, invisible in perturbation theory.

#### Exercises

**Exercise 11.24.** For the free rotor (`V₀ = 0`) find the ground-state energy as a function of `θ`, and show that at `θ = π` it is doubly degenerate.

<details><summary>Answer</summary>

The levels are `(n − θ/2π)²/2I`. At `θ = π` the states `n = 0` and `n = 1` both have `(1/2)²/2 = 1/8` (for `I = 1`). The program confirms `E₀(π) = 0.125` and `E₀(2π) = E₀(0)`. A degeneracy at `θ = π` is generic: `θ → −θ` is a symmetry only at `θ = 0` and `π`.

</details>

**Exercise 11.25.** Why does the `θ` term change no Feynman diagram, although it changes the energy of the vacuum?

<details><summary>Answer</summary>

`FF̃ = ∂_μK^μ` is a total derivative (`K^μ` is the Chern–Simons current), so its integral depends only on the fields at infinity. Every perturbative configuration is a small fluctuation about `A = 0`, with `Q = 0`, and sees only `e^{iθ·0} = 1`. The energy depends on `θ` through configurations with `Q ≠ 0`, weighted by `e^{−8π²|Q|/g²}`, a function with a vanishing Taylor series in `g²`, as in [§11.3.3](#1133-beyond-every-order).

</details>

### 11.4.3 Topological Charge on a Lattice

The continuum argument that `Q` is an integer assumes smooth fields. A lattice field is not smooth, and the question is whether a topological charge can be defined at all. In two dimensions, for U(1), it can, and it is exactly an integer; Lüscher (1982) showed how to define such a charge for SU(2) in four dimensions.

#### Plaquettes and Gauge Invariance

A lattice gauge field assigns an angle `θ_μ(x)` to each link from site `x` to `x + μ̂`, the phase acquired by a charged particle hopping along it. The product around an elementary square, the *plaquette*, has the angle

    θ_p(x, y) = θ₁(x, y) + θ₂(x + 1, y) − θ₁(x, y + 1) − θ₂(x, y),

the lattice version of the flux `∮A·dl = ∫F₁₂`. Under a gauge transformation `θ_μ(x) → θ_μ(x) + α(x) − α(x + μ̂)`, each `α` enters a plaquette twice with opposite signs, so `θ_p` is unchanged. `u1_plaquette_angles(theta)` computes `θ_p` for a periodic `L × L` field; the Wilson action of [§12.1.2](12-lattice-field-theory.md#1212-gauge-fields-on-links) is `β Σ_p(1 − cos θ_p)`.

**Example 11.27** (Plaquettes are gauge invariant).

```text
--- Example 11.27: Plaquettes are gauge invariant
8x8 torus, random links, random gauge transformation alpha(x):
  largest change of a link angle (mod 2 pi):      3.1213
  largest change of a plaquette angle (mod 2 pi): < 1e-12
  change of the Wilson action at beta = 2:        < 1e-10
  Q before and after: -1.0000000000, -1.0000000000
```

The links change by up to `π`; the plaquettes, the Wilson action and `Q` do not.

#### Why Q Is an Integer on a Torus

The *geometric* topological charge reduces each plaquette angle to `(−π, π]` and adds:

    Q = (1/2π) Σ_p arg e^{iθ_p}.

On a torus every link belongs to exactly two plaquettes, once with each sign, so the *unreduced* angles sum to zero: `Σ_p θ_p = 0`. Reducing each `θ_p` changes it by a multiple of `2π`, so `Σ_p arg e^{iθ_p}` is a multiple of `2π`, and `Q` is an integer for every field, smooth or rough. `u1_topological_charge(theta)` computes it.

**Example 11.28** (Why Q is an integer on a torus). For 2000 random fields, the program checks the cancellation, the integers, and the link–plaquette incidence that causes them:

```text
--- Example 11.28: Why Q is an integer on a torus
2000 random 8x8 fields: max |sum_p theta_p (unwrapped)| = < 1e-12, max |Q - round(Q)| = < 1e-12
  Q:       -7   -6   -5   -4   -3   -2   -1    0    1    2    3    4    5    6    7    8
  count:    4   10   38  105  127  232  299  334  324  250  155   64   38    7    9    4
  mean Q = +0.015, standard deviation 2.366
```

The sums vanish and every `Q` is an integer to rounding. Random fields have charges spread over `−7 … 8`, with a standard deviation of 2.37, a little above `√(64/12) = 2.31`, the spread of a sum of 64 independent uniform angles: rough fields have no smooth topology, only an integer.

#### Smooth, Deformed and Rough Fields

`u1_charge_q_field(L, q)` builds a smooth field with uniform flux `2πq/L²` per plaquette and charge `q`, the two-dimensional analogue of an instanton smeared over the torus.

**Example 11.29** (Smooth, deformed and rough fields). The program gauge transforms and deforms such fields, then increases the noise:

```text
--- Example 11.29: Smooth, deformed and rough fields
flux-q fields (q = -2, 0, 1, 3), gauge transformed and deformed by 0.2 rad: Q = [-2, 0, 1, 3]
  flux per plaquette 2 pi q/L^2 for q = 3: 0.2945 rad
  noise sigma (rad)   fraction of 200 deformed q = 2 fields that keep Q = 2
       0.2               1.000
       0.5               0.910
       1.0               0.130
       2.0               0.110
```

At 0.5 rad of noise 91% of the fields keep `Q = 2`; by 1 rad the original charge is forgotten, because plaquette angles near `±π` flip by `2π` under small changes, the aliasing of Example 11.23. A lattice charge is always an integer, but it is the continuum charge only for fields smooth on the lattice scale, which is why lattice QCD smooths gauge fields before measuring topology. [§12.3.3](12-lattice-field-theory.md#1233-compact-u1-by-monte-carlo) measures `Q` in Monte Carlo ensembles, where it is the slowest mode of the Markov chain.

#### Exercises

**Exercise 11.26.** Prove that on an `L × L` torus `Σ_p θ_p = 0` for the unreduced plaquette angles, and hence that `Q` is an integer.

<details><summary>Answer</summary>

The link `θ₁(x, y)` appears with `+` in `θ_p(x, y)` and with `−` in `θ_p(x, y − 1)`; the link `θ₂(x, y)` with `+` in `θ_p(x − 1, y)` and `−` in `θ_p(x, y)`. With periodic boundaries both plaquettes exist for every link, so each link cancels. Then `Σ arg e^{iθ_p} = Σ θ_p − 2π Σ m_p = −2π Σ m_p` for integers `m_p`. On an open lattice the boundary links do not cancel, and `Q` is not quantized.

</details>

**Exercise 11.27.** For the smooth field on an `8 × 8` torus, at what `q` does the flux per plaquette reach `π`? What charge does `u1_topological_charge` report for `q = 33`?

<details><summary>Answer</summary>

`2πq/64 = π` at `q = 32`. For `q = 33` each plaquette angle `33π/32` is reduced to `−31π/32`, and the reported charge is `33 − 64 = −31`. The charge is periodic in `q` with period `L²`: a field with more than half a flux quantum per plaquette is not smooth, and its winding is aliased, as in Example 11.23.

</details>

## Further reading

- S. L. Adler, *Axial-vector vertex in spinor electrodynamics*, Physical Review, 1969.
- J. S. Bell and R. Jackiw, *A PCAC puzzle: π⁰ → γγ in the σ-model*, Il Nuovo Cimento A, 1969.
- K. Fujikawa, *Path-integral measure for gauge-invariant fermion theories*, Physical Review Letters, 1979.
- H. B. Nielsen and M. Ninomiya, *The Adler–Bell–Jackiw anomaly and Weyl fermions in a crystal*, Physics Letters B, 1983.
- E. Witten, *An SU(2) anomaly*, Physics Letters B, 1982.
- D. J. Gross and R. Jackiw, *Effect of anomalies on quasi-renormalizable theories*, Physical Review D, 1972.
- O. Bär and U.-J. Wiese, *Can one see the number of colors?*, Nuclear Physics B, 2001.
- A. A. Belavin, A. M. Polyakov, A. S. Schwartz and Yu. S. Tyupkin, *Pseudoparticle solutions of the Yang–Mills equations*, Physics Letters B, 1975.
- G. 't Hooft, *Symmetry breaking through Bell–Jackiw anomalies*, Physical Review Letters, 1976.
- S. Weinberg, *The U(1) problem*, Physical Review D, 1975.
- S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985.
- M. Lüscher, *Topology of lattice gauge fields*, Communications in Mathematical Physics, 1982.
