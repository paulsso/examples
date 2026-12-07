# Chapter 11 — Anomalies, Instantons and Topology

Everything in this book so far has been built from perturbation theory and its repairs: a loop diverges, a counterterm absorbs the divergence, the renormalization group resums the logarithms, and the answer is a power series in a coupling. This chapter is about three effects that do not fit that pattern. An *anomaly* is a symmetry of the classical action that the quantum theory cannot keep, whatever regulator is chosen; it appears at one loop and never changes again. An *instanton* is a classical solution in imaginary time that describes tunnelling. Its contribution goes like `e^{−S₀}` with `S₀ ∝ 1/λ`, a function whose Taylor series in the coupling `λ` is zero at every order. *Topology* links the two. The integrated anomaly counts zero modes of the Dirac operator, the instanton carries a winding number, and both are integers that no small change of the fields can alter.

After this chapter you will be able to derive the axial anomaly from the triangle diagram, from the flow of energy levels and from the Jacobian of the fermion measure; compute `Γ(π⁰ → γγ)` and the anomaly sums of a Standard-Model generation; build the double-well instanton, its fluctuation operator and determinant, and test the dilute-instanton-gas splitting against exact diagonalization; and compute winding numbers and lattice topological charges. The chapter uses the Euclidean path integral of [Chapter 2](02-euclidean-lattice.md), the power counting and surface terms of [Chapter 4](04-loops-regularization.md), the BRST invariance of [Chapter 9](09-gauge-theories.md) and the running coupling of [Chapter 10](10-asymptotic-freedom.md). [Chapter 12](12-lattice-field-theory.md) returns to the lattice charge and to fermion doubling.

**Conventions.** Natural units `ħ = c = 1`. For the anomaly in Minkowski space the metric is `(+, −, −, −)`, `γ⁵ = iγ⁰γ¹γ²γ³`, `ε^{0123} = +1`, `F̃^{μν} = ½ε^{μνρσ}F_ρσ`, `E^i = F^{i0}` and `B^i = −½ε^{ijk}F^{jk}`, as in the quantum field theory book (§7.1.1 and §7.3.1). The index theorem is stated in Euclidean signature with `ε_{1234} = +1`. The double well uses `ħ = m = 1`, the pion MeV and eV, and lattice link angles are radians in lattice units. The functions are those of Chapter 11 of `qfd.py`. The program `book/examples/ch11.py` prints and checks every number below, and the notebook `notebooks/ch11-anomalies-instantons.ipynb` draws the figures described in words.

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

@@OUT 11.1@@

The vector and axial bilinears do not move; `(S, P)` turns through `2α` like a vector in a plane. The angle of the quark mass in this plane returns in [§11.4.2](#1142-θ-vacua), where it mixes with the vacuum angle `θ`.

#### The Triangle and the Shift Ambiguity

The symmetry first fails in the one-loop amplitude `Γ^{μνλ}(k₁, k₂)` with one axial and two vector currents, the *triangle diagram*: a fermion loop with vertices `γ^μγ⁵`, `γ^ν`, `γ^λ`, plus the diagram with the photons crossed. By the power counting of [§4.1.1](04-loops-regularization.md#411-loops-lines-and-mass-dimensions) its superficial degree is `D = 4 − 3 = 1`: four powers of momentum from `d⁴k`, minus one per fermion propagator. The integral is *linearly* divergent.

A linear divergence has a property that logarithmic ones lack, met in [§4.3.2](04-loops-regularization.md#432-shifting-the-loop-momentum) (Example 4.21): shifting the integration variable changes the value by a finite amount. In one dimension, if `g(x)` tends to different constants at `±∞`,

    ∫_{−∞}^{∞}[g(x + a) − g(x)] dx = a [g(+∞) − g(−∞)],

because the difference is `a g′(x) + ½a²g″(x) + …` and only the first term survives integration. In four dimensions Gauss's theorem does the same job, `∫d⁴k [f(k + a) − f(k)] = a^ν∮dS_ν f`. For `f^μ = k^μ/k⁴` the surface integral gives `a^μ · 2π² · ¼ = π²a^μ/2`, from the area `2π²` of the unit three-sphere and the average `⟨k̂^μk̂^ν⟩ = δ^{μν}/4` over it (Euclidean signature).

**Example 11.2** (Shifting a linearly divergent integral). The program integrates the 1D difference for `g = x/√(x² + 1)` (jump 2), and the 4D integral of `f^μ = k^μ/(k² + 1)²` over a ball of radius `K`, shifted by `a = 0.3`; the unshifted 4D integral vanishes by symmetry:

@@OUT 11.2@@

The results tend to `2a = 0.6` and `π²a/2 = 1.480441` whatever the cutoff. The value sits on the surface at infinity, and relabelling the loop momentum adds or removes it.

In the triangle, nothing fixes how the external momenta are routed through the loop. Two routings differ by a shift `a = αk₁ + βk₂` and hence by a finite term proportional to `ε^{μνλρ}a_ρ`. The amplitude is ambiguous by two free parameters, and this freedom decides which current is conserved.

#### The Anomaly Equation

Conservation of `j^ν` and `j^λ` means `k₁_νΓ^{μνλ} = k₂_λΓ^{μνλ} = 0`, and conservation of `j⁵` means `(k₁ + k₂)_μΓ^{μνλ} = 0`. The two routing parameters can impose two of these conditions, not three. Gauge invariance is not negotiable, since without it the Ward identities and the decoupling of unphysical polarizations ([§9.3.2](09-gauge-theories.md#932-gauge-independence-and-unitarity)) are lost, so the routing is fixed to conserve the vector current, and the axial divergence is what it has to be. Adler (1969) and Bell and Jackiw (1969) found, for one Dirac fermion of charge `e`,

    ∂_μ j⁵^μ = 2im ψ̄γ⁵ψ + (e²/2π²) E·B.

The second term is the *axial anomaly*. Every regulator agrees once the vector current is conserved. In Pauli–Villars regularization a heavy fermion's mass term `2iMψ̄_Mγ⁵ψ_M` tends to the anomaly as `M → ∞`; in dimensional regularization no `γ⁵` anticommutes with all `d` gamma matrices ('t Hooft and Veltman 1972), and the leftover components produce the same term.

With this book's conventions the program checks that

    F_μν F̃^{μν} = ½ ε^{μνρσ}F_μνF_ρσ = −4 E·B,     F_μνF^{μν} = 2(B² − E²),

so the anomaly reads `∂_μj⁵^μ = 2imψ̄γ⁵ψ − (e²/8π²)F_μνF̃^{μν}`. The sign of this `FF̃` form depends on the signs chosen for `ε^{0123}`, for `γ⁵` and for `E` in terms of `F`. Books differ in all three, so the anomaly appears in print with either sign. The `E·B` form does not depend on them, and [§11.1.2](#1112-spectral-flow) derives it, sign included, by counting levels. `E·B` is a pseudoscalar, as the divergence of an axial current must be.

**Example 11.3** (The γ⁵ trace and F F̃). The anomaly needs a trace of four gamma matrices and a `γ⁵`, `Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}` (the quantum field theory book, §7.3.1). The program checks all 256 index sets and evaluates the field invariants for one `E` and `B`:

@@OUT 11.3@@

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

Parallel: `−4·6 = −24`. Crossed: `E·B = 0`, and the anomaly does nothing. With `ε^{0123} = −1`, `F F̃ = +4E·B` and the anomaly is written `+(e²/8π²)FF̃`; the physical statement `∂j⁵ = (e²/2π²)E·B` is unchanged.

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

@@OUT 11.4@@

`Q` stays 0 and `Q₅` rises by 2 per flux quantum. The vacuum charge is the periodic sawtooth `Φ − ½ − ⌊Φ⌋`, as it must be, since `Φ` and `Φ + 1` are the same physics. The evolved state leaves the vacuum behind: at `Φ = 1.25` it is one right mover above it.

#### One Regulator, One Symmetry

Why not regulate by the label, `e^{−ε|n|}`? Then each level keeps its weight as it moves, and the evolved `Q_R` never changes. The price is gauge invariance: the large gauge transformation `Φ → Φ + 1` relabels `n → n + 1`, and a cutoff on `|n|` is a different cutoff afterwards.

**Example 11.5** (One regulator, one symmetry). Both regulators, for the vacuum and the evolved state:

@@OUT 11.5@@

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

@@OUT 11.6@@

Only `σ_z = +1` reaches zero. The rate from counting channels equals `(e²/8π²)|FF̃|` with `|F F̃| = 4EB`: a one-loop Feynman integral and a count of Landau levels give the same number.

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

@@OUT 11.7@@

At `t = 0.01` each chirality has nearly the free `1/(4πt) = 7.96` modes per area, but the difference is `1/2π` exactly. At `t = 10` only the zero modes survive, all of chirality `+`, and the difference is the same.

#### Zero Modes, the Index and Adler–Bardeen

That the large- and small-`t` limits agree is no coincidence. For `λ_n ≠ 0`, `γ⁵φ_n` is an eigenmode with eigenvalue `−λ_n`, hence orthogonal to `φ_n`, so `∫φ_n†γ⁵φ_n = 0` whatever its weight. Only zero modes, of definite chirality, survive:

    ∫d⁴x 𝒜(x) = n₊ − n₋     for every M.

This is the McKean–Singer argument. Equating the two limits gives the Atiyah–Singer index theorem for the Dirac operator,

    n₊ − n₋ = (e²/32π²) ∫d⁴x ε_μνρσ F_μνF_ρσ  (4D),     n₊ − n₋ = (e/2π) ∫d²x F₁₂  (2D).

The left side is an integer, so the smooth integral on the right can take only integer values and no small change of `F` alters it: it is *topological* ([§11.4](#114-topology)). It also explains the theorem of Adler and Bardeen (1969) that the anomaly has no corrections beyond one loop. A factor `1 + ce² + …` would make the integrated anomaly non-integer for fields of integer index. A count cannot be renormalized.

**Example 11.8** (The four-dimensional index from two Landau problems). On a Euclidean four-torus with constant fields in the 12- and 34-planes, `(iD̸)²` splits into two 2D Landau problems; the 4D chirality is the product of the 2D ones and the levels add. With fluxes `N₁₂ = 2`, `N₃₄ = 3`:

@@OUT 11.8@@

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
