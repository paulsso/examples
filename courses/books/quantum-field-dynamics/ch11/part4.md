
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

@@OUT 11.23@@

Noise of 0.3 rad changes nothing. For `k = 26` and `30` the steps exceed `π` and are read as negative, giving `k − 50`: aliasing, the lattice's way of cutting the rubber band. [§11.4.3](#1143-topological-charge-on-a-lattice) meets the same limit.

#### Vacua of Yang–Mills and the BPST Instanton

In Yang–Mills theory in the gauge `A₀ = 0`, a classical vacuum has zero field strength, so the spatial gauge field is a pure gauge, `A_i = (i/g)U∂_iU⁻¹`, with `U(x)` an SU(2) matrix at each point of space. If `U → 1` at spatial infinity, space is effectively a three-sphere, and `U` is a map `S³ → SU(2) ≅ S³`. Such maps have a winding number `n ∈ π₃(SU(2)) = ℤ`, the number of times `U` covers the group. Vacua with different `n` are related only by *large* gauge transformations, not deformable to the identity, and are separated by energy barriers like the wells of [§11.3](#113-instantons).

The tunnelling solution between them is the BPST instanton (Belavin, Polyakov, Schwartz and Tyupkin 1975), a solution of the Euclidean equations with `F = ±F̃` (self-dual). Its topological charge

    Q = (g²/32π²) ∫d⁴x F^a_μν F̃^a_μν

is the change of winding number between `τ = −∞` and `τ = +∞`, and equals 1. The Bogomolny argument, `∫(F ∓ F̃)² ≥ 0`, gives `S = (1/4)∫F² ≥ (8π²/g²)|Q|`, with equality for self-dual fields: the instanton has the smallest action in its sector, `S = 8π²/g²`. The charge density is

    (g²/32π²) F^a F̃^a = (6/π²) ρ⁴ / (x² + ρ²)⁴,

for an instanton of size `ρ` centred at the origin. The size `ρ` is arbitrary, since classical Yang–Mills theory has no length scale. The factor `1/32π²` is the index density of [§11.1.3](#1113-the-anomaly-in-the-measure), and a fermion in an instanton background has `|Q|` zero modes.

**Example 11.24** (The BPST instanton's topological charge). The program integrates the density over `d⁴x = 2π²r³dr` for three sizes, and evaluates the tunnelling factor `e^{−8π²/g²} = e^{−2π/α_s}`:

@@OUT 11.24@@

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

@@OUT 11.25@@

The width approaches the instanton value, and `E(π/2) − E(0)` is half of it: a pure cosine band, the signature of independent instanton events. The program also checks periodicity in `θ`.

#### The θ Term, the Quark Masses and the η′

In Yang–Mills theory the same physics appears as a term in the Lagrangian,

    𝓛_θ = θ (g²/32π²) F^a_μν F̃^{aμν},

whose integral is `θQ`. It is a total derivative, changes no Feynman diagram, weights the sectors by `e^{iθQ}`, and violates `P` and `CP`. With quarks, the anomaly links it to the quark masses: a chiral rotation of a quark by `α`, which rotates the phase of its mass by `2α` (Exercise 11.1), also shifts `θ` by `2α` (with a sign fixed by the conventions) through the anomaly's Jacobian. Only the combination `θ̄ = θ − arg det M_q` is physical. The unseen neutron electric dipole moment bounds `θ̄ ≲ 10⁻¹⁰`; why it is so small is the strong CP problem.

With light quarks QCD would also have a `U(1)_A` symmetry, and its breaking by the quark condensate would give another light pseudoscalar, with a mass below `√3 m_π` (Weinberg 1975). There is none. 't Hooft (1976) explained why: the `U(1)_A` current is anomalous, and instantons, through their fermion zero modes, make the anomaly act and lift the η′ mass.

**Example 11.26** (The U(1)_A problem in numbers).

@@OUT 11.26@@

The η′ is four times the bound: its mass is an effect of topology, invisible in perturbation theory.

#### Exercises

**Exercise 11.24.** For the free rotor (`V₀ = 0`) find the ground-state energy as a function of `θ`, and show that at `θ = π` it is doubly degenerate.

<details><summary>Answer</summary>

The levels are `(n − θ/2π)²/2I`. At `θ = π` the states `n = 0` and `n = 1` both have `(1/2)²/2 = 1/8` (for `I = 1`). The program confirms `E₀(π) = 0.125` and `E₀(2π) = E₀(0)`. A degeneracy at `θ = π` is generic: `θ → −θ` is a symmetry only at `θ = 0` and `π`.

</details>

**Exercise 11.25.** Why does the `θ` term change no Feynman diagram, although it changes the energy of the vacuum?

<details><summary>Answer</summary>

`F F̃ = ∂_μK^μ` is a total derivative (`K^μ` is the Chern–Simons current), so its integral depends only on the fields at infinity. Every perturbative configuration is a small fluctuation about `A = 0`, with `Q = 0`, and sees only `e^{iθ·0} = 1`. The energy depends on `θ` through configurations with `Q ≠ 0`, weighted by `e^{−8π²|Q|/g²}`, a function with a vanishing Taylor series in `g²`, as in [§11.3.3](#1133-beyond-every-order).

</details>

### 11.4.3 Topological Charge on a Lattice

The continuum argument that `Q` is an integer assumes smooth fields. A lattice field is not smooth, and the question is whether a topological charge can be defined at all. In two dimensions, for U(1), it can, and it is exactly an integer (Lüscher 1982).

#### Plaquettes and Gauge Invariance

A lattice gauge field assigns an angle `θ_μ(x)` to each link from site `x` to `x + μ̂`, the phase acquired by a charged particle hopping along it. The product around an elementary square, the *plaquette*, has the angle

    θ_p(x, y) = θ₁(x, y) + θ₂(x + 1, y) − θ₁(x, y + 1) − θ₂(x, y),

the lattice version of the flux `∮A·dl = ∫F₁₂`. Under a gauge transformation `θ_μ(x) → θ_μ(x) + α(x) − α(x + μ̂)`, each `α` enters a plaquette twice with opposite signs, so `θ_p` is unchanged. `u1_plaquette_angles(theta)` computes `θ_p` for a periodic `L × L` field; the Wilson action of [§12.1.2](12-lattice-field-theory.md#1212-gauge-fields-on-links) is `β Σ_p(1 − cos θ_p)`.

**Example 11.27** (Plaquettes are gauge invariant).

@@OUT 11.27@@

The links change by up to `π`; the plaquettes, the Wilson action and `Q` do not.

#### Why Q Is an Integer on a Torus

The *geometric* topological charge reduces each plaquette angle to `(−π, π]` and adds:

    Q = (1/2π) Σ_p arg e^{iθ_p}.

On a torus every link belongs to exactly two plaquettes, once with each sign, so the *unreduced* angles sum to zero: `Σ_p θ_p = 0`. Reducing each `θ_p` changes it by a multiple of `2π`, so `Σ_p arg e^{iθ_p}` is a multiple of `2π`, and `Q` is an integer for every field, smooth or rough. `u1_topological_charge(theta)` computes it.

**Example 11.28** (Why Q is an integer on a torus). For 2000 random fields, the program checks the cancellation, the integers, and the link–plaquette incidence that causes them:

@@OUT 11.28@@

The sums vanish and every `Q` is an integer to rounding. Random fields have charges spread over `−7 … 8`, with a standard deviation of 2.37, a little above `√(64/12) = 2.31`, the spread of a sum of 64 independent uniform angles: rough fields have no smooth topology, only an integer.

#### Smooth, Deformed and Rough Fields

`u1_charge_q_field(L, q)` builds a smooth field with uniform flux `2πq/L²` per plaquette and charge `q`, the two-dimensional analogue of an instanton smeared over the torus.

**Example 11.29** (Smooth, deformed and rough fields). The program gauge transforms and deforms such fields, then increases the noise:

@@OUT 11.29@@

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
- O. Bär and U.-J. Wiese, *Can one see the number of colors?*, Nuclear Physics B, 2001.
- A. A. Belavin, A. M. Polyakov, A. S. Schwartz and Yu. S. Tyupkin, *Pseudoparticle solutions of the Yang–Mills equations*, Physics Letters B, 1975.
- G. 't Hooft, *Symmetry breaking through Bell–Jackiw anomalies*, Physical Review Letters, 1976.
- S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985.
- M. Lüscher, *Topology of lattice gauge fields*, Communications in Mathematical Physics, 1982.
