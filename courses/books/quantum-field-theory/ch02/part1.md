# Chapter 2 — Classical Field Theory and Noether's Theorem

Chapter 1 argued that a relativistic quantum theory with a fixed number of
particles cannot be made causal, and that the way out is to promote the
wave function's argument, the position `x`, from an operator to a label. The
basic object is then a *field*, `φ(x)`, one dynamical variable at every
point of space, and particles appear later as its quanta. Before any of that
can be quantized we need the classical theory: how a field moves, what its
energy and momentum are, and which quantities it conserves. That is the
subject of this chapter, and it is entirely classical. No `ħ` appears in it.

The chapter has one concrete model and one general theorem. The model is the
chain of masses and springs that the course module diagonalizes: a mass at
every lattice site, springs to the neighbours, and a spring to the rest
position. As the spacing `a` shrinks, the chain becomes the Klein–Gordon
field, and its lattice dispersion relation `ω² = m² + (2/a)² sin²(ka/2)`
approaches `ω² = k² + m²` with an error proportional to `a²`. The theorem
is Noether's: every continuous symmetry of the action gives a conserved
current. Translations in space and time give energy and momentum, collected
into the energy–momentum tensor `T^{μν}`. Phase rotations of a complex field
give a conserved charge, and that charge turns out to be the "probability
density" of the one-particle Klein–Gordon equation, which was never a
probability. The theorem then meets the computer. A leapfrog integrator that
respects the phase symmetry exactly conserves the charge to the last digit,
while the energy, whose symmetry the time step breaks, only wobbles. Finally
the theorem meets its limit. For the Maxwell field the energy–momentum
tensor that Noether's recipe produces is not symmetric, not gauge
invariant, and gives the wrong energy density. It has to be repaired by
Belinfante's improvement.

After this chapter you can write down the Lagrangian density of a scalar
or complex scalar field and derive its field equation, build and diagonalize
the lattice version and read off its dispersion relation and cutoff, derive
the Noether current of any continuous symmetry, compute `T^{μν}` and the
U(1) charge for a given field, explain why a symplectic integrator conserves
one Noether charge exactly and the other only approximately, and say when
the canonical energy–momentum tensor must be improved. Chapter 3 quantizes
exactly the oscillators built here, and the complex field's two signs of
charge become particles and antiparticles there. Natural units `ħ = c = 1`
and the metric `(+, −, −, −)` are used throughout, as in Chapter 1. The
chapter's notebook, `notebooks/ch02-classical-fields.ipynb`, draws the
figures described in words below, and the program `book/examples/ch02.py`
prints and checks every number quoted.

## 2.1 Lagrangian Densities and the Field Equations

A mechanical system with coordinates `q_i(t)` is specified by a Lagrangian
`L(q, q̇)`, and its equations of motion follow from requiring the action
`∫L dt` to be stationary. A field theory is the same construction with
infinitely many coordinates, one per point of space. This sub chapter makes
the step from `q_i(t)` to `φ(t, x)`, derives the field equation, and finds
the energy of the simplest field, the Klein–Gordon field.

### 2.1.1 From Particles to Fields

The index `i` of `q_i` becomes the continuous label `x` of `φ(t, x)`. Every
other step follows from requiring that the action be a relativistic
invariant built from local quantities.

#### Degrees of Freedom at Every Point

Picture a mattress of springs: a square grid of small masses, each joined to
its neighbours by springs and each able to move up and down. The height of
the mass at grid point `j` is a coordinate `q_j(t)`. If the grid is fine
enough we stop numbering the masses and describe the surface by a smooth
height `φ(t, x)`, where `x` says *which* mass, not *where* it is. That is the
first conceptual point about fields, and the most common source of
confusion: in `φ(t, x)` the position `x` is a label, as `j` was, and the
dynamical variable is the value `φ`. In single-particle quantum mechanics
`x` is the particle's coordinate and an operator. In field theory it is a
parameter, on the same footing as `t`, which is exactly what relativity
asks for.

The Lagrangian of the grid is a sum over masses, of kinetic energy minus
potential energy. In the continuum the sum becomes an integral,

    L(t) = ∫ d³x ℒ(φ, ∂_μφ),     S = ∫ dt L = ∫ d⁴x ℒ,

where `ℒ` is the *Lagrangian density*, a Lagrangian per unit volume. We
make two demands on it.

- **Locality.** `ℒ` at the point `x` depends only on `φ` and its first
  derivatives at the same point. A spring joins neighbours, never distant
  masses, and in the continuum "neighbours" means "derivatives". Locality is
  what lets the information in the field travel at a finite speed.
- **Lorentz invariance.** `ℒ` is a scalar: it has the same value at the
  same event in every inertial frame. The volume element `d⁴x` is invariant
  (a Lorentz transformation has unit determinant), so the action is then
  the same number in every frame, and so are the equations it produces.

With one real scalar field and at most two derivatives, these demands leave
little choice. The derivatives must combine into the invariant
`∂_μφ∂^μφ = φ̇² − (∇φ)²`, and the rest is a potential `V(φ)`:

    ℒ = ½ ∂_μφ ∂^μφ − V(φ),     V = ½m²φ²  (free field).

The factor ½ makes the kinetic term `½φ̇²`, like `½mv²` for a unit mass.
The sign of `(∇φ)²` is fixed by the metric. It enters as potential energy,
the energy stored in stretched springs.

**Example 2.1** (The Lagrangian density is a Lorentz scalar). Take the plane
wave `φ = A cos(k·x)` with `A = 0.5` and `k^μ = (√5, 2, 0, 0)`, so that
`k·k = 5 − 4 = 1 = m²`. Then `∂_μφ = −A sin(k·x) k_μ` and

    ℒ = ½A² sin²(k·x) k·k − ½m²A² cos²(k·x) = ½A²m² (sin²(k·x) − cos²(k·x)).

The program evaluates `ℒ` from the components at the event
`x = (0.3, 1.1, −0.4, 0.2)`, then boosts both the wave vector and the event
with `qft.boost_matrix(0.5)`, rapidity `0.5` along `x`, and evaluates it
again from the new components:

```text
--- Example 2.1: The Lagrangian density is a Lorentz scalar
frame S : k = (2.236068, 2.000000),  k.x = -1.529180,  L = +0.12456726
frame S': k = (3.563639, 3.420456),  k.x = -1.529180,  L = +0.12456726
k.k in both frames: 1.000000000000, 1.000000000000
```

In the boosted frame the wave has a higher frequency and a shorter
wavelength, a Doppler shift. Its phase `k·x` and its mass `k·k` are
unchanged, and so is `ℒ`, to all printed digits. A Lagrangian built from
`φ̇²` alone, or from `(∇φ)²` alone, would fail this test.

#### The Action Principle and the Euler–Lagrange Equation

The field equation follows from Hamilton's principle, exactly as in
particle mechanics. Vary the field, `φ → φ + δφ`, with a variation that
vanishes on the boundary of the space-time region (at the initial and
final times, and at spatial infinity). To first order,

    δS = ∫ d⁴x [ (∂ℒ/∂φ) δφ + (∂ℒ/∂(∂_μφ)) ∂_μ(δφ) ].

The second term has a derivative acting on `δφ`. Integrate it by parts,

    (∂ℒ/∂(∂_μφ)) ∂_μ(δφ) = ∂_μ[ (∂ℒ/∂(∂_μφ)) δφ ] − ∂_μ(∂ℒ/∂(∂_μφ)) δφ.

The total divergence integrates to a surface term, and the surface term
vanishes because `δφ` does. What is left is

    δS = ∫ d⁴x [ ∂ℒ/∂φ − ∂_μ( ∂ℒ/∂(∂_μφ) ) ] δφ.

`δS` must vanish for *every* `δφ`, and that is only possible if the bracket
vanishes at every point. This is the Euler–Lagrange equation of the field,

    ∂_μ ( ∂ℒ/∂(∂_μφ) ) − ∂ℒ/∂φ = 0.

Compare it with the particle version `d/dt(∂L/∂q̇) − ∂L/∂q = 0`. The time
derivative has become the four-divergence `∂_μ`, because the field depends
on all four coordinates and none of them is special. In the mattress
picture, the Euler–Lagrange equation is Newton's law for each mass, with
the force from the neighbours written as a derivative.

For the free field `ℒ = ½∂_νφ∂^νφ − ½m²φ²`, the derivative with respect to
`∂_μφ` is a little subtle, because `∂_νφ` appears twice: write
`∂_νφ∂^νφ = g^{νρ}∂_νφ∂_ρφ`. Then

    ∂ℒ/∂(∂_μφ) = ½ g^{νρ}(δ^μ_ν ∂_ρφ + ∂_νφ δ^μ_ρ) = ∂^μφ,     ∂ℒ/∂φ = −m²φ,

and the Euler–Lagrange equation is

    ∂_μ∂^μφ + m²φ = 0,   i.e.   (∂_t² − ∇² + m²) φ = 0,

the Klein–Gordon equation. The advanced quantum mechanics book, §12.1.1,
reached the same equation by quantizing `E² = p² + m²` for one particle.
Here it is the equation of motion of a classical field, and the question
"what is the probability density?" does not even arise.

**Example 2.2** (The first variation vanishes on solutions). "The action is
stationary" can be tested directly. Work in one space dimension on the
square `0 ≤ t ≤ 2`, `0 ≤ x ≤ 2`, take the bump

    η(t, x) = sin²(πt/2) sin²(πx/2),

which vanishes, with its first derivatives, on the boundary, and compute
the first-order change of `S = ∫dt dx [½φ_t² − ½φ_x² − ½m²φ²]` under
`φ → φ + εη`:

    δS/ε = ∫ dt dx [ φ_t η_t − φ_x η_x − m² φ η ].

For `φ = cos(ωt − kx)` with `ω² = k² + M²`, integration by parts turns this
into `−∫η(□ + m²)φ = (M² − m²)∫ηφ`, since `□φ = −M²φ`. The program uses
`m = 1`, `k = 1.5`, and evaluates both forms by an 80 × 80 Gauss–Legendre
rule:

```text
--- Example 2.2: The first variation vanishes on solutions
phi = cos(omega t - k x), k = 1.5, omega = sqrt(k^2 + M^2); Lagrangian mass m = 1
    M     dS (gradient form)     (M^2 - m^2) * int eta phi
  1.0     -0.0000000000          +0.0000000000
  1.2     +0.2701543819          +0.2701543819
```

When the wave's mass `M` matches the Lagrangian's `m`, the wave solves the
field equation and the first variation is zero to quadrature accuracy: the
action sits at a stationary point. When `M = 1.2`, the wave is a perfectly
good function but not a solution, and pushing it in the direction `η`
changes the action at first order. The two columns agree, which is the
integration by parts at work. The minus sign printed on the zero is
rounding.

#### Exercises

**Exercise 2.1.** Derive the field equation for
`ℒ = ½∂_μφ∂^μφ − ½m²φ² − (g/3!)φ³`. What is the equation for small
oscillations about `φ = 0`?

<details><summary>Answer</summary>

`∂ℒ/∂(∂_μφ) = ∂^μφ` and `∂ℒ/∂φ = −m²φ − (g/2)φ²`, so
`(□ + m²)φ + (g/2)φ² = 0`. For small `φ` the quadratic term is negligible
and the free Klein–Gordon equation returns. The interaction only matters
when the amplitude is large enough that `gφ/2` competes with `m²`.

</details>

**Exercise 2.2.** Show that adding a total divergence `∂_μK^μ(φ)` to `ℒ`
leaves the Euler–Lagrange equation unchanged. Why is this the field
version of the familiar statement that `L` and `L + dF/dt` give the same
mechanics?

<details><summary>Answer</summary>

`∫d⁴x ∂_μK^μ` is a surface integral by Gauss's theorem, and for a variation
that vanishes on the surface it does not change: `δ∫∂_μK^μ = ∮δK^μ dΣ_μ = 0`.
So `δS` and the field equation are unchanged. In mechanics `∫dt dF/dt`
is `F(t₂) − F(t₁)`, fixed by the endpoints; in field theory the time
derivative becomes a four-divergence and the endpoints become the boundary
of space-time. This freedom returns in Noether's theorem as the term
`K^μ`.

</details>

**Exercise 2.3.** In natural units the action is dimensionless (it is
measured in units of `ħ`), and every quantity has a dimension that is a
power of mass. Find the mass dimension of `φ` and of the coupling `λ` in
`ℒ ⊃ −(λ/4!)φ⁴` in four space-time dimensions, and in two (one space
dimension).

<details><summary>Answer</summary>

`[d^dx] = −d` and `[∂] = 1`, so `[ℒ] = d`. The kinetic term `(∂φ)²` then
gives `2 + 2[φ] = d`, `[φ] = (d − 2)/2`, and `[λ] = d − 4[φ] = 4 − d`. In four dimensions `[φ] = 1` and `[λ] = 0`; in
two, `[φ] = 0` and `[λ] = 2`.

In four dimensions `λ` is a pure number, which is why φ⁴ theory is
renormalizable (a second course in quantum field theory makes this
precise). In two dimensions the field itself is dimensionless.

</details>

### 2.1.2 The Klein–Gordon Field and Its Hamiltonian

The Klein–Gordon equation has plane-wave solutions, and a field has an
energy. This section finds both, and in doing so meets the canonical
momentum that Chapter 3 will turn into an operator.

#### Plane Waves, Phase and Group Velocity

Insert `φ = e^{−i(ωt − k·x)}` into `(∂_t² − ∇² + m²)φ = 0`. Each derivative
brings down a factor: `∂_t² → −ω²`, `∇² → −k²`. The equation becomes

    ω² = k² + m²,

the dispersion relation, which in particle language is `E² = p² + m²`.
Real fields are superpositions of `e^{−i(ωt − k·x)}` and its conjugate, for
example `A cos(k·x − ωt)`. Two velocities describe such waves. The phase
velocity `ω/k` is the speed of the crests, and since `ω > k` it always
exceeds 1, the speed of light. The group velocity `dω/dk = k/ω` is the
speed of a packet's envelope, and of the energy it carries
([§2.3.2](02-classical-fields.md#232-energy-and-momentum-the-canonical-tensor) shows this), and it is always less than 1. Their product is exactly 1.

The superluminal phase velocity is not a paradox. A crest of an infinite
plane wave carries no information, any more than the bright spot where a
searchlight beam sweeps across distant clouds. A signal requires a front,
and fronts travel at most at 1, which Chapter 4 proves for the quantum
field.

The mass `m` sets a length scale, `1/m`. In ordinary units this is the
reduced Compton wavelength `ħ/(mc) = ħc/(mc²)`, and it is the natural unit
of length for the field: a wave with `k ≪ m` behaves like a nonrelativistic
particle (`ω ≈ m + k²/2m`), a wave with `k ≫ m` like a massless one
(`ω ≈ k`). The lattice computations of this chapter set `m = 1`, which is
the same as measuring lengths in units of `1/m`.

**Example 2.3** (Phase and group velocity). For `k = 2`, `m = 1`, and for
the pion's rest energy, the program computes the velocities and the length
unit with `qft.compton_wavelength_fm`:

```text
--- Example 2.3: Phase and group velocity
k = 2, m = 1: omega = 2.236068, v_phase = omega/k = 1.118034, v_group = k/omega = 0.894427
d omega/dk by central difference: 0.894427;  v_phase * v_group = 1.000000
pion, m = 139.57039 MeV: 1/m = hbar c/(m c^2) = 1.41382 fm; k = 2m is 279.14 MeV = 1.41461 fm^-1
```

The packet of [§2.4](02-classical-fields.md#24-noether-on-the-computer-and-the-maxwell-field) is built around this mode, and moves to the right at
`0.894`. For a pion, one unit of length is `1.41382 fm`, roughly the size
of a proton, and `k = 2m` means a momentum of `279.14 MeV`, or a
wavelength `2π/k = 4.44 fm`. Converting is always the same move: multiply
or divide by `ħc = 197.327 MeV·fm` until the units come out right.

#### Conjugate Momentum and the Hamiltonian Density

Chapter 3 quantizes by imposing commutators between coordinates and their
conjugate momenta, so we need the Hamiltonian form. For a particle,
`p = ∂L/∂q̇` and `H = pq̇ − L`. For a field, each point has its own
coordinate `φ(x)` and its own momentum, the *conjugate momentum density*

    π(x) = ∂ℒ/∂φ̇,

and the Hamiltonian is `H = ∫d³x ℋ` with the Hamiltonian density
`ℋ = πφ̇ − ℒ`. For the Klein–Gordon Lagrangian, `ℒ = ½φ̇² − ½(∇φ)² − ½m²φ²`,
so `π = φ̇` and

    ℋ = ½π² + ½(∇φ)² + ½m²φ².

Read the three terms in the mattress picture. `½π²` is the kinetic energy
of the moving masses. `½(∇φ)²` is the energy stored in the springs between
neighbours, which are stretched when the surface is tilted. `½m²φ²` is the
energy in the springs that tie each mass to its rest height; they are what
give the field its mass. Each term is a square, so `ℋ ≥ 0`, with `ℋ = 0`
only for `φ = 0`. The field has a stable ground state, and every
excitation costs energy. A potential with `m² < 0` would break that, which
is the starting point of Chapter 12.

Hamilton's equations, `φ̇ = δH/δπ = π` and `π̇ = −δH/δφ = ∇²φ − m²φ`,
combine to `φ̈ = ∇²φ − m²φ`, the Klein–Gordon equation again. (The symbol
`δH/δφ` is the functional derivative: the coefficient of `δφ(x)` in the
first-order change of `H`, found by the same integration by parts as in
[§2.1.1](02-classical-fields.md#211-from-particles-to-fields).)

**Example 2.4** (The energy of a travelling wave). Put
`φ = A cos(kx − ωt)` on a ring of length `L = 10`, with `A = 0.5` and
`k = 6π/L`, the third mode around the ring. Then `π = Aω sin(kx − ωt)`,
`∂_xφ = −Ak sin(kx − ωt)`, and

    ℋ = ½A²(ω² + k²) sin²(kx − ωt) + ½A²m² cos²(kx − ωt).

Over a whole number of wavelengths `sin²` and `cos²` both average to ½, so

    H = ¼A²L(ω² + k² + m²) = ½A²ω²L.

The program integrates `ℋ` on a 400-point grid at three times:

```text
--- Example 2.4: The energy of a travelling wave
phi = A cos(k x - omega t) on a ring L = 10, A = 0.5, k = 6 pi/L = 1.884956, omega = 2.133789
  t = 0.0: H = int dx [pi^2/2 + (phi')^2/2 + m^2 phi^2/2] = 5.69132198
  t = 0.7: H = int dx [pi^2/2 + (phi')^2/2 + m^2 phi^2/2] = 5.69132198
  t = 2.3: H = int dx [pi^2/2 + (phi')^2/2 + m^2 phi^2/2] = 5.69132198
  closed form A^2 omega^2 L/2 = 5.69132198
```

The energy is the same at every time, and equal to the closed form. The
energy density itself moves (the crests of `ℋ` travel with the wave), but
its integral does not change: a first example of a conserved quantity,
which [§2.3](02-classical-fields.md#23-noethers-theorem) derives from the symmetry of the action under time
translations. The energy grows as `ω²`: for a fixed amplitude, faster
oscillations store more energy, just as for a single oscillator,
`E = ½A²ω²`.

#### Exercises

**Exercise 2.4.** Show that `ℋ` for the Klein–Gordon field can be written
as `T^{00}` of [§2.3.2](02-classical-fields.md#232-energy-and-momentum-the-canonical-tensor) and that the energy of Example 2.4 does not depend on
the direction of travel. Then compute the energy of the standing wave
`φ = A cos(kx) cos(ωt)` on the same ring, and explain why it is half that
of the travelling wave.

<details><summary>Answer</summary>

`ℋ` depends on `∂_xφ` only through `(∂_xφ)²`, so `k → −k` changes nothing.
For the standing wave, `π = −Aω cos(kx) sin(ωt)` and
`∂_xφ = −Ak sin(kx) cos(ωt)`. Averaging over `x` gives
`H = ¼A²L[ω² sin²(ωt) + (k² + m²) cos²(ωt)] = ¼A²ω²L` at every `t`. The
program finds `H = 2.84566099` at `t = 0` and `t = 0.9`, half of
`5.69132198`.

A standing wave is the sum of two travelling waves of amplitude `A/2`, each
with energy `½(A/2)²ω²L`. Their sum is `¼A²ω²L`; the cross terms average
to zero.

</details>

**Exercise 2.5.** Suppose `m² < 0` in the Klein–Gordon Lagrangian. Which
modes have imaginary `ω`, and what happens to them? Is `ℋ` still bounded
below?

<details><summary>Answer</summary>

`ω² = k² + m² < 0` for `|k| < √(−m²)`: those long-wavelength modes grow as
`e^{|ω|t}` instead of oscillating. `ℋ` contains `½m²φ² < 0`, so a uniform
field lowers the energy without limit. The theory is unstable about
`φ = 0`, and only a quartic term `λφ⁴` can stabilize it. The field then
rolls to a new minimum, which is the symmetry breaking of Chapter 12.

</details>

**Exercise 2.6.** Derive Hamilton's equations for the Klein–Gordon field
from `H = ∫d³x [½π² + ½(∇φ)² + ½m²φ²]` by computing the first-order change of
`H` under `φ → φ + δφ` and `π → π + δπ`.

<details><summary>Answer</summary>

`δH = ∫d³x [πδπ + ∇φ·∇δφ + m²φδφ] = ∫d³x [πδπ + (−∇²φ + m²φ)δφ]` after
integrating by parts. So `δH/δπ = π` and `δH/δφ = −∇²φ + m²φ`, and
`φ̇ = π`, `π̇ = ∇²φ − m²φ`. Eliminating `π` gives `φ̈ − ∇²φ + m²φ = 0`.

</details>

