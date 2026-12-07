## 2.3 Noether's Theorem

The energy of Example 2.4 stayed constant, and nobody had to prove it case
by case. Emmy Noether (1918) explained why: every continuous symmetry of the
action comes with a conserved current, and the current can be written down
from the Lagrangian by a fixed recipe. This sub chapter derives the recipe,
applies it to translations, which give energy and momentum, and to phase
rotations of a complex field, which give a charge.

### 2.3.1 Symmetries and Conserved Currents

A symmetry is a change of the field that leaves the physics unchanged.
"Unchanged" has a precise meaning: the action, and therefore the field
equation, is the same before and after.

#### Continuous Symmetries of the Action

Consider a family of transformations labelled by a continuous parameter
`α`, which to first order change the field by

    φ → φ + α Δφ,

where `Δφ` may depend on `φ`, its derivatives and `x`. The transformation
is a *symmetry* if the Lagrangian density changes at most by a total
divergence,

    ℒ → ℒ + α ∂_μK^μ,

for every field configuration, not just for solutions. A total divergence
integrates to a surface term and does not change the field equation
(Exercise 2.2), so this is the most general way the physics can stay the
same. Two examples cover most of this book.

- **Phase rotations of a complex field.** Let `φ` be complex, with
  Lagrangian `ℒ = ∂_μφ*∂^μφ − m²|φ|² − (λ/4)|φ|⁴`. Every term contains `φ`
  and `φ*` in pairs, so `φ → e^{−iα}φ` changes nothing: `Δφ = −iφ`,
  `Δφ* = +iφ*`, and `K^μ = 0`. (A complex field is two real fields,
  `φ = (φ₁ + iφ₂)/√2`, and the phase rotation turns `(φ₁, φ₂)` like a
  rotation of the plane. The variation is done treating `φ` and `φ*` as
  independent, which is equivalent to varying `φ₁` and `φ₂`.)
- **Translations.** Shift the field pattern by a constant four-vector,
  `φ'(x) = φ(x + b)`. To first order `Δφ = b^ν∂_νφ`. The Lagrangian density
  is not invariant: it is shifted too, `ℒ → ℒ + b^μ∂_μℒ = ℒ + ∂_μ(b^μℒ)`. That
  is a total divergence, with `K^μ = b^μℒ`, because `ℒ` has no explicit
  dependence on `x`. A Lagrangian with a position-dependent coupling, a
  background potential `V(x)`, would fail here, and would not conserve
  momentum.

The first is an *internal* symmetry, which acts on the value of the field
at each point. The second is a *space-time* symmetry, which moves the
points. Gauge invariance, the freedom to choose the reference phase
separately at each point, is the internal kind made local; Chapter 8 needs
it for the photon.

**Example 2.10** (A symmetry and a total derivative). The program builds a
complex Klein–Gordon solution from three plane waves with random on-shell
wave vectors and random complex amplitudes (seed 10). At a random event it
evaluates `ℒ` before and after a phase rotation by `α = 0.73`, and compares
the derivative of `ℒ` along a translation `b = (0.2, −0.1, 0.3, 0.05)` with
`b^μ∂_μℒ`, each by central differences:

```text
--- Example 2.10: A symmetry and a total derivative
complex field, three on-shell waves: L(x) = +4.1770924147
after phi -> e^(i 0.73) phi:            L(x) = +4.1770924147
translation by b: dL/d(eps) = -1.36667573;  b^mu d_mu L = -1.36667573
```

The phase rotation leaves `ℒ` unchanged to all ten digits, at every point:
a strict invariance, `K^μ = 0`. The translation changes `ℒ` by a definite,
nonzero amount, `−1.37` per unit `ε`, and that amount is exactly the
derivative of `ℒ` along `b`. It is a total divergence, and the action over
all space-time does not notice it.

#### Deriving the Current

Compute the change of `ℒ` under `φ → φ + αΔφ` a second time, now using the
field equation. By the chain rule,

    δℒ = α [ (∂ℒ/∂φ) Δφ + (∂ℒ/∂(∂_μφ)) ∂_μΔφ ].

On a solution the Euler–Lagrange equation lets us replace `∂ℒ/∂φ` by
`∂_μ(∂ℒ/∂(∂_μφ))`. The bracket is then the derivative of a product:

    δℒ = α ∂_μ [ (∂ℒ/∂(∂_μφ)) Δφ ]    (on solutions).

The symmetry says that the same change equals `α∂_μK^μ`. Subtracting the
two expressions gives

    j^μ = (∂ℒ/∂(∂_μφ)) Δφ − K^μ,     ∂_μ j^μ = 0  on solutions.

This is Noether's theorem. For several fields, sum the first term over the
fields (for a complex field, over `φ` and `φ*`). The equation `∂_μj^μ = 0`
reads `∂_t j⁰ + ∇·j = 0`, a continuity equation, and it says that the
*charge*

    Q = ∫ d³x j⁰

is constant: `dQ/dt = −∫d³x ∇·j = 0`, provided the current vanishes at
infinity (or the space is a ring, where there is no boundary). The charge
in any region changes only by what flows through its surface.

A bank account is the right picture. `j⁰` is the money density and `j` the
flow of transfers. Money moves from account to account but is never created
or destroyed, so the total balance is constant. Noether's theorem says that
the reason the books always balance is a symmetry.

For the complex scalar under `φ → e^{−iα}φ`, the two derivatives are
`∂ℒ/∂(∂_μφ) = ∂^μφ*` and `∂ℒ/∂(∂_μφ*) = ∂^μφ`, and

    j^μ = ∂^μφ* (−iφ) + ∂^μφ (iφ*) = i(φ* ∂^μφ − φ ∂^μφ*).

The overall sign and normalization of a Noether current are conventions
(rescaling `α` rescales `j`). The direction of rotation is chosen here so
that waves of positive frequency, `e^{−iωt}`, carry positive charge, as
§2.3.3 shows. Rotating the other way, `φ → e^{+iα}φ`, gives `−j^μ`, which is
equally conserved.

**Example 2.11** (The divergence of the U(1) current). The program
evaluates `j^μ` for the field of Example 2.10 at the same random event and
computes `∂_μj^μ` by central differences with `h = 10⁻⁴`:

```text
--- Example 2.11: The divergence of the U(1) current
at a random event: j^mu = (+27.747844, -8.786086, -11.883210, -7.477973)
  d_t j^0 = +1.22468041,  |d_mu j^mu| < 1e-6  (central differences, h = 1e-4)
```

The charge density at this point is changing, at a rate `1.22`, but the
four-divergence vanishes to the accuracy of the differences: charge is
flowing in or out through the spatial current, not appearing or
disappearing. The cancellation happens for any mass, because
`∂_μj^μ = i(φ*□φ − φ□φ*)`, and any field with `□φ = −m²φ` and real `m²`
makes the two terms equal.

#### Exercises

**Exercise 2.12.** A particle has `L = ½q̇² − V(q)`. Apply Noether's
recipe in one dimension (time only) to the time translation
`q(t) → q(t + ε)`. What is the conserved quantity?

<details><summary>Answer</summary>

`Δq = q̇` and `L → L + ε dL/dt`, so `K = L`. The Noether charge is
`(∂L/∂q̇)Δq − K = q̇² − L = ½q̇² + V`, the energy. Energy conservation is
the Noether charge of time translations; §2.3.2 does the same for fields.

</details>

**Exercise 2.13.** Let `A^{νμ} = −A^{μν}` be any antisymmetric tensor built
from the fields. Show that `j'^μ = j^μ + ∂_νA^{νμ}` is also conserved, and
that it gives the same charge if `A` vanishes at spatial infinity.

<details><summary>Answer</summary>

`∂_μ∂_νA^{νμ} = 0` because `∂_μ∂_ν` is symmetric and `A^{νμ}` antisymmetric:
the extra term is conserved identically, without any field equation. Its
contribution to the charge is `∫d³x ∂_νA^{ν0} = ∫d³x ∂_iA^{i0}` (the
`ν = 0` term is `A^{00} = 0`), a surface integral that vanishes. Noether's
theorem therefore fixes a current only up to such terms. §2.4.2 uses this
freedom to repair the energy–momentum tensor of the Maxwell field.

</details>

### 2.3.2 Energy and Momentum: The Canonical Tensor

Translations are four symmetries at once, one for each direction of `b`.
They give four conserved currents, and the four currents form a tensor.

#### Translations Give T^{μν}

Insert `Δφ = b^ν∂_νφ` and `K^μ = b^μℒ` into the Noether current:

    j^μ = (∂ℒ/∂(∂_μφ)) b^ν∂_νφ − b^μℒ = b_ν [ (∂ℒ/∂(∂_μφ)) ∂^νφ − g^{μν}ℒ ].

`b` is arbitrary, so the bracket is conserved for each `ν` separately. It
is the *canonical energy–momentum tensor*,

    T^{μν} = (∂ℒ/∂(∂_μφ)) ∂^νφ − g^{μν}ℒ,     ∂_μT^{μν} = 0.

The index `ν` says which quantity (`ν = 0` energy, `ν = i` momentum
component `i`); the index `μ` says density (`μ = 0`) or flux (`μ = i`). The
conserved charges are

    P^ν = ∫ d³x T^{0ν}.

For the time component, `T^{00} = (∂ℒ/∂φ̇)φ̇ − ℒ = πφ̇ − ℒ = ℋ`, the
Hamiltonian density of §2.1.2, so `P⁰ = H` is the energy. For the
Klein–Gordon field, `∂ℒ/∂(∂_μφ) = ∂^μφ`, so

    T^{μν} = ∂^μφ ∂^νφ − g^{μν}ℒ,     T^{0i} = φ̇ ∂^iφ = −π ∂_iφ,

and the field momentum is `P = −∫d³x π∇φ`. Time-translation symmetry gives
energy conservation, space-translation symmetry momentum conservation, and
the energy and momentum together form a four-vector `P^ν`, as they must for
a relativistic system.

**Example 2.12** (Energy and momentum of a travelling wave). For the wave
of Example 2.4, `φ = A cos(kx − ωt)`, the program evaluates the 4 × 4
matrix `T^{μν}` at each of 400 grid points at `t = 0.4` and integrates. With
`φ̇ = Aω sin(kx − ωt)` and `∂_xφ = −Ak sin(kx − ωt)`, the momentum density is
`T^{01} = −φ̇∂_xφ = A²ωk sin²(kx − ωt)`, so `P = ½A²ωkL`:

```text
--- Example 2.12: Energy and momentum of a travelling wave
phi = A cos(k x - omega t), A = 0.5, k = 1.884956, omega = 2.133789, ring L = 10, t = 0.4
  E = int T^00 dx = 5.69132198   (A^2 omega^2 L/2 = 5.69132198)
  P = int T^01 dx = 5.02762304   (A^2 omega k L/2 = 5.02762304)
  P/E = 0.883384 = k/omega = 0.883384;  int T^10 dx = 5.02762304
```

`T^{00}` agrees with `ℋ` at every point, and the totals agree with the
closed forms. The ratio `P/E = k/ω` is the group velocity of
§2.1.2, which is the velocity of a particle with `E = ω`, `p = k`: the
field's energy moves at the group velocity. The last number is the energy
flux `T^{10}`, which equals the momentum density. With `c = 1` the two must
be equal: the energy flowing per unit area per unit time is the momentum
per unit volume (times `c²`). The scalar tensor passes that test because it
is symmetric, a property the Maxwell tensor of §2.4.2 will lack.

#### Symmetry and Trace

For the scalar field the canonical tensor `∂^μφ∂^νφ − g^{μν}ℒ` is manifestly
symmetric, `T^{μν} = T^{νμ}`. Its trace, `T^μ_μ = g_{μν}T^{μν}`, uses
`g_{μν}g^{μν} = 4`:

    T^μ_μ = ∂_μφ∂^μφ − 4ℒ = ∂_μφ∂^μφ − 2∂_μφ∂^μφ + 2m²φ² = −∂_μφ∂^μφ + 2m²φ².

The trace measures how the theory responds to a change of scale. A theory
with no length scale (massless, with dimensionless couplings) is classically
scale invariant, and one expects a traceless tensor. For `m = 0` the scalar
trace is `−(∂φ)²`, which vanishes only on average; the traceless tensor of a
massless scalar requires another improvement term, which we do not need.
The Maxwell field, massless and with no scale, gives a traceless tensor
after its own repair (§2.4.2).

**Example 2.13** (Symmetry and trace of the scalar tensor). The program
superposes four real on-shell waves with random wave vectors and
amplitudes (seed 13), evaluates `T^{μν}` at a random event, and compares the
trace with the formula:

```text
--- Example 2.13: Symmetry and trace of the scalar tensor
real field, four on-shell waves, at a random event: phi = -0.267402, d phi.d phi = +18.770747
  max |T - T^T| < 1e-14
  trace g_mu nu T^mu nu = -18.62773932;  -d phi.d phi + 2 m^2 phi^2 = -18.62773932
```

The tensor is symmetric and the trace matches. The mass term contributes
only `2m²φ² = 0.143` here; most of the trace comes from the kinetic
invariant `(∂φ)²`.

#### Exercises

**Exercise 2.14.** Show that the canonical tensor of a real scalar field
with any potential `V(φ)` is symmetric, and that its trace is
`T^μ_μ = −∂_μφ∂^μφ + 4V`; for `V = ½m²φ²` this is `−∂_μφ∂^μφ + 2m²φ²`.

<details><summary>Answer</summary>

`∂ℒ/∂(∂_μφ) = ∂^μφ`, so `T^{μν} = ∂^μφ∂^νφ − g^{μν}ℒ`, symmetric in `μν`.
With `g^μ_μ = 4`, the trace is `(∂φ)² − 4[½(∂φ)² − V] = −(∂φ)² + 4V`.

</details>

**Exercise 2.15.** A massless wave, `m = 0`, has `ω = k`. What is `P/E`
for it, and what does that say about the speed of its energy? Why can no
superposition of massive waves have `|P| > E`?

<details><summary>Answer</summary>

`P/E = k/ω = 1`: the energy moves at the speed of light. For any field,
`T^{00} − |T^{0i}|` is `½φ̇² + ½(∇φ)² + ½m²φ² − |φ̇||∇φ| ≥ ½(|φ̇| − |∇φ|)² ≥ 0`
pointwise, so `E ≥ |P|`. Equality needs `m = 0` and a wave that moves in
a single direction. The four-momentum
of a field configuration is never spacelike: energy cannot outrun light.

</details>

### 2.3.3 The U(1) Charge of the Complex Field

The phase symmetry of the complex field gives the simplest and most
important internal charge. Its sign tells positive frequencies from
negative ones, and in Chapter 3 it will tell particles from antiparticles.

#### The Charge of a Positive-Frequency Wave

The time component of the current of §2.3.1 is
`j⁰ = i(φ*φ̇ − φφ̇*)`, and the charge is

    Q = ∫ d³x i(φ* φ̇ − φ φ̇*).

For a field with a single positive frequency, `φ = f(x) e^{−iωt}`, the time
derivative is `φ̇ = −iωφ`, so

    i(φ*φ̇ − φφ̇*) = i(−iω|φ|² − iω|φ|²) = 2ω|f|²,     Q = 2ω ∫d³x |f|².

A positive frequency gives positive charge, in proportion to `ω`. The name
"U(1)" refers to the symmetry group: multiplication by `e^{−iα}`, the
unitary 1 × 1 matrices. On the lattice the charge is
`Q = aΣ_j i(φ_j*φ̇_j − φ_jφ̇_j*) = −2aΣ_j Im(φ_j*φ̇_j)`, which is what
`qft.lattice_field_charge(phi, v, a)` returns, with `v = φ̇`.

**Example 2.14** (The charge of a Gaussian packet). Take the packet
`φ = e^{−x²/2 + 2ix}` with velocity `φ̇ = −iω₀φ`, `ω₀ = √(k₀² + m²) = √5`, on
a ring of 256 sites with `a = 0.1`. In the continuum `∫|f|²dx = ∫e^{−x²}dx = √π`,
so `Q = 2ω₀√π`:

```text
--- Example 2.14: The charge of a Gaussian packet
phi = exp(-x^2/2 + 2ix), phi' = -i omega0 phi, omega0 = sqrt 5; N = 256, a = 0.1
  Q = a sum i(phi* phi' - phi phi'*) = 7.926655
  2 omega0 sqrt(pi)                  = 7.926655
  a sum |phi|^2 = 1.7724538509,  sqrt(pi) = 1.7724538509
```

The lattice charge equals the continuum value to all printed digits. That
is no accident: the sum `aΣe^{−x_j²}` approximates `∫e^{−x²}dx` with an
error of order `e^{−π²/a²}`, astronomically small for `a = 0.1`, because the
Gaussian is smooth (a property of sums of smooth, rapidly decaying
functions, the Poisson summation formula). This packet is the initial
condition of the leapfrog runs in §2.4.1, and `Q = 7.926655` is the number
those runs must conserve.

#### Charge, Not Probability

The advanced quantum mechanics book, §12.1.2, found that the conserved
density of the one-particle Klein–Gordon equation,
`ρ = (i/2m)(φ*∂_tφ − φ∂_tφ*)`, is negative for negative-energy solutions,
and so cannot be a probability. Up to the factor `1/2m`, that density is
`j⁰`. The one-particle theory had found the U(1) charge density and
misread it. Read as a charge, nothing is wrong:

- a wave with `e^{−iωt}`, `ω > 0`, has `Q > 0`;
- a wave with `e^{+iωt}` has `Q < 0`;
- a real field has `φ* = φ`, so `j^μ = i(φ∂^μφ − φ∂^μφ) = 0` identically.

Charge can have either sign, and a field configuration can mix both.
Chapter 3 quantizes the complex field and finds two kinds of quanta, with
charge `+1` and `−1`: particles and antiparticles. A real field has
neutral quanta that are their own antiparticles, like the `π⁰` or the
photon.

**Example 2.15** (Charges of both signs). The program evaluates
`qft.lattice_field_charge` for the packet of Example 2.14 with both signs
of the frequency, for its real part, and for two well-separated packets,
one with `e^{−i√5t}` and `k = 2` at `x = −5`, one with `e^{+i√2t}` and `k = 1` at
`x = +5`:

```text
--- Example 2.15: Charges of both signs
  phi ~ e^(-i omega t), omega = +sqrt 5 : Q = +7.926655
  phi ~ e^(+i omega t)                  : Q = -7.926655
  real part of the packet (real field)  : Q = +0.000000
  e^(-i sqrt5 t) at x = -5 plus e^(+i sqrt2 t) at x = +5: Q = +2.913398  (2 sqrt(pi)(sqrt5 - sqrt2) = 2.913398)
```

Reversing the frequency reverses the charge exactly. The real field has
exactly zero charge, not a small one, because its current vanishes term by
term. The two packets contribute `+2√5√π` and `−2√2√π`; their overlap is of
order `e^{−25}` and the total is the difference, `2.913398`. A bank
statement with a deposit and a debt shows the balance, and so does `Q`.

#### Exercises

**Exercise 2.16.** Show that `Q = 2ω∫|f|²` for `φ = f e^{−iωt}`, and that
`Q < 0` for `φ = f e^{+iωt}`. What is `Q` for a real field?

<details><summary>Answer</summary>

`φ̇ = −iωφ` gives `i(φ*φ̇ − φφ̇*) = 2ω|f|²`. Flipping the sign of `ω`
flips `Q`. For real `φ` the current vanishes identically: a real field has
no charge, and its particles are their own antiparticles.

</details>

**Exercise 2.17.** Predict `Q` for the packet `φ = e^{−x²/2}` (no `e^{2ix}`)
with `φ̇ = −imφ`, `m = 1`. Then explain why the charge of the φ⁴ field
does not depend on `λ`, while its energy does.

<details><summary>Answer</summary>

`ω = m` for `k₀ = 0`, so `Q = 2m√π = 3.544908`, which the program
confirms. The current comes from the derivative terms of `ℒ` only, through
`∂ℒ/∂(∂_μφ)`. The potential `(λ/4)|φ|⁴` contains no derivatives and so
never enters `j^μ`; it enters `T^{μν}` through the term `−g^{μν}ℒ`, and
hence the energy.

</details>

