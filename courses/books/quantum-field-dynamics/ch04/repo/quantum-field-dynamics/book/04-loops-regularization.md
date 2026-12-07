# Chapter 4 — Loops, Divergences and Regularization

Chapter 3 produced every Feynman diagram by differentiating the generating functional, and counted them in zero dimensions, where a diagram is worth its symmetry factor. In `d` dimensions the same diagrams carry momentum integrals. A tree has none, since momentum conservation fixes every line; a loop has one integral over a momentum that nothing fixes, and in four dimensions most such integrals diverge at large momentum. This chapter is about which integrals diverge, how badly, and how to give a divergent integral a meaning that can later be traded for a measured number.

Four ideas carry the chapter. *Power counting* reads the degree of divergence of a diagram off its external legs and the mass dimension of the coupling, and sorts theories into three classes. A *regulator*, a momentum cutoff or a continuation to non-integer dimension `d`, makes every integral finite for the time being; regulators disagree about constants and agree about logarithms. *Feynman parameters* turn a loop with several propagators into an average of loops with one, which a single master formula evaluates. And a cutoff gives the photon a mass, while dimensional regularization does not, which decides between them for gauge theories.

After this chapter you will be able to power-count any diagram, evaluate and subtract the one-loop bubble in several schemes, compute it at nonzero momentum in closed form, and explain why gauge theories are regulated dimensionally. [Chapter 5](05-phi4-renormalization.md) turns the divergent pieces into counterterms and the finite pieces into the running of the coupling.

The conventions are those of Chapter 2: natural units `ħ = c = 1`, the Euclidean signature throughout, so that `k² ≥ 0` and the propagator is `1/(k² + m²)`, and the coupling `λφ⁴/4!`. Minkowski loop integrals reach this form by the Wick rotation of the quantum field theory book, §11.2.1. In this chapter dimensional regularization uses `d = 4 − 2ε`; from [Chapter 5](05-phi4-renormalization.md) on the book writes `d = 4 − ε`, as Peskin and Schroeder (1995) do, which turns the pole `1/ε` into `2/ε`. The course functions are in the chapter-4 block of `qfd.py`, the notebook `notebooks/ch04-loops-regularization.ipynb` draws the plots described here in words, and the program `book/examples/ch04.py` prints and checks every number quoted below.

## 4.1 Power Counting

Which diagrams diverge, and how badly? At large momentum a loop integrand is a ratio of powers, and counting them turns a question about infinitely many integrals into one about a few integers.

### 4.1.1 Loops, Lines and Mass Dimensions

The degree of divergence follows from topology, which fixes the number of loops, and dimensional analysis.

#### Counting Loops in φ⁴ Diagrams

A Feynman diagram is a graph with `V` vertices, `I` internal lines joining them, and `E` external lines, the legs that carry momentum in and out. Momentum is conserved at every vertex. That gives `V` delta functions, of which one expresses overall conservation of the external momenta and fixes nothing internal. The other `V − 1` fix internal momenta in terms of the rest, so the number of internal momenta left free is

    L = I − V + 1.

These are the **loop momenta**, one for each independent closed circuit of the graph, and each is integrated with `∫dᵈk/(2π)ᵈ`. A tree has `L = 0`. Adding one internal line between vertices already joined closes one loop.

In a `φⁿ` theory every vertex has exactly `n` line ends. Each internal line uses two ends and each external line uses one, so

    nV = E + 2I.

For `φ⁴` this reads `4V = E + 2I`. These two relations are all the topology power counting needs.

The quantum field theory book, §11.1.1, pictured a loop as a closed circuit of pipes in which water can circulate at any rate without changing what enters or leaves. Quantum mechanics adds the amplitudes for every rate, and the ultraviolet divergence is the sum over arbitrarily fast circulation.

Now count powers. In `d` Euclidean dimensions each loop momentum brings `dᵈk`, which is `d` powers of momentum, and each internal line brings a propagator `1/(k² + m²)`, which falls like `k⁻²` at large `k`. Scale all loop momenta together by a factor `s`. The integrand and measure scale as `s^D`, with the **superficial degree of divergence**

    D = dL − 2I.

`D > 0` suggests a divergence like `Λ^D` for a momentum cutoff `Λ`. `D = 0` suggests a logarithm, `ln Λ`. `D < 0` suggests convergence. The word "superficial" is a warning, and [§4.1.2](#412-superficial-is-not-the-whole-story) explains it.

**Example 4.1** (Counting loops in φ⁴ diagrams). The program lists eight `φ⁴` diagrams with `V` and `I` counted by hand, most of them from Chapter 3's table: the tadpole (a line that leaves a vertex and returns to it), the bubble (two vertices joined by two lines), the sunset (two vertices joined by three lines), the double scoop (a tadpole whose loop carries a second tadpole), and the vacuum figure-eight and basketball. It checks `4V = E + 2I`, computes `L` and `D = 4L − 2I`, and compares with `4 − E`:

```text
--- Example 4.1: Counting loops in phi^4 diagrams
diagram                   E  V  I  L   D = 4L - 2I   4 - E
tadpole                   2  1  1  1        2           2
s-channel bubble          4  2  2  1        0           0
sunset                    2  2  3  2        2           2
double scoop              2  2  3  2        2           2
figure-eight (vacuum)     0  1  2  2        4           4
basketball (vacuum)       0  2  4  3        4           4
six-point triangle        6  3  3  1       -2          -2
chain of two bubbles      4  3  4  2        0           0
```

The last two columns agree for every diagram, with one, two or three loops: the sunset and the tadpole both have `D = 2`. In four dimensions the degree knows only the number of external legs.

#### The Mass Dimension of a Field and a Coupling

In natural units every quantity has a dimension that is a power of mass: momentum 1, length −1. The Euclidean action `S_E` appears in the exponent `e^{−S_E}`, so it is dimensionless. Write `[X]` for the mass dimension of `X`. The measure `dᵈx` has dimension `−d`, so every term of the Lagrangian density has dimension `d`. The kinetic term `½(∂φ)²` then fixes the field:

    2[φ] + 2 = d   ⇒   [φ] = (d − 2)/2.

In four dimensions a scalar field has dimension 1, in three dimensions ½, in six dimensions 2. With the field fixed, an interaction `gφⁿ/n!` fixes the coupling:

    [g] + n(d − 2)/2 = d   ⇒   [g] = d − n(d − 2)/2.

This is `qfd.coupling_mass_dimension(dim, field_power)`. For each `n` there is one dimension where the coupling is dimensionless, the **critical dimension** `d_c = 2n/(n − 2)`. Below it `[g] > 0`, above it `[g] < 0`.

Why should the dimension of a coupling control divergences? A dimensionless amplitude can depend on `g` only through `g·(momentum)^{−[g]}`. At high momentum a coupling with `[g] > 0` becomes effectively weaker, like a fixed force on a body that keeps getting heavier; one with `[g] < 0` becomes stronger; a dimensionless one is equally strong at every scale, until loops make it run.

**Example 4.2** (Mass dimensions of φⁿ couplings). The program evaluates `[g]` for six cases and the critical dimensions of `φ³`, `φ⁴`, `φ⁶` and `φ⁸`, checking that `[g]` vanishes at each:

```text
--- Example 4.2: Mass dimensions of phi^n couplings
  phi^3 in d = 4: [g] = 1
  phi^4 in d = 4: [g] = 0
  phi^6 in d = 4: [g] = -2
  phi^6 in d = 3: [g] = 0
  phi^3 in d = 6: [g] = 0
  phi^8 in d = 2: [g] = 2
  critical dimension d_c = 2n/(n - 2), where [g] = 0:
    phi^3: d_c = 6
    phi^4: d_c = 4
    phi^6: d_c = 3
    phi^8: d_c = 2.66667
```

`φ⁴` is marginal in our four dimensions, `φ³` in six and `φ⁶` in three. In two dimensions `[φ] = 0`, so every `φⁿ` coupling has dimension 2 and none is ever dangerous; that is why two-dimensional field theories can have arbitrary potentials. The notebook plots `[g]` against `d` for each `n`: straight lines of slope `1 − n/2` that cross zero at `d_c`.

#### The Degree from the External Legs

Now eliminate `L` and `I` from `D = dL − 2I`. With `L = I − V + 1`,

    D = dI − dV + d − 2I = (d − 2)I − dV + d.

The vertex relation gives `I = (nV − E)/2`, so

    D = (d − 2)(nV − E)/2 − dV + d
      = d − ((d − 2)/2)E − [d − n(d − 2)/2]V
      = d − ((d − 2)/2)E − [g]V.

The degree is `d`, minus `[φ]` for each external leg, minus `[g]` for each vertex: the mass dimension of the amputated amplitude that the couplings and legs do not supply, and that the loop momenta must supply as powers of the cutoff.

For `φ⁴` the coupling dimension is `[g] = 4 − d`, so

    D = d − (d − 2)E/2 + (d − 4)V,

and in four dimensions the `V` term drops out, leaving `D = 4 − E` at every order. Only the two-point function (`D = 2`, quadratic) and the four-point function (`D = 0`, logarithmic) diverge; the vacuum energy (`D = 4`) cancels from normalized correlators, as Chapter 3's vacuum bubbles did. Three subtractions, for the mass, the field normalization and the coupling (the counterterms `δm²`, `δZ` and `δλ` of [§5.1](05-phi4-renormalization.md#51-bare-and-renormalized-perturbation-theory)), suffice at every order: `φ⁴` is renormalizable in four dimensions.

**Example 4.3** (The degree from the external legs). The program evaluates the formula with `qfd.superficial_degree(dim, external, vertices)` for `V = 1, 2, 3` in four, three and six dimensions, and checks each value against `D = dL − 2I` computed from the topology, with `I = (4V − E)/2` and `L = I − V + 1`:

```text
--- Example 4.3: The degree from the external legs
D = d - (d-2)E/2 + (d-4)V against D = dL - 2I from the topology:
  d = 4, E = 2: D(V = 1, 2, 3) = 2, 2, 2
  d = 4, E = 4: D(V = 1, 2, 3) = 0, 0, 0
  d = 4, E = 6: D(V = 1, 2, 3) = -2, -2, -2
  d = 3, E = 2: D(V = 1, 2, 3) = 1, 0, -1
  d = 3, E = 4: D(V = 1, 2, 3) = 0, -1, -2
  d = 6, E = 4: D(V = 1, 2, 3) = 0, 2, 4
```

In four dimensions each row is constant. In three dimensions `D` falls by one per vertex, and in six it rises by two: the same drawing is mild or violent depending on the dimension, because the dimension of the coupling changes. The quantum field theory book, §11.1.1, found the QED counterpart, `D = 4 − (3/2)N_e − N_γ`, with the number of vertices dropping out for the same reason: `e` is dimensionless in four dimensions.

#### Exercises

**Exercise 4.1.** Derive `D = d − ((d − 2)/2)E − [g]V` for a `φⁿ` theory from `L = I − V + 1` and `nV = E + 2I`, and check it on the `φ⁴` sunset in `d = 4`.

<details><summary>Answer</summary>

Substitute `L` into `D = dL − 2I` to get `D = (d − 2)I − dV + d`. Then `I = (nV − E)/2` gives `D = d − (d − 2)E/2 − [d − n(d − 2)/2]V`, and the bracket is `[g]`. For the sunset, `E = 2`, `V = 2`, `I = 3`, `L = 2`: `dL − 2I = 8 − 6 = 2`, and the formula gives `4 − 2 − 0 = 2`.

</details>

**Exercise 4.2.** Show that `φ³` theory in `d = 6` has `D = 6 − 2E` at every order, and evaluate `D` for `(E, V) = (2, 2), (2, 4), (3, 3), (4, 2)`. Which `n`-point functions diverge? Is every one of these four diagrams a loop diagram?

<details><summary>Answer</summary>

`[g] = 6 − 3·2 = 0`, so `D = 6 − 2E`, and the program gives `D = 2, 2, 0, −2`. The one-, two- and three-point functions (`D = 4, 2, 0`) diverge, so the theory is renormalizable, the textbook model of asymptotic freedom without gauge fields. The case `(4, 2)` has `I = 1` and `L = 0`: it is a tree, a single exchange, and its "`D = −2`" only records that it falls like `1/p²`. The program prints the loop counts 1, 2, 1, 0.

</details>

**Exercise 4.3.** In Yukawa theory, `g φψ̄ψ` in `d = 4`, a fermion field has dimension `3/2` and its propagator falls like `1/k`. Show that `[g] = 0` and that `D = 4 − E_φ − (3/2)E_ψ`, with `E_φ` and `E_ψ` the external scalar and fermion legs. Why does a Yukawa theory need a `λφ⁴` term even if it is left out of the Lagrangian?

<details><summary>Answer</summary>

`[g] = 4 − 1 − 3 = 0`. With `D = 4L − 2I_φ − I_ψ` and the vertex relations `V = 2I_φ + E_φ`, `2V = 2I_ψ + E_ψ`, the lines eliminate as in the text. The fermion loop with four scalar legs (`V = 4`, `I_ψ = 4`, `L = 1`) has `D = 0`: a logarithmic divergence of the form of a `φ⁴` vertex. Its counterterm is needed, so a `λφ⁴` coupling is generated whether or not it was written down. The program checks `D = 0` for this box.

</details>

### 4.1.2 Superficial Is Not the Whole Story

Power counting looks at a diagram as a whole, scaling all loop momenta together. Two things can make the true behaviour differ from the count: a part of the diagram can diverge while the whole does not, and a symmetry can cancel the leading power, as gauge invariance does in [Sub chapter 4.4](#44-where-a-cutoff-fails-gauge-invariance). First, the count itself deserves a test.

#### What D Predicts About the Cutoff

The degree `D` makes a quantitative prediction. Take the simplest one-loop integrals, with `n` identical propagators at zero external momentum,

    I_n(Λ) = ∫_{|k|<Λ} d⁴k/(2π)⁴ 1/(k² + m²)ⁿ,

where the **hard cutoff** `Λ` stops the integration at a sphere of radius `Λ` in Euclidean momentum space. Here `D = 4 − 2n`. Power counting predicts that `I_1` grows like `Λ²`, that `I_2` grows like `ln Λ`, and that `I_3` converges, approaching its limit with a remainder that falls like `Λ⁻²`. In each case the coefficient follows from the large-`k` integrand alone. With the radial measure `d⁴k/(2π)⁴ → k³dk/(8π²)` (derived in [§4.2.1](#421-the-bubble-with-a-hard-cutoff)), the leading behaviours are `Λ²/(16π²)`, `ln(Λ²)/(16π²)` and a tail `1/(16π²Λ²)`.

The course function `qfd.loop_integral_radial(dim, power, delta, cutoff)`, the workhorse of this chapter, does the radial integral by quadrature in any dimension.

**Example 4.4** (What D predicts about the cutoff). The program evaluates `I_1`, `I_2` and `I_3` by radial quadrature with `m = 1`, scales each by the prediction of power counting, and checks each against its closed form:

```text
--- Example 4.4: What D predicts about the cutoff
I_n(Lambda) = int^Lambda d^4k/(2 pi)^4 (k^2 + 1)^-n, by radial quadrature
 Lambda   16pi^2 I_1/Lambda^2   16pi^2 I_2   16pi^2 Lambda^2 [I_3(inf) - I_3(Lambda)]
     10      0.953849          3.625022       0.985198
    100      0.999079          8.210540       0.999850
   1000      0.999986          12.815513       0.999999
```

The first and last columns approach 1, and the middle one grows by `4.6 = ln 100` per decade: a logarithm. Power counting gets the leading behaviour right, coefficient and all, because at large `k` only the powers matter; the mass enters the corrections, smaller by `m²/Λ²` (for the tadpole, `(m²/Λ²) ln(Λ²/m²)`).

#### Subdivergences and Weinberg's Theorem

In a two-loop diagram one loop momentum can be large while the other stays fixed. If the lines carrying the large momentum form a divergent **subdiagram**, the integral diverges even when the whole has `D < 0`.

Weinberg (1960) proved the precise statement: a Feynman integral converges if its superficial degree is negative for the whole diagram and for every one of its subdiagrams. In a renormalizable theory the divergent subdiagrams are copies of the few divergent functions of lower order, so the counterterms already introduced cancel them. That is why renormalization works order by order with only `δm²`, `δZ` and `δλ`.

Judging a building by the total weight it carries is superficial power counting; a building can pass that test while one beam inside it is overloaded. Weinberg's theorem is the engineer's rule that every beam, and every assembly of beams, must pass on its own.

**Example 4.5** (Divergent subdiagrams). Three diagrams and their one-loop subdiagrams: a two-loop six-point diagram (a triangle whose pair of external legs at one corner is replaced by a bubble leading to a fourth vertex that carries the pair), the chain of two bubbles, and the sunset. A subdiagram's own external legs are its unused vertex ends, `E = 4V − 2I`:

```text
--- Example 4.5: Divergent subdiagrams
  six-point, bubble on a leg pair: E = 6, V = 4, I = 5, L = 2, D = -2
     subdiagram bubble: V = 2, I = 2, L = 1, its own E = 4, D = 0
  chain of two bubbles: E = 4, V = 3, I = 4, L = 2, D = 0
     subdiagram left bubble: V = 2, I = 2, L = 1, its own E = 4, D = 0
     subdiagram right bubble: V = 2, I = 2, L = 1, its own E = 4, D = 0
  sunset: E = 2, V = 2, I = 3, L = 2, D = 2
     subdiagram any two of its three lines: V = 2, I = 2, L = 1, its own E = 4, D = 0
```

The six-point diagram has `D = −2` yet diverges logarithmically, from the region where the bubble's loop momentum is large and the outer one is not. The chain diverges like `(ln Λ)²`, one logarithm per bubble (Exercise 4.5). The sunset hides three overlapping bubbles that share lines; overlapping divergences were the hardest part of the all-orders proof, which the BPHZ construction of Bogoliubov, Parasiuk, Hepp and Zimmermann completes.

#### Exercises

**Exercise 4.4.** The sunset has `D = 2`. Expand it in its external momentum `p`: `Σ(p²) = Σ(0) + p²Σ′(0) + …`. What is the degree of divergence of `Σ′(0)`? Which counterterm does it require, and why does the one-loop tadpole not require it?

<details><summary>Answer</summary>

Each derivative with respect to `p` lowers the degree by one, since `p` enters only through propagators `1/((k + p)² + m²)`. So `Σ(0)` has `D = 2` and `Σ′(0)`, two derivatives, has `D = 0`: a logarithmic divergence proportional to `p²`, which needs the wave-function counterterm `δZ p²`. The tadpole does not depend on `p` at all, since the external momentum never flows through its loop, so at one loop `δZ = 0`. [§5.1.2](05-phi4-renormalization.md#512-one-loop-the-tadpole-and-the-mass) uses exactly this.

</details>

**Exercise 4.5.** At zero external momentum the chain of two bubbles is proportional to the product of two one-loop bubbles, `I_Λ²`. How does it grow with `Λ`, and how does that square with `D = 0`? Evaluate `I_Λ²` at `Λ = 1000m`.

<details><summary>Answer</summary>

`I_Λ² ≈ [(ln(Λ²/m²) − 1)/16π²]²` grows like `(ln Λ)²`, faster than `D = 0` suggests: the extra logarithm comes from the subdiagrams, while `D` counts only the overall scaling. At `Λ = 1000m` the program gives 0.00658616. Once the one-loop counterterm diagrams are added, what still diverges is momentum independent, a local term for the two-loop counterterm, whose `(ln Λ)²` coefficient the one-loop one fixes: a first glimpse of the renormalization group of [Chapter 6](06-renormalization-group.md).

</details>

### 4.1.3 Three Classes of Theories

The sign of `[g]` decides whether the list of divergent functions is finite.

#### Super-renormalizable, Renormalizable, Non-renormalizable

From `D = d − ((d − 2)/2)E − [g]V`:

- If `[g] > 0`, `D` falls as `V` grows. Only finitely many diagrams diverge at all. The theory is **super-renormalizable**.
- If `[g] = 0`, `D` does not depend on `V`. Infinitely many diagrams diverge, but only in finitely many functions, the ones with few external legs. The theory is **renormalizable**: a finite number of counterterms suffices to all orders.
- If `[g] < 0`, `D` grows with `V`. Every function eventually diverges, and each new order demands new counterterms with more legs or more derivatives. The theory is **non-renormalizable**.

For `φ⁴` these three cases are `d = 3`, `4` and `6`. Picture each vertex turning a tap that feeds the divergences: a coupling of positive dimension closes it a little more each time, a dimensionless one leaves it where it is, and one of negative dimension opens it further until the flood reaches every function.

**Example 4.6** (φ⁴ in three, four and six dimensions). The program prints `D(V)` for the two- and four-point functions, checks that `D` changes by `d − 4` per vertex, and then searches all `φ⁴` loop diagrams with up to 20 vertices in `d = 3` for those with `D ≥ 0`:

```text
--- Example 4.6: phi^4 in three, four and six dimensions
  D(V) for V = 1..6:
    d = 3, E = 2:   1   0  -1  -2  -3  -4
    d = 3, E = 4:   0  -1  -2  -3  -4  -5
    d = 4, E = 2:   2   2   2   2   2   2
    d = 4, E = 4:   0   0   0   0   0   0
    d = 6, E = 2:   4   6   8  10  12  14
    d = 6, E = 4:   0   2   4   6   8  10
  divergent loop diagrams (L >= 1, D >= 0, E >= 2) of phi^4 in d = 3, V <= 20:
    E = 2, V = 1, L = 1: D = 1
    E = 2, V = 2, L = 2: D = 0
```

In three dimensions only two loop diagrams with external legs diverge: the one-loop tadpole, linearly, and the two-loop sunset, logarithmically. Both are mass corrections, so `φ⁴` in three dimensions needs only a mass counterterm. (The table's `E = 4`, `V = 1`, `D = 0` is the bare vertex, a tree, which the search skips.) This is the theory of the critical point of the three-dimensional Ising model in §7.1.1. In six dimensions the four-point function diverges quadratically at `V = 2` and like `Λ¹⁰` at `V = 6`.

#### Fermi's Theory and the Electroweak Scale

The classic non-renormalizable theory is Fermi's description of beta decay, a contact interaction of four fermion fields with strength `G_F`. A fermion field has dimension `3/2`, so four of them have dimension 6, and `[G_F] = 4 − 6 = −2`. Every amplitude is a power series in `G_F E²`, with `E` the energy of the process: tiny at low energy, which is why the weak interaction is weak, and of order one at high energy, where probabilities computed from it would exceed one.

The resolution is that the contact interaction is the low-energy limit of the exchange of a heavy W boson, whose propagator `1/(q² + M_W²)` looks like the constant `1/M_W²` when `q ≪ M_W`. The negative dimension of `G_F` is the fingerprint of that mass: `G_F/√2 = g²/(8M_W²)`, with `g` the dimensionless weak coupling. The scale it points to is the electroweak scale `v = (√2 G_F)^{−1/2}`.

**Example 4.7** (Fermi's constant and the electroweak scale). The program takes `qfd.G_FERMI_GEV2`, the CODATA 2022 value of `G_F`, and computes the scales and the expansion parameter at several energies:

```text
--- Example 4.7: Fermi's constant and the electroweak scale
  G_F = 1.1663787e-05 GeV^-2, [G_F] = -2
  G_F^(-1/2) = 292.81 GeV,  v = (sqrt(2) G_F)^(-1/2) = 246.22 GeV
  E =    1.00 GeV: G_F E^2 = 1.166e-05
  E =   10.00 GeV: G_F E^2 = 0.001166
  E =  100.00 GeV: G_F E^2 = 0.1166
  E =  292.81 GeV: G_F E^2 = 1
```

At the few MeV of nuclear beta decay the expansion parameter is about `10⁻¹⁰`; at 293 GeV it reaches one. The W boson (80 GeV) and `v = 246.22 GeV` appear just below. A non-renormalizable theory announces the scale of its own breakdown, and new physics must appear at or below it.

#### Gravity and Effective Theories

Newton's constant is the same story. `G_N` has dimension −2, and the scale it defines is the **Planck mass** `M_Pl = G_N^{−1/2}`. Quantum gravity, expanded around flat spacetime, is non-renormalizable: each loop brings another factor of `G_N E²` and new counterterms. Yet its low-energy predictions are trusted, because it is an **effective field theory**: valid below a scale, with every interaction allowed by symmetry included and the non-renormalizable ones suppressed by powers of `E` over that scale. At any fixed order in `E/M` finitely many counterterms absorb the divergences, and everything else is predicted. Renormalizability is then not a law of nature but a statement about scales: a renormalizable theory is one that does not need to tell us where it ends. [§6.3.2](06-renormalization-group.md#632-relevant-irrelevant-and-marginal) recasts the three classes as relevant, marginal and irrelevant operators under the renormalization group.

**Example 4.8** (Newton's constant and the Planck mass). The program converts `G` from SI units to `GeV⁻²` with `ħ`, `c` and the electron-volt, compares with the CODATA value of `G/(ħc)`, and forms the Planck mass:

```text
--- Example 4.8: Newton's constant and the Planck mass
  G_N/(hbar c) = 6.70883e-39 GeV^-2 (CODATA table: 6.70883e-39)
  M_Pl = G_N^(-1/2) = 1.22089e+19 GeV;  M_Pl / v = 4.959e+16
  G_N E^2 at E = 1 TeV: 6.71e-33
```

At collider energies the gravitational expansion parameter is `7 × 10⁻³³`: gravity's non-renormalizability is real and irrelevant to every experiment yet done. Why the two scales differ by 17 orders of magnitude is the hierarchy problem, tied to the quadratic divergence of a scalar mass met in [§4.4.2](#442-cutoff-against-dimensional-regularization).

#### Exercises

**Exercise 4.6.** Show that `φ⁶` theory in `d = 3` is renormalizable by power counting, and list its divergent `n`-point functions.

<details><summary>Answer</summary>

`[φ] = ½`, so `[g] = 3 − 6·½ = 0` and `D = 3 − E/2` for every `V`. With `E` even, the two-, four- and six-point functions diverge (`D = 2, 1, 0`) and the eight-point function and beyond converge superficially. The program's formula gives `D = 2, 1, 0, −1` for `E = 2, 4, 6, 8`, the same at `V = 1, 2, 3`. This theory describes tricritical points in three dimensions.

</details>

**Exercise 4.7.** Evaluate `G_F E²` at the W mass, `E ≈ 80.4 GeV`. Is perturbation theory in Fermi's theory still useful there?

<details><summary>Answer</summary>

`G_F (80.4 GeV)² = 0.0754`, a usable expansion parameter. But there the W propagator is no longer constant and the contact interaction misses the W pole: Fermi's theory fails at the W mass, below the scale where its own expansion breaks down.

</details>

**Exercise 4.8.** The electron's magnetic moment could be changed by adding a **Pauli term** `c ψ̄σ_μνψF_μν` to the QED Lagrangian, with `[F_μν] = 2`. Find `[c]`. Why, then, is the electron's anomalous magnetic moment a finite prediction of QED?

<details><summary>Answer</summary>

`[c] = 4 − 2·(3/2) − 2 = −1`, so the Pauli term is non-renormalizable and absent from QED. With no such term there is no counterterm for it, and renormalizability guarantees that the loop corrections to it are finite: a prediction, Schwinger's `α/2π` at one loop. In an effective theory it would appear with `c ~ 1/M`, suppressed by `m_e/M`.

</details>

## 4.2 Regulating the One-Loop Bubble

A divergent integral cannot be evaluated, only defined. A **regulator** makes every loop integral finite, at the price of a parameter, a cutoff `Λ` or the dimension `d`, which is removed once the divergences have been absorbed into measured quantities. This sub chapter applies two regulators to the bubble of the `φ⁴` four-point function and finds what they agree on.

### 4.2.1 The Bubble with a Hard Cutoff

The bubble is the simplest divergent integral that matters, and a cutoff is the most direct way to tame it.

#### The Bubble in the Four-Point Function

At order `λ²` the four-point function of `φ⁴` contains three bubbles, one for each way of splitting the external legs into pairs. In the *s-channel* bubble legs 1 and 2 meet at one vertex and legs 3 and 4 at the other, and `p = p₁ + p₂` flows through the loop. With the Euclidean Feynman rules of Chapter 3, a vertex `−λ` and a line `1/(k² + m²)`, the 1PI four-point function to this order is

    Γ⁽⁴⁾ = λ − (λ²/2)[B(s) + B(t) + B(u)],
    B(p²) = ∫ dᵈk/(2π)ᵈ 1/[(k² + m²)((k + p)² + m²)],

where `s`, `t` and `u` are the squared momenta through the three channels. The factor ½ is the symmetry factor of the bubble: exchanging its two internal lines leaves the diagram unchanged. In zero dimensions every propagator is 1, so `B = 1` and the three bubbles give `−(3/2)λ²`, the entry of Chapter 3's table. In four dimensions `B` has `D = 0` and diverges logarithmically.

**Example 4.9** (The symmetry factor of the bubble). The symmetry factor can be checked by brute force. Expanding `exp(−∫λφ⁴/4!)` to second order gives `λ²/(2!·4!·4!)` times the sum over all Wick contractions of four external fields with two vertices of four legs each. The program enumerates all pairings of the twelve field points and classifies each contraction by its diagram:

```text
--- Example 4.9: The symmetry factor of the bubble
  12 points (4 external + 2 vertices x 4 legs): 10395 contractions = 11!!
  s               :  576 contractions, weight 576/1152 = 0.5
  t               :  576 contractions, weight 576/1152 = 0.5
  u               :  576 contractions, weight 576/1152 = 0.5
  tadpole on a leg: 2304 contractions, weight 2304/1152 = 2
```

Each channel collects `576 = 2·(4·3)·(4·3)·2` contractions: which vertex receives legs 1 and 2, how they and legs 3 and 4 attach, and how the remaining pairs join. Divided by `2!(4!)² = 1152` this is ½. The leg tadpoles, which drop out of `Γ⁽⁴⁾`, total Chapter 3's `4·½ = 2`. The combinatorics of zero dimensions carries over unchanged; only the value of each diagram changes.

#### Radial Integration in Four Dimensions

At zero external momentum the bubble is the integral `I_2` of [§4.1.2](#412-superficial-is-not-the-whole-story),

    I_Λ = ∫_{|k|<Λ} d⁴k/(2π)⁴ 1/(k² + m²)².

The integrand depends only on `|k|`, so the angular integral gives the area of the unit sphere. In `d` dimensions that area is

    S_d = 2π^{d/2}/Γ(d/2),

which follows from evaluating the Gaussian integral `∫dᵈk e^{−k²}` twice: as a product of `d` one-dimensional Gaussians it is `π^{d/2}`; in radial form it is `S_d ∫₀^∞ k^{d−1}e^{−k²}dk = S_d Γ(d/2)/2`. For `d = 2, 3, 4` the formula gives `2π`, `4π` and `2π²`. So `d⁴k/(2π)⁴ → 2π²k³dk/(16π⁴) = k³dk/(8π²)`, and with `u = k²`,

    I_Λ = (1/16π²) ∫₀^{Λ²} u du/(u + m²)²
        = (1/16π²) [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]
        → (1/16π²) [ln(Λ²/m²) − 1]    for Λ ≫ m.

The integral uses `u/(u + m²)² = 1/(u + m²) − m²/(u + m²)²`. The course's `qfd.bubble_cutoff(cutoff, mass)` is this closed form, written with `np.log1p` so that small `Λ/m` loses no digits.

**Example 4.10** (The sphere area and the cutoff bubble). The program checks the sphere areas, the Gaussian integral in radial form, and the closed form of the bubble against radial quadrature:

```text
--- Example 4.10: The sphere area and the cutoff bubble
  S_2 = 6.28318531 (known 6.28318531);  S_2 int k^1 e^(-k^2) dk = 3.14159265 = pi^(2/2)
  S_3 = 12.56637061 (known 12.56637061);  S_3 int k^2 e^(-k^2) dk = 5.56832800 = pi^(3/2)
  S_4 = 19.73920880 (known 19.73920880);  S_4 int k^3 e^(-k^2) dk = 9.86960440 = pi^(4/2)
  bubble at p = 0, m = 1, hard cutoff:
    Lambda =     10: closed form 0.02295572   radial quadrature 0.02295572
    Lambda =    100: closed form 0.05199385   radial quadrature 0.05199385
    Lambda =   1000: closed form 0.08115518   radial quadrature 0.08115518
```

The bubble grows from 0.023 to 0.081 as the cutoff grows a hundredfold, and never settles. The quantum field theory book, §11.2.1, found the same numbers for the Wick-rotated Minkowski bubble.

#### Each Decade Adds the Same Amount

A logarithmic divergence has a recognizable signature: every factor of 10 in the cutoff adds the same amount, `ln(100)/16π² = 0.0292`. The reason is scale invariance of the integrand at large `k`. There `d⁴k/k⁴` is unchanged by `k → sk`, so each shell from `Λ` to `10Λ` contributes the same as the shell before it. A photograph of the large-`k` region looks the same at every magnification; only the mass, at small `k`, breaks the pattern.

Physically, a cutoff says the theory is not trusted above `Λ`. A lattice, the crystal of spacetime of Chapter 2 and Chapter 12, is a cutoff of this kind, with `Λ ~ π/a` for spacing `a`. The cutoff is honest about our ignorance; its fault, as [§4.4.2](#442-cutoff-against-dimensional-regularization) shows, is that it can break a symmetry.

**Example 4.11** (Each decade adds the same amount). The program computes the increase of the cutoff bubble over each decade of `Λ`, and compares the bubble at `Λ = 1000m` with the large-`Λ` form:

```text
--- Example 4.11: Each decade adds the same amount
  I(10 Lambda) - I(Lambda), m = 1;  ln(100)/(16 pi^2) = 0.02916258
    Lambda =      1: 0.02173260
    Lambda =     10: 0.02903814
    Lambda =    100: 0.02916133
    Lambda =   1000: 0.02916257
  Lambda = 1000: exact 0.08115518,  (ln(Lambda^2/m^2) - 1)/(16 pi^2) = 0.08115517
```

The first decade adds less, because there the mass still matters; from then on each adds `0.0291626` to within `m²/Λ²`. In zero dimensions the bubble was the number 1; in four it is a slowly growing logarithm with coefficient `1/16π²`, which will become the rate at which the coupling runs.

#### Exercises

**Exercise 4.9.** Count the Wick contractions that produce the tadpole correction to the two-point function at order `λ`, and find its symmetry factor.

<details><summary>Answer</summary>

Six points have `5!! = 15` pairings. The tadpole attaches the external points to vertex legs (`4·3 = 12` ways) and joins the other two legs; with the `1/4!` the weight is `12/24 = ½`. The other 3 pairings leave a disconnected figure-eight. The program checks the count of 12.

</details>

**Exercise 4.10.** Replace the hard cutoff by a smooth one, multiplying the integrand by `e^{−k²/Λ²}`. Show that for `Λ ≫ m`, `16π² I = ln(Λ²/m²) − γ_E − 1`, where `γ_E = 0.5772…` is Euler's constant. What changed, and what did not?

<details><summary>Answer</summary>

With `u = k²`, `16π²I = ∫₀^∞ u e^{−u/Λ²}du/(u + m²)²`. Split `u/(u + m²)² = 1/(u + m²) − m²/(u + m²)²`: for `m ≪ Λ` the second part integrates to 1, and the first to `e^{m²/Λ²}E₁(m²/Λ²) ≈ ln(Λ²/m²) − γ_E`. The coefficient of `ln Λ²` is unchanged; the constant has moved from −1 to `−1 − γ_E`. The program finds 12.2383224 at `Λ = 1000m`, against 12.2382949.

</details>

**Exercise 4.11.** Evaluate the cutoff tadpole `∫_{|k|<Λ} d⁴k/(2π)⁴ (k² + m²)⁻¹` in closed form, and evaluate it at `Λ = 10m`.

<details><summary>Answer</summary>

`(1/16π²)∫₀^{Λ²} u du/(u + m²) = [Λ² − m² ln(1 + Λ²/m²)]/16π²`. At `Λ = 10`, `m = 1` this is `(100 − ln 101)/16π² = 0.60403181`, which the program confirms by quadrature. The `Λ²` is the quadratic divergence of `D = 2`; the logarithm, multiplied by `m²`, is a subleading divergence.

</details>

### 4.2.2 Dimensional Regularization

Dimensional regularization ('t Hooft and Veltman 1972; Bollini and Giambiagi 1972) modifies the dimension instead of the integrand. A logarithmic divergence in four dimensions is a convergent integral in three; written as a function of `d`, it can be continued to `d = 4`, where it has a pole.

#### Integrals in Non-Integer Dimensions

The radial form `S_d/(2π)ᵈ ∫₀^∞ dk k^{d−1} f(k)` makes sense for any real `d > 0`, integer or not, as long as the radial integral converges. Take the **master integral**

    I(d, n) = ∫ dᵈk/(2π)ᵈ 1/(k² + Δ)ⁿ.

With `t = k²/Δ` the radial integral is a Beta function, `∫₀^∞ dk k^{d−1}(k² + Δ)^{−n} = ½Δ^{d/2−n}Γ(d/2)Γ(n − d/2)/Γ(n)`. The `Γ(d/2)` cancels against the one in `S_d`, leaving

    I(d, n) = Γ(n − d/2) / ((4π)^{d/2} Γ(n)) · Δ^{d/2 − n}.

The derivation holds for `0 < d < 2n`, where the integral converges at both ends. The right side, however, is defined for every `d` except where `Γ(n − d/2)` has a pole, at `n − d/2 = 0, −1, −2, …`. Dimensional regularization *defines* the integral by this right side. Every one-loop integral of this chapter, after Feynman parameters ([Sub chapter 4.3](#43-feynman-parameters-and-the-bubble-at-nonzero-momentum)), reduces to it. The course function is `qfd.loop_integral_dimreg(dim, power, delta)`:

```python
def loop_integral_dimreg(dim, power, delta):
    dim = np.asarray(dim, dtype=float)
    return (special.gamma(power - dim / 2) / ((4 * np.pi) ** (dim / 2) * special.gamma(power))
            * np.asarray(delta, dtype=float) ** (dim / 2 - power))
```

Nobody draws a 3.5-dimensional momentum, but a radial integral treats `d` as a parameter in the measure `k^{d−1}dk`, like the exponent of a moment. The continuation is the move that extends the factorial to `Γ(x)`, or that gives `1 + 2 + 3 + …` its zeta-function value in the Casimir calculation of the quantum field theory book, §3.4.2.

**Example 4.12** (The master integral at non-integer dimension). The program compares the formula with radial quadrature at `Δ = 1.3`, and at `d = 3` with the elementary `1/(8π√Δ)`:

```text
--- Example 4.12: The master integral at non-integer dimension
  I(d, n) = int d^dk/(2 pi)^d (k^2 + Delta)^-n, Delta = 1.3
    d =   2, n = 2: Gamma formula 0.06121344   radial quadrature 0.06121344
    d =   3, n = 2: Gamma formula 0.03489703   radial quadrature 0.03489703
    d =   3, n = 3: Gamma formula 0.0067109673   radial quadrature 0.0067109673
    d = 3.5, n = 2: Gamma formula 0.040483493   radial quadrature 0.040483493
    d = 1.5, n = 1: Gamma formula 0.50873057   radial quadrature 0.50873057
    d = 3, n = 2 by hand: 1/(8 pi sqrt(Delta)) = 0.03489703
```

Formula and quadrature agree at `d = 3.5` as well as at `d = 3`: the formula is the integral itself, wherever the integral exists.

#### The Divergence Becomes a Pole

At `n = 2` the factor `Γ(2 − d/2)` has its first pole at `d = 4`, exactly where the cutoff integral diverged. Near the pole `Γ(x) ≈ 1/x` with `x = 2 − d/2 = (4 − d)/2`, so

    I(d, 2) ≈ (2/(4 − d)) · 1/(16π²) = 1/(8π²(4 − d)).

The residue `1/(8π²)` does not depend on `Δ`, because the ultraviolet does not know the mass. The pole is the cutoff's `ln Λ²` in another guise: the same divergence measured with a different ruler. The notebook plots `I(d, n)` for `n = 1, 2, 3`, smooth through the quadrature points for `d < 2n`, with poles at `d = 2n, 2n + 2, …`.

**Example 4.13** (The pole at d = 4). The program multiplies `I(d, 2)` at `Δ = 1` by `4 − d` as `d` approaches 4, and measures how fast it approaches the residue:

```text
--- Example 4.13: The pole at d = 4
  (4 - d) I(d, 2), Delta = 1 -> 1/(8 pi^2) = 0.01266515
    d = 3.9: 0.01399293   (value - residue)/(4 - d) = 0.013278
    d = 3.99: 0.01278974   (value - residue)/(4 - d) = 0.012460
    d = 3.999: 0.01267753   (value - residue)/(4 - d) = 0.012381
  slope (ln 4 pi - gamma_E)/(16 pi^2) = 0.012373
```

The product approaches `1/(8π²)` linearly in `4 − d`, and the slope tends to `(ln 4π − γ_E)/16π²`. Those two constants, `ln 4π` and `−γ_E`, will reappear in every dimensionally regularized integral, which is why the MS-bar scheme below subtracts them together with the pole.

#### d = 4 − 2ε and the Scale μ

Set `d = 4 − 2ε`. The action must stay dimensionless, and in `d` dimensions `[λ] = 4 − d = 2ε`, so the coupling acquires a dimension. To keep a dimensionless `λ`, write the coupling as `λμ^{2ε}` with an arbitrary mass scale `μ`, the **renormalization scale**. A bubble always comes with one extra power of the coupling, so the factor `μ^{2ε}` multiplies it. Expanding,

    Γ(ε) = 1/ε − γ_E + O(ε),
    (4π)^{−d/2} = (4π)^{−2}(1 + ε ln 4π + O(ε²)),
    μ^{2ε}Δ^{−ε} = 1 + ε ln(μ²/Δ) + O(ε²),

and keeping every term that survives multiplication by `1/ε`,

    μ^{2ε} I(4 − 2ε, 2) = (1/16π²) [1/ε − γ_E + ln 4π + ln(μ²/Δ)] + O(ε).

The structure is that of the cutoff result: a divergent piece, a constant, and a logarithm with coefficient `1/16π²`, with `μ` in place of `Λ`. The quantum field theory book, §11.2.2, wrote the same result with `d = 4 − ε` and a pole `2/ε`.

**Example 4.14** (The MS-bar finite part). The program evaluates the exact `μ^{2ε}I(4 − 2ε, 2)` at `μ² = 4`, `Δ = 1`, subtracts `(1/ε − γ_E + ln 4π)/16π²`, and compares the remainder with `ln(μ²/Δ)/16π²`:

```text
--- Example 4.14: The MS-bar finite part
  mu^2 = 4, Delta = 1:  ln(mu^2/Delta)/(16 pi^2) = 0.00877881
    eps = 1e-03: mu^(2 eps) I = 6.353766;  minus (1/eps - gamma_E + ln 4pi)/(16 pi^2) = 0.00881940
    eps = 1e-04: mu^(2 eps) I = 63.346895;  minus (1/eps - gamma_E + ln 4pi)/(16 pi^2) = 0.00878287
    eps = 1e-05: mu^(2 eps) I = 633.278550;  minus (1/eps - gamma_E + ln 4pi)/(16 pi^2) = 0.00877921
```

The full integral grows like `1/(16π²ε)`, while the remainder converges to 0.00877881 with an `O(ε)` error.

#### Exercises

**Exercise 4.12.** Derive `Γ(ε) = 1/ε − γ_E + O(ε)` from `Γ(1 + ε) = εΓ(ε)` and `Γ′(1) = −γ_E`, and hence the expansion of `μ^{2ε}I(4 − 2ε, 2)`.

<details><summary>Answer</summary>

`Γ(ε) = Γ(1 + ε)/ε = [1 − γ_Eε + O(ε²)]/ε`. Each of `(4π)^{ε}` and `(μ²/Δ)^{ε}` is `1 + ε ln(·) + O(ε²)`. The product with `(1/16π²)(1/ε − γ_E)` gives the pole, `−γ_E`, `ln 4π` and `ln(μ²/Δ)`; the `O(ε²)` terms times `1/ε` vanish in the limit.

</details>

**Exercise 4.13.** Evaluate the tadpole `I(d, 1)` near `d = 4 − 2ε`. Show that `I(4 − 2ε, 1) = −(m²/16π²)[1/ε − γ_E + ln 4π + 1 − ln(m²/μ²)] + O(ε)` (with the factor `μ^{2ε}` included), and check at `ε = 10⁻⁴`, `m = μ = 1`.

<details><summary>Answer</summary>

`I(d, 1) = Γ(1 − d/2)m^{d−2}/(4π)^{d/2} = Γ(−1 + ε)m^{2−2ε}/(4π)^{2−ε}`. From `Γ(−1 + ε) = Γ(ε)/(−1 + ε) = −(1/ε − γ_E)(1 + ε) + O(ε) = −(1/ε − γ_E + 1) + O(ε)`, and the other factors give `ln 4π` and `−ln(m²/μ²)`. The program finds `−63.344449` for the exact value and `−63.344445` for the expansion; the difference is `O(ε)`. The pole is multiplied by `m²`: there is no `Λ²` anywhere ([§4.4.2](#442-cutoff-against-dimensional-regularization)).

</details>

**Exercise 4.14.** From [Chapter 5](05-phi4-renormalization.md) on the book writes `d = 4 − ε′`. Rewrite the bubble's expansion in that convention.

<details><summary>Answer</summary>

`ε = ε′/2`, so `1/ε = 2/ε′` and `μ^{2ε} = μ^{ε′}`: `μ^{ε′}I = (1/16π²)[2/ε′ − γ_E + ln 4π + ln(μ²/Δ)] + O(ε′)`. The finite part is unchanged; only the label of the pole changes. Mixing the two conventions is a classic source of factors of 2.

</details>

### 4.2.3 Schemes: MS, MS-bar and the Cutoff Compared

A regulated integral is a divergent piece plus a finite one, split in no unique way. A convention for the split is a **renormalization scheme**.

#### Minimal Subtraction and MS-bar

**Minimal subtraction (MS)** removes the pole `1/ε` and nothing else. **MS-bar** removes `1/ε − γ_E + ln 4π`, the combination that always comes with the pole, leaving for the bubble

    B̄(0) = (1/16π²) ln(μ²/m²)        (MS-bar).

MS at scale `μ` subtracts less, leaving `(1/16π²)[ln 4π − γ_E + ln(μ²/m²)] = (1/16π²) ln(μ̄²/m²)` with `μ̄² = 4πe^{−γ_E}μ²`. So MS at `μ` is MS-bar at `μ̄ = 2.656μ`: the two schemes are one ruler with different units for `μ`. Counterterms are the recalibration of the instrument, and [§5.3](05-phi4-renormalization.md#53-renormalization-conditions-and-schemes) shows how a measured coupling fixes it.

**Example 4.15** (MS against MS-bar). The program computes the bubble at `p = 0`, `m = 1` in MS at `μ = 1` (the exact `d`-dimensional integral at `ε = 10⁻⁶` minus the pole) and in MS-bar at `μ̄` with the course's `qfd.bubble_msbar(p2, mass2, mu2)`:

```text
--- Example 4.15: MS against MS-bar
  ln 4pi - gamma_E = 1.95380858;  4 pi e^(-gamma_E) = 7.055508;  sqrt = 2.656221
  bubble at p = 0, m = 1:  MS at mu = 1: 0.012373;  MS-bar at mu = 2.6562: 0.012373
```

The two agree. The MS value, `(ln 4π − γ_E)/16π² = 0.012373`, is the slope of Example 4.13: both are the finite part beside the pole.

#### One Constant Apart

Compare the cutoff bubble with MS-bar at `μ = Λ`:

    cutoff:   (1/16π²) [ln(Λ²/m²) − 1],
    MS-bar:   (1/16π²) ln(μ²/m²).

They differ by the constant `−1/16π²`, as Celsius and Kelvin thermometers differ by 273.15 on every reading and agree on every temperature difference. The regulators disagree about constants, which counterterms absorb, and agree on the coefficient `1/16π²` of `ln(scale²)`. That coefficient is the physical content of the divergence: the rate at which the bubble changes with the scale, which becomes the `β` function of [§5.4.1](05-phi4-renormalization.md#541-the-β-function-from-the-bare-coupling). Equivalently, `ln Λ² − 1` plays the role of `ln μ²`.

**Example 4.16** (Cutoff and MS-bar, one constant apart). The program tabulates both bubbles with `μ = Λ` and their difference:

```text
--- Example 4.16: Cutoff and MS-bar, one constant apart
  Lambda = mu =     10: cutoff 0.02295572   MS-bar 0.02916258   difference -0.00620686
  Lambda = mu =    100: cutoff 0.05199385   MS-bar 0.05832516   difference -0.00633131
  Lambda = mu =   1000: cutoff 0.08115518   MS-bar 0.08748774   difference -0.00633256
  -1/(16 pi^2) = -0.00633257
```

Both grow without bound; their difference settles to `−1/16π²`, up to `m²/Λ²`. The notebook plots the three curves: two parallel lines and a flat one.

#### A Difference That No Regulator Changes

If the regulators differ only by constants, any *difference* of two bubbles is regulator independent. For two masses at zero momentum the divergent piece, from large `k` where masses do not matter, cancels:

    I(m₁) − I(m₂) → (1/16π²) ln(m₂²/m₁²).

In MS-bar this holds exactly for every `μ`; with a cutoff, up to `m²/Λ²`.

**Example 4.17** (A difference that no regulator changes). The program computes the difference for `m₁ = 1` and `m₂ = 2` in both regulators:

```text
--- Example 4.17: A difference that no regulator changes
  I(m = 1) - I(m = 2) at p = 0:  ln(4)/(16 pi^2) = 0.00877881
    cutoff, Lambda =     10: 0.00841259
    cutoff, Lambda =    100: 0.00877501
    cutoff, Lambda =   1000: 0.00877877
    MS-bar, any mu:          0.00877881
```

This is the prototype of a prediction. A coupling measured at one momentum predicts the coupling at another, and the divergence cancels between them in just this way. The divergent integrals were never observable; their differences always were.

#### Exercises

**Exercise 4.15.** Which `μ` makes the MS-bar bubble at `p = 0` equal to the cutoff bubble, for `Λ ≫ m`? Check at `Λ = 1000m`.

<details><summary>Answer</summary>

`ln(μ²/m²) = ln(Λ²/m²) − 1`, so `μ = Λ/√e`. At `Λ = 1000` the program finds 0.08115517 at `μ = 606.531`, against 0.08115518 for the cutoff, the difference being `O(m²/Λ²)`.

</details>

**Exercise 4.16.** A student says: "The cutoff gives `−1` and MS-bar gives 0, so one of them must be wrong." Answer the student.

<details><summary>Answer</summary>

Neither number is measurable. `λ` is fixed by measuring `Γ⁽⁴⁾ = λ − (λ²/2)(B(s) + B(t) + B(u))` at some momentum; shifting `B` by a constant `c` shifts the inferred `λ` by `(3/2)cλ²` and leaves `Γ⁽⁴⁾` at every other momentum unchanged at this order. The constant is a calibration, like the zero of a potential energy.

</details>

**Exercise 4.17.** Evaluate the cutoff difference `I(m = 1) − I(m = 2)` at `Λ = 10` from the closed form, and explain why it falls short of `ln 4/16π²`.

<details><summary>Answer</summary>

`16π²[I(1) − I(2)] = ln 101 − 100/101 − ln 26 + 25/26`, which after division by `16π²` is 0.00841259. At `Λ = 10` the heavier particle's mass `m₂ = 2` is not small compared with `Λ`, so the `m²/Λ²` corrections, here about 4%, have not died away. The cutoff answer approaches the universal one only when `Λ` is far above every mass.

</details>

## 4.3 Feynman Parameters and the Bubble at Nonzero Momentum

The bubble at nonzero momentum has two denominators, `k² + m²` and `(k + p)² + m²`. Feynman parameters (Feynman 1949) merge them into one, and a shift of the loop momentum puts the result in master form.

### 4.3.1 Combining Denominators

#### Feynman's Identity for Two Denominators

For positive `A` and `B`,

    1/(AB) = ∫₀¹ dx 1/[xA + (1 − x)B]².

The proof is one line. The integrand is `1/[B + x(A − B)]²`, whose antiderivative is `−1/((A − B)[B + x(A − B)])`; between 0 and 1 this gives `(1/(A − B))(1/B − 1/A) = 1/(AB)`. The merged denominator is a weighted average of the two, with weight `x`: a product of two propagators becomes an average, over all ways of sharing the weight, of one squared propagator. The course's `qfd.feynman_parameter_integral(a, b)` evaluates the right side by quadrature.

**Example 4.18** (Feynman's identity for two denominators). The program checks the identity for four pairs, one of them a hundredfold apart:

```text
--- Example 4.18: Feynman's identity for two denominators
  A =     2, B =     5: int_0^1 dx [xA + (1-x)B]^-2 = 0.100000000000;  1/(AB) = 0.100000000000
  A =     1, B =     1: int_0^1 dx [xA + (1-x)B]^-2 = 1.000000000000;  1/(AB) = 1.000000000000
  A =   0.3, B =     7: int_0^1 dx [xA + (1-x)B]^-2 = 0.476190476190;  1/(AB) = 0.476190476190
  A =     1, B =   100: int_0^1 dx [xA + (1-x)B]^-2 = 0.010000000000;  1/(AB) = 0.010000000000
```

The identity also holds for complex pairs, as long as the merged denominator never vanishes on `[0, 1]`, which the Minkowski `iε` guarantees.

#### Many Denominators and Powers

The general identity for `n` factors is

    1/(A₁A₂⋯A_n) = (n − 1)! ∫₀¹ dx₁⋯dx_n δ(1 − Σx_i) / (Σ x_iA_i)ⁿ,

provable by induction from the two-factor case. Differentiating with respect to one of the `A_i` raises its power: from the two-factor identity, `−∂/∂A` gives `1/(A²B) = ∫₀¹ dx 2x/[xA + (1 − x)B]³`. The triangle diagrams of three-point functions need three factors, the vertex correction of the quantum field theory book, §11.4.1, among them.

**Example 4.19** (Three denominators and a squared one). For `n = 3` the delta function leaves a triangle `x + y ≤ 1`. The program integrates over it, and checks the squared-denominator form:

```text
--- Example 4.19: Three denominators and a squared one
  A = 1.5, B = 4.0, C = 0.7
  2 int dx dy [xA + yB + (1-x-y)C]^-3 = 0.2380952381;  1/(ABC) = 0.2380952381
  int_0^1 dx 2x [xA + (1-x)B]^-3     = 0.1111111111;  1/(A^2 B) = 0.1111111111
```

#### Exercises

**Exercise 4.18.** Prove the three-factor identity from the two-factor one and the squared-denominator form.

<details><summary>Answer</summary>

Write `1/(ABC) = (1/(AB))·(1/C)`, merge the first pair into `1/D²` with `D = xA + (1 − x)B`, then merge `1/D²` with `1/C` using `1/(D²C) = ∫₀¹dz 2z/[zD + (1 − z)C]³`. The new variables `x₁ = zx`, `x₂ = z(1 − x)`, `x₃ = 1 − z` sum to 1, and the Jacobian `dz dx = dx₁dx₂/z` cancels the `z` in the numerator, leaving `2∫dx₁dx₂/[x₁A + x₂B + x₃C]³` over the triangle.

</details>

**Exercise 4.19.** Evaluate `∫₀¹ dx 2x/[xA + (1 − x)B]³` for `A = 3`, `B = 1` and compare with `1/(A²B)`.

<details><summary>Answer</summary>

With `D = 1 + 2x` the integral is `∫₀¹ 2x dx/(1 + 2x)³ = 1/9`, as `1/(A²B)` says. The program's quadrature gives 0.1111111111.

</details>

### 4.3.2 Shifting the Loop Momentum

#### Completing the Square

For the bubble, `A = k² + m²` and `B = (k + p)² + m²`. The merged denominator is

    xA + (1 − x)B = k² + 2(1 − x)k·p + (1 − x)p² + m²
                  = (k + (1 − x)p)² + m² + x(1 − x)p².

Shift the integration variable, `ℓ = k + (1 − x)p`. Then

    B(p²) = ∫₀¹ dx ∫ dᵈℓ/(2π)ᵈ 1/(ℓ² + Δ)²,     Δ = m² + x(1 − x)p²,

and the inner integral is the master integral `I(d, 2)`. The external momentum survives only in the effective mass `Δ`, equal to `m²` at `x = 0, 1` and largest at `x = ½`. In three dimensions the bubble converges, so every step can be checked against a calculation with no parameters and no shift; doing the angular integral directly gives `B₃(p) = arctan(p/2m)/(4πp)`.

**Example 4.20** (The three-dimensional bubble at nonzero momentum). The program computes `B₃(p)` with Feynman parameters and `qfd.loop_integral_dimreg(3, 2, Δ)`; directly, with the angle done by hand and no shift; and from the closed form:

```text
--- Example 4.20: The three-dimensional bubble at nonzero momentum
  B_3(p) = int d^3k/(2 pi)^3 1/((k^2 + 1)((k + p)^2 + 1))
      p    Feynman parameters   direct (no shift)   arctan(p/2)/(4 pi p)
     0.5      0.0389895652       0.0389895652       0.0389895652
     2.0      0.0312500000       0.0312500000       0.0312500000
    10.0      0.0109291760       0.0109291760       0.0109291760
```

All three agree to ten digits. At `p = 2m` the result is exactly `1/32` (`arctan 1 = π/4`).

#### Surface Terms

The shift is innocent for a convergent integral and in dimensional regularization, which is translation invariant by construction. With a cutoff, a ball centred on the origin is not a ball centred on `(1 − x)p`, and if the integrand falls slowly enough the sliver between the two balls contributes a finite amount however large `Λ` is. Gauss's theorem makes this precise. For a vector integrand `f_ν(k)`, shifting by `a` changes the integral by `a_μ ∮ dS_μ f_ν` over the sphere at infinity, to first order in `a`. For a logarithmically divergent integrand, `f ~ k⁻⁴`, the sphere's area `k³` loses to the integrand and the surface term vanishes like `1/Λ²`. For a linearly divergent one, `f_ν = k_ν/(k² + m²)² ~ k⁻³`, it does not: with `⟨n_μn_ν⟩ = δ_μν/4` over the sphere (Example 4.25), it equals `a_ν(2π²/4)/(2π)⁴ = a_ν/(32π²)`. The same surface term, in the fermion triangle, is the origin of the chiral anomaly of Chapter 11.

**Example 4.21** (A shift that leaves a surface term). The program integrates over the ball `|k| < Λ`, in hyperspherical coordinates, the shifted `g_ν(k + a)` with `g_ν = k_ν/(k² + 1)²` (`D = 1`; unshifted it integrates to zero) and the shifted bubble integrand `h = 1/(k² + 1)²` (`D = 0`):

```text
--- Example 4.21: A shift that leaves a surface term
  shift a = 1, m = 1;  a/(32 pi^2) = 0.00316629
   Lambda   linear (D = 1): int g(k + a)   log (D = 0): int h(k + a) - int h(k)
       10         0.00310328                    -6.176e-05
      100         0.00316565                    -6.331e-07
     1000         0.00316628                    -6.333e-09
```

The shifted linear integral goes to `a/(32π²)`, not zero. The logarithmic one is shift independent in the limit, its change falling a hundredfold per decade. Shifts are safe for the bubble with any regulator, and unsafe for integrals with `D ≥ 1` unless the regulator respects translations.

#### Exercises

**Exercise 4.20.** Find the large-`p` limit of `B₃(p)` and check it at `p = 1000m`. Why is a three-dimensional bubble suppressed at large momentum while the four-dimensional one grows like `ln p²`?

<details><summary>Answer</summary>

`arctan(p/2m) → π/2`, so `B₃ → 1/(8p)`; the program finds `1.248408 × 10⁻⁴` against `1.25 × 10⁻⁴`. In `d = 3` the coupling has dimension 1, so the dimensionless effect `λB₃ ~ λ/p` dies away at high momentum: super-renormalizability seen in a single integral. In `d = 4`, `D = 0` and only the logarithm is left.

</details>

**Exercise 4.21.** Derive the surface term `a_ν/(32π²)` using Gauss's theorem and `⟨n_μn_ν⟩ = δ_μν/4`.

<details><summary>Answer</summary>

`∫_{|k|<Λ}[f_ν(k + a) − f_ν(k)] ≈ a_μ ∫ ∂_μf_ν = a_μ ∮ dS_μ f_ν = a_μ Λ³ ∫dΩ n_μ (Λn_ν/Λ⁴) = a_μ S_4⟨n_μn_ν⟩ = a_ν 2π²/4`. Dividing by `(2π)⁴ = 16π⁴` gives `a_ν/(32π²) = 0.00316629 a_ν`. Higher orders in `a` bring more derivatives of `f` and vanish as `Λ → ∞`.

</details>

### 4.3.3 The Bubble at Nonzero Momentum

#### The MS-bar Bubble

Combine the shift with the `ε` expansion of [§4.2.2](#422-dimensional-regularization). Each value of `x` gives the bubble at zero momentum with `m²` replaced by `Δ`, so in MS-bar

    B̄(p²) = (1/16π²) ∫₀¹ dx ln(μ²/(m² + x(1 − x)p²)).

This is the course's `qfd.bubble_msbar`, a one-dimensional quadrature (`qfd.phi4_bubble_msbar` of [§5.2.2](05-phi4-renormalization.md#522-feynman-parameters-and-the-closed-form) is the same integral in terms of `m` and `μ`):

```python
def bubble_msbar(p2, mass2, mu2):
    f = lambda x: np.log(mu2 / (mass2 + x * (1 - x) * p2))
    return float(integrate.quad(f, 0.0, 1.0, epsabs=1e-14, epsrel=1e-13)[0] / (16 * np.pi**2))
```

The integral is elementary. Integrating `ln(1 + x(1 − x)p²/m²)` by parts and using the roots of `x(1 − x) = −m²/p²`, at `x = (1 ± β)/2` with `β = √(1 + 4m²/p²)`, gives

    16π² B̄(p²) = ln(μ²/m²) + 2 − β ln((β + 1)/(β − 1)).

**Example 4.22** (The MS-bar bubble at p² = m²). At `p² = m² = μ²`, `β = √5`:

```text
--- Example 4.22: The MS-bar bubble at p^2 = m^2
  16 pi^2 B(p^2 = m^2 = mu^2): Feynman-parameter quadrature -0.15204470
  closed form 2 - sqrt(5) ln((sqrt(5) + 1)/(sqrt(5) - 1)) = -0.15204470
```

#### Small and Large Momentum

The two limits carry the physics. For `p ≪ m`, expand `ln(1 + y) = y − y²/2` with `y = x(1 − x)p²/m²` and use `∫x(1 − x)dx = 1/6`, `∫x²(1 − x)²dx = 1/30`:

    16π² B̄ ≈ ln(μ²/m²) − p²/(6m²) + p⁴/(60m⁴).

The bubble depends on `p` only through powers of `p²/m²`: a heavy particle in the loop acts like a local interaction, the **decoupling** of heavy particles. For `p ≫ m`, the mass is negligible except near the ends, and with `∫₀¹ ln(x(1 − x))dx = −2`,

    16π² B̄ ≈ ln(μ²/p²) + 2.

The divergence `ln Λ²` has become `ln(μ²/p²)`: the momentum replaces the mass, and choosing `μ ≈ p` keeps the logarithm small. That choice, made systematically, is the renormalization group of [§6.2](06-renormalization-group.md#62-running-couplings-and-rg-improvement): the running coupling is a zoom lens, refocused on the scale of each measurement.

**Example 4.23** (Small and large momentum). The program compares quadrature, closed form and the appropriate limit at `μ = m`:

```text
--- Example 4.23: Small and large momentum
  16 pi^2 B(p^2), mu = m = 1
     p^2    quadrature     closed form    approximation
     0.01  -0.00166500   -0.00166500   -0.00166500  (-p^2/6 + p^4/60)
      0.1  -0.01650234   -0.01650234   -0.01650000  (-p^2/6 + p^4/60)
        1  -0.15204470   -0.15204470   -0.15000000  (-p^2/6 + p^4/60)
      100  -2.71646729   -2.71646729   -2.60517019  (2 - ln p^2)
    10000  -7.21238227   -7.21238227   -7.21034037  (2 - ln p^2)
    1e+06  -11.81554019   -11.81554019   -11.81551056  (2 - ln p^2)
```

Quadrature and closed form agree everywhere. The series works up to `p ~ m`; the logarithm takes over from `p ~ 10m` and is good to `3 × 10⁻⁵` at `p² = 10⁶m²`, the leftover being `(m²/p²) ln(p²/m²)`.

#### The Vacuum-Polarization Weight

The photon self-energy of QED is the same Feynman-parameter integral with an extra weight `x(1 − x)` from the fermion trace. After the subtraction at zero momentum it depends on

    V(Q²) = ∫₀¹ dx x(1 − x) ln(1 + x(1 − x)Q²/m²),

with limits `Q²/(30m²)` for small `Q` and `(1/6)ln(Q²/m²) − 5/18` for large `Q`, using `∫x(1 − x)ln(x(1 − x))dx = −5/18`. Multiplied by the factor `2α/π` from the trace and the charges, these give the Uehling term and the leading logarithm `(α/3π)[ln(Q²/m²) − 5/3]` of the running `α` in the quantum field theory book, §11.3.2.

**Example 4.24** (The vacuum-polarization weight). The program evaluates `V(Q²)` by quadrature and its limits:

```text
--- Example 4.24: The vacuum-polarization weight
  V(Q^2) = int_0^1 dx x(1-x) ln(1 + x(1-x) Q^2/m^2)
     Q^2/m^2    V(Q^2)       approximation
        0.01   0.00033298   0.00033333  (Q^2/(30 m^2))
         100   0.49924521   0.48975059  (ln(Q^2/m^2)/6 - 5/18)
       10000   1.25737885   1.25727895  (ln(Q^2/m^2)/6 - 5/18)
       1e+06   2.02480832   2.02480732  (ln(Q^2/m^2)/6 - 5/18)
  int_0^1 x(1-x) ln(x(1-x)) dx = -0.2777777778 = -5/18
```

The scalar and photon bubbles share their structure; only the weight, 1 or `x(1 − x)`, and so the constant beside the logarithm, differs.

#### Exercises

**Exercise 4.22.** Evaluate `16π²B̄` at `p² = 4m²`, `μ = m`.

<details><summary>Answer</summary>

`β = √(1 + 1) = √2`, so `16π²B̄ = 2 − √2 ln((√2 + 1)/(√2 − 1)) = −0.49290096`, which `qfd.bubble_msbar(4, 1, 1)` reproduces.

</details>

**Exercise 4.23.** Show that `∫₀¹ ln(x(1 − x))dx = −2`, and derive the large-`p` limit.

<details><summary>Answer</summary>

`∫₀¹ ln x dx = −1`, and by symmetry `∫₀¹ ln(1 − x)dx = −1`. For `p ≫ m`, `ln(m² + x(1 − x)p²) ≈ ln p² + ln(x(1 − x))` except in regions of width `m²/p²` near the ends, which contribute `O((m²/p²) ln(p²/m²))`. So `16π²B̄ ≈ ln(μ²/p²) + 2`. The program's quadrature of `ln(x(1 − x))` gives −2.0000000000.

</details>

**Exercise 4.24.** At what `p²` does `16π²B̄` reach −1 when `μ = m`? Use the closed form or `qfd.bubble_msbar` with a root finder.

<details><summary>Answer</summary>

At `p² = 11.216337m²`. The large-`p` formula would put it at `p² = e³m² = 20.1m²`, far off, because at `p ~ 3m` the mass still matters.

</details>

## 4.4 Where a Cutoff Fails: Gauge Invariance

For gauge theories the two regulators differ in kind: a cutoff gives the photon a mass that no gauge-invariant counterterm can remove, and dimensional regularization does not.

### 4.4.1 The Ward Identity and the Photon-Mass Integral

#### A Massless Photon Needs Π_μν(0) = 0

The photon self-energy `Π_μν(q)` obeys the Ward identity `q_μΠ_μν(q) = 0`, because the photon couples to a conserved current. With only `δ_μν` and `q_μq_ν` available, this forces

    Π_μν(q) = (q²δ_μν − q_μq_ν) Π(q²),

and `Π_μν(0) = 0`. A nonzero `Π_μν(0) = M²δ_μν` would be a photon mass: it moves the propagator's pole to `q² = −M²` (Euclidean) and turns Coulomb's law into a short-range Yukawa law (the quantum field theory book, §11.3.1).

At `q = 0` the loop's numerator, after the trace, contains `k_μk_ν`. Integrated over a rotation-invariant region, `k_μk_ν` can only become a multiple of `δ_μν`, and taking the trace fixes the multiple:

    k_μk_ν → δ_μν k²/d.

This is **symmetric integration**, valid in any dimension, integer or not, because it rests only on the angular average `⟨n_μn_ν⟩ = δ_μν/d`.

**Example 4.25** (Symmetric integration). The program computes `⟨n₁²⟩` from the polar-angle integral `∫cos²χ sin^{d−2}χ dχ / ∫sin^{d−2}χ dχ`, which is valid for any real `d > 1`:

```text
--- Example 4.25: Symmetric integration
  d =   3: <n_1^2> = 0.3333333333 = 1/d = 0.3333333333;  |<n_1>| < 1e-14
  d =   4: <n_1^2> = 0.2500000000 = 1/d = 0.2500000000;  |<n_1>| < 1e-14
  d = 3.5: <n_1^2> = 0.2857142857 = 1/d = 0.2857142857;  |<n_1>| < 1e-14
```

#### The Photon-Mass Combination P

With symmetric integration, the `q = 0` vacuum polarization is `e²δ_μν` times a constant multiple of

    P = ∫ dᵈk/(2π)ᵈ [ (2/d) k²/(k² + m²)² − 1/(k² + m²) ].

The first term comes from `2k_μk_ν` in the trace, the second from `δ_μν(k² + m²)`. Gauge invariance requires `P = 0`, although each term alone has `D = 2`: two quadratically divergent quantities must cancel exactly. Below two dimensions both converge with no regulator, so there the claim can be tested as an ordinary integral. The course function `qfd.vacuum_polarization_zero(dim, mass, cutoff)` evaluates `P` by radial quadrature, the first term with `numerator=1` in `loop_integral_radial`.

**Example 4.26** (P below two dimensions). The program evaluates the two terms and `P` at `d = 0.8`, `1.2` and `1.5`, and the radius at which the integrand `[(2/d − 1)k² − 1]/(k² + 1)²` changes sign:

```text
--- Example 4.26: P below two dimensions
  P = (2/d) int k^2/(k^2+1)^2 - int 1/(k^2+1), m = 1, no regulator
    d = 0.8: first term 0.54108665   second term 0.54108665   |P| < 1e-12   integrand changes sign at k = 0.8165
    d = 1.2: first term 0.48581046   second term 0.48581046   |P| < 1e-12   integrand changes sign at k = 1.2247
    d = 1.5: first term 0.54321741   second term 0.54321741   |P| < 1e-12   integrand changes sign at k = 1.7321
```

Two terms of about 0.5 cancel to twelve digits; the negative region inside the sign-change radius cancels the positive one outside. Nothing was regulated: gauge invariance holds for the honest integral.

#### Exercises

**Exercise 4.25.** Prove `⟨n_μn_ν⟩ = δ_μν/d` from rotation invariance and the trace. Then show `⟨n₁⁴⟩ = 3/(d(d + 2))` and check it at `d = 3` and 4.

<details><summary>Answer</summary>

`⟨n_μn_ν⟩` must be an invariant tensor, so `cδ_μν`; the trace gives `⟨n²⟩ = 1 = cd`. Similarly `⟨n_μn_νn_ρn_σ⟩ = c′(δ_μνδ_ρσ + δ_μρδ_νσ + δ_μσδ_νρ)`, and contracting twice gives `1 = c′d(d + 2)`, so `⟨n₁⁴⟩ = 3c′ = 3/(d(d + 2))`: 1/5 at `d = 3` and 1/8 at `d = 4`. The program's angle quadrature gives 0.2000000000 and 0.1250000000.

</details>

**Exercise 4.26.** Show that the integrand of `P` changes sign at `k² = d/(2 − d)` (with `m = 1`), and evaluate the radius at `d = 1.2`.

<details><summary>Answer</summary>

Over a common denominator the integrand is `[(2/d)k² − (k² + 1)]/(k² + 1)² = [(2/d − 1)k² − 1]/(k² + 1)²`, which vanishes at `k² = 1/(2/d − 1) = d/(2 − d)`. At `d = 1.2`, `k = √1.5 = 1.2247`.

</details>

### 4.4.2 Cutoff Against Dimensional Regularization

#### A Cutoff Gives the Photon a Mass

In four dimensions with a hard cutoff, the radial substitution `u = k²` gives

    P_Λ = (1/16π²) ∫₀^{Λ²} du [u²/(2(u + m²)²) − u/(u + m²)]
        = −(1/32π²) ∫₀^{Λ²} du [1 − m⁴/(u + m²)²]
        = −Λ⁴ / (32π²(Λ² + m²)) ≈ −Λ²/(32π²).

The photon acquires a mass squared of order `e²Λ²`. The culprit is translation invariance: the Ward identity is proved with shifts of the loop momentum, and Example 4.21 showed that a cutoff spoils shifts of integrals with `D ≥ 1`; here `D = 2`. A cutoff theory could restore the identity only with a photon-mass counterterm tuned by hand at each order, one the symmetry forbids.

**Example 4.27** (A cutoff gives the photon a mass). The program evaluates `P_Λ` by quadrature with `qfd.vacuum_polarization_zero(4, 1, cutoff=Λ)`:

```text
--- Example 4.27: A cutoff gives the photon a mass
  d = 4, m = 1:  -1/(32 pi^2) = -0.00316629
    Lambda =     10: P = -0.31349376   -Lambda^4/(32 pi^2 (Lambda^2 + m^2)) = -0.31349376   P/Lambda^2 = -0.00313494
    Lambda =    100: P = -31.65970392   -Lambda^4/(32 pi^2 (Lambda^2 + m^2)) = -31.65970392   P/Lambda^2 = -0.00316597
    Lambda =   1000: P = -3166.28382254   -Lambda^4/(32 pi^2 (Lambda^2 + m^2)) = -3166.28382254   P/Lambda^2 = -0.00316628
```

`P/Λ²` tends to `−1/(32π²)`, the number the quantum field theory book, §11.2.2, found as `J = −P`.

#### Dimensional Regularization Gives Zero

In dimensional regularization, split the first term with `k²/(k² + m²)² = 1/(k² + m²) − m²/(k² + m²)²`:

    P = ((2 − d)/d) I(d, 1) − (2/d) m² I(d, 2).

The master formula and `Γ(2 − d/2) = (1 − d/2)Γ(1 − d/2)` give `m²I(d, 2) = (1 − d/2)I(d, 1)`, so the second term equals `(2/d)(1 − d/2)I(d, 1) = ((2 − d)/d)I(d, 1)`, the first. Hence `P = 0` identically in `d`: it vanishes below two dimensions as an ordinary integral (Example 4.26), and an analytic function that vanishes on an interval vanishes wherever it is defined. The photon stays massless. Dimensional regularization keeps gauge invariance because it keeps translation invariance.

**Example 4.28** (Zero in dimensional regularization). The program evaluates the two terms near `d = 4`:

```text
--- Example 4.28: Zero in dimensional regularization
  P = ((2-d)/d) I(d,1) - (2/d) m^2 I(d,2), m = 1
    d = 3.7: terms 0.03112429 and 0.03112429   |P| < 1e-12 x term   (4 - d) x term = 0.009337
    d = 3.99: terms 0.64108987 and 0.64108987   |P| < 1e-12 x term   (4 - d) x term = 0.006411
    d = 3.999: terms 6.34034971 and 6.34034971   |P| < 1e-12 x term   (4 - d) x term = 0.006340
  1/(16 pi^2) = 0.006333
```

Each term blows up like `m²/(16π²(4 − d))`, and they cancel exactly at every `d`.

#### Power Divergences and the Choice of Regulator

Where did the cutoff's `Λ²` go? A pure power `∫dᵈk (k²)^{−a}` has no scale to carry its dimension, so in dimensional regularization it vanishes, and only logarithmic divergences survive, multiplied by powers of the masses. The tadpole's pole is proportional to `m²` (Exercise 4.13); the cutoff tadpole is `Λ²` plus terms in `m²`.

**Example 4.29** (No quadratic divergence in dimensional regularization). The program compares the residue of the tadpole pole with the cutoff tadpole for three masses:

```text
--- Example 4.29: No quadratic divergence in dimensional regularization
  tadpole I(d, 1) = int d^dk/(2 pi)^d 1/(k^2 + m^2)
    m = 1: dim reg (4 - d) I at d = 3.999: -0.012684  (-m^2/(8 pi^2) = -0.012665);  cutoff 16pi^2 I - Lambda^2 at Lambda = 100: -9.2104
    m = 2: dim reg (4 - d) I at d = 3.999: -0.050700  (-m^2/(8 pi^2) = -0.050661);  cutoff 16pi^2 I - Lambda^2 at Lambda = 100: -31.2978
    m = 3: dim reg (4 - d) I at d = 3.999: -0.114029  (-m^2/(8 pi^2) = -0.113986);  cutoff 16pi^2 I - Lambda^2 at Lambda = 100: -63.1261
```

The dimensional residue scales as `m²` and vanishes for a massless particle; the cutoff's leading `Λ²/16π²` knows nothing about the mass. With a genuine cutoff this `Λ²` is real physics: it makes a light scalar, such as the Higgs boson, sensitive to any heavy scale above it.

The comparison, in one table:

| | Hard cutoff `Λ` | Dimensional regularization | Lattice |
|---|---|---|---|
| divergence appears as | `ln Λ²`, `Λ²` | a pole `1/ε` | `ln a`, `1/a²` |
| coefficient of the log | `1/16π²` | `1/16π²` | `1/16π²` |
| power divergences | present | absent | present |
| shift invariance | broken | kept | discrete shifts kept |
| gauge invariance | broken | kept | kept exactly |

Dimensional regularization is the default for perturbative gauge theories, as in the MS-bar running of `α_s` in [§10.1](10-asymptotic-freedom.md#101-the-qcd-β-function). Lattice gauge theory keeps gauge invariance exactly another way, with the gauge field on the links between sites (Chapter 12), at the cost of power divergences.

#### Exercises

**Exercise 4.27.** Expand `P_Λ` for `Λ ≫ m` to show `P_Λ = −Λ²/(32π²) + m²/(32π²) + O(m⁴/Λ²)`, and check the constant at `Λ = 100m`.

<details><summary>Answer</summary>

`−Λ⁴/(Λ² + m²) = −Λ² + m² − m⁴/(Λ² + m²)`. At `Λ = 100` the program gives `P + Λ²/32π² = 0.00316597`, against `m²/32π² = 0.00316629`; the difference is the `m⁴/Λ²` term.

</details>

**Exercise 4.28.** Pauli–Villars regularization subtracts copies of the loop with heavy masses `M_i` and coefficients `c_i`, with `c₀ = 1` for the physical mass. Show that one copy (`c₁ = −1`) leaves `P → (m² − M²)/32π²` as `Λ → ∞`, and that two copies with `Σc_i = 0` and `Σc_iM_i² = 0` make `P → 0`. Check with `M₁ = 10`, `M₂ = 20`.

<details><summary>Answer</summary>

By Exercise 4.27, `Σc_iP_Λ(M_i) = [−Λ²Σc_i + Σc_iM_i²]/32π² + O(1/Λ²)`. One copy leaves `(m² − M²)/32π² = −0.313462` for `M = 10`. Two copies with `c₁ = −1.33`, `c₂ = 0.33` meet both conditions, and the sum falls from `−1.25 × 10⁻⁴` at `Λ = 10³` to `−1.25 × 10⁻⁶` at `Λ = 10⁴`.

</details>

**Exercise 4.29.** In dimensional regularization `∫dᵈk/(2π)ᵈ k⁻⁴ = 0`. Split the integral at `|k| = μ` and show that it is the sum of an ultraviolet pole and an infrared pole that cancel.

<details><summary>Answer</summary>

The integral is `(S_d/(2π)ᵈ)∫k^{d−5}dk`. Above `μ` it converges for `d < 4` and equals `(S_d/(2π)ᵈ)μ^{d−4}/(4 − d)`; below `μ` it converges for `d > 4` and equals the same with `d − 4` in the denominator. Continued to all `d`, they cancel. Each pole has residue `S_4/(2π)⁴ = 1/(8π²) = 0.01266515`, the ultraviolet residue of Example 4.13.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- G. 't Hooft and M. Veltman, *Regularization and renormalization of gauge fields*, Nuclear Physics B, 1972.
- C. G. Bollini and J. J. Giambiagi, *Dimensional renormalization: the number of dimensions as a regularizing parameter*, Il Nuovo Cimento B, 1972.
- S. Weinberg, *High-energy behavior in quantum field theory*, Physical Review, 1960.
- R. P. Feynman, *Space-time approach to quantum electrodynamics*, Physical Review, 1949.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, Oxford University Press, 2002.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- J. C. Collins, *Renormalization*, Cambridge University Press, 1984.
