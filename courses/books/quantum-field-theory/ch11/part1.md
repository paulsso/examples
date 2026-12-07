# Chapter 11 — Radiative Corrections: Loops, Regularization and Running α

Every amplitude of [Chapter 9](09-qed-tree-level.md) and [Chapter 10](10-compton-mott-bhabha.md) was a tree: a diagram without closed loops, in which the four-momentum of every internal line is fixed by the external momenta. Trees gave the `1 + cos²θ` of muon pairs, the Klein–Nishina formula and Bhabha scattering, and they agree with experiment to about a percent. Beyond that, the next order in `α` is needed. There a virtual photon can be emitted and reabsorbed, or a photon can turn briefly into an electron–positron pair and back. Each such process closes a *loop*. The momentum running round the loop is fixed by nothing, so it is integrated over, and the integral usually diverges at large momentum. This chapter is about what those infinities mean, how to tame them, and what finite, measurable physics they leave behind.

The answer has three parts. Power counting shows that QED has only three divergent functions that no symmetry removes, so finitely many subtractions make every prediction finite. A *regulator*, a cutoff or a change in the number of dimensions, makes the integrals finite for the time being; different regulators disagree on constants but agree on the coefficient of the logarithm, and that coefficient makes the coupling `α` change with the momentum at which it is measured. And the finite remainders are among the most precise predictions in science: vacuum polarization takes `1/α` from 137.036 at long distance toward 128.9 at the Z mass, and the vertex correction gives the electron's anomalous magnetic moment, `α/2π` at one loop, which four loops bring within 1.8 parts per billion of experiment.

After this chapter you will be able to power-count a QED diagram, evaluate a loop integral with a cutoff or in `d` dimensions, compute the vacuum polarization, run `α` with `qft.alpha_running`, derive Schwinger's `α/2π`, and see why infrared divergences cancel. The general theory of renormalization and the renormalization group belong to a second course in quantum field theory; this chapter computes the one-loop results that motivate it.

The conventions are those of the [Introduction](00-introduction.md#notation-and-conventions): `ħ = c = 1` with masses and momenta in GeV, the metric `(+, −, −, −)`, the Dirac representation of the `γ` matrices, and spinors normalized to `ūu = 2m`. No trace with `γ⁵` appears, so the sign of `ε^{0123}` never enters. The course functions are in the chapter-11 block of `qft.py`, the notebook `notebooks/ch11-running-alpha.ipynb` draws the plots described here in words, and the program `book/examples/ch11.py` prints and checks every output quoted below.

## 11.1 Where Loops Diverge

Which loops diverge, and how badly? Dimensional analysis of a Feynman integral, *power counting*, turns a question about infinitely many diagrams into one about two integers, the numbers of external electrons and photons.

### 11.1.1 Loops and Power Counting

This section counts loops, then powers of momentum, and finds a degree of divergence that depends only on the external lines.

#### Counting Loops

A Feynman diagram is a graph: `V` vertices joined by `I` internal lines, with external lines hanging off. Four-momentum is conserved at each vertex, which fixes `V − 1` of the internal momenta (one combination of the delta functions is overall conservation and fixes nothing internal). The rest,

    L = I − V + 1,

are the *loop momenta*, one per independent closed loop, and the momentum-space rules of [§5.3.1](05-feynman-diagrams.md#531-from-contractions-to-pictures) integrate each with `∫d⁴k/(2π)⁴`. A tree has `L = 0`; adding one internal line between existing vertices closes one loop.

In QED every vertex `−ieγ^μ` joins two fermion lines and one photon line. Counting line ends, with `I_e`, `N_e` internal and external electron lines and `I_γ`, `N_γ` for photons,

    2V = 2I_e + N_e,        V = 2I_γ + N_γ.

These two relations are all the topology power counting needs.

A picture shows why loops are where trouble starts. In a tree every internal line is a pipe whose flow is fixed by what goes in and out. A loop is a closed circuit of pipes: water can circulate round it at any rate without changing what enters or leaves, and quantum mechanics adds the amplitudes for every rate. The sum over arbitrarily fast circulation is the ultraviolet divergence.

**Example 11.1** (Counting loops). The program lists eight diagrams: the three one-loop corrections of this chapter (the electron self-energy, the vacuum polarization and the vertex correction), the three- and four-photon fermion loops, the two-photon exchange box of electron–electron scattering, and two two-loop diagrams. It checks the vertex relations and computes `L`:

{{OUT 11.1}}

In the two-loop vacuum polarization a photon is exchanged across the electron loop, so `V = 4`, `I_e = 4`, `I_γ = 1`, and `L = 2`. 

#### The Superficial Degree of Divergence

At large loop momentum each loop contributes `d⁴k`, four powers; a fermion propagator `i(k̸ + m)/(k² − m²)` falls as `1/k`; a photon propagator `−ig_{μν}/k²` as `1/k²`. If all loop momenta are scaled by `λ`, the integral scales as `λ^D` with the **superficial degree of divergence**

    D = 4L − I_e − 2I_γ.

`D > 0` suggests a divergence `Λ^D` for a cutoff `Λ`, `D = 0` a logarithm, `D < 0` convergence. "Superficial" is a warning: symmetry can lower the true degree, and a subdiagram can diverge inside a diagram with `D < 0`.

Eliminate the internal lines. With `L = I_e + I_γ − V + 1`, `D = 3I_e + 2I_γ − 4V + 4`, and the vertex relations give `I_e = V − N_e/2`, `I_γ = (V − N_γ)/2`, so

    D = 3V − (3/2)N_e + V − N_γ − 4V + 4 = 4 − (3/2)N_e − N_γ.

The number of vertices drops out. This is the special property of QED in four dimensions, where `e` is dimensionless: however many loops a diagram has, its degree depends only on its external lines. Equivalently, `D` is the mass dimension of the amplitude with external wave functions stripped off (fermion fields have dimension `3/2`, photon fields 1), and with a dimensionless coupling only the cutoff can supply it.

**Example 11.2** (The superficial degree of divergence). The program computes `D` both ways for the diagrams of Example 11.1, then lists every set of external lines with `D ≥ 0`:

{{OUT 11.2}}

The counts agree for all eight diagrams; the two-loop vacuum polarization has the same `D = 2` as the one-loop bubble, and the two-photon exchange box converges. The list with `D ≥ 0` is short: the vacuum, the one- to four-photon functions, the electron self-energy and the electron–photon vertex. Compton scattering at one loop, with `D = −1`, has all its divergences in subdiagrams of these types.

#### Exercises

**Exercise 11.1.** For the `λφ⁴` theory of [§5.1.1](05-feynman-diagrams.md#511-the-free-part-and-the-interaction) in `d` spacetime dimensions, show that `D = (d − 4)V + d − (d − 2)N/2` for a diagram with `N` external lines and `V` vertices. Which functions diverge in `d = 4`? What happens in `d = 6`?

<details><summary>Answer</summary>

Each vertex has four line ends, `4V = 2I + N`. With `L = I − V + 1` and propagators `1/k²`, `D = dL − 2I = (d − 2)I − dV + d = (d − 4)V + d − (d − 2)N/2`. In `d = 4`, `D = 4 − N`: only the two-point (`D = 2`) and four-point (`D = 0`) functions diverge. In `d = 6`, `D = 2V + 6 − 2N` grows with the order, every function eventually diverges, and infinitely many subtractions would be needed: `λ` has negative mass dimension there and the theory is non-renormalizable. The program checks the formula against direct counting for `N = 2, 4` and `V = 1, 2, 3` in both dimensions.

</details>

**Exercise 11.2.** Draw the two-loop vertex correction in which a second photon is exchanged across the one-loop vertex, outside the first. Count `V`, `I_e`, `I_γ`, `L` and `D`. Which subdiagrams diverge?

<details><summary>Answer</summary>

Five vertices, four internal electron lines, two internal photons: `L = 4 + 2 − 5 + 1 = 2` and `D = 8 − 4 − 4 = 0`, as `4 − 3 − 1 = 0` says. The inner one-loop vertex (`D = 0`) and the pieces where an electron line emits and reabsorbs a photon are divergent subdiagrams. A diagram is free of divergences only when it and all its subdiagrams have `D < 0`.

</details>

### 11.1.2 The Three Primitive Divergences

This section shows what symmetry does to each entry of the list, and ends with three functions that really diverge.

#### Self-Energy, Vacuum Polarization and Vertex

Take the list of Example 11.2 entry by entry.

- **The vacuum**, `D = 4`, is the zero-point energy of [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering), a constant that cancels in every normalized amplitude, as the vacuum bubbles of [§5.3.3](05-feynman-diagrams.md#533-connected-diagrams-and-vacuum-bubbles) did.
- **The one-photon function**, `D = 3`, is `⟨0|j^μ|0⟩`, which Lorentz invariance and charge conjugation set to zero.
- **The vacuum polarization** `Π^{μν}`, `D = 2`, is lowered to a logarithm by gauge invariance ([§11.3.1](#1131-the-photon-self-energy)).
- **The three-photon function**, `D = 1`, vanishes by Furry's theorem, the next topic.
- **Light-by-light scattering**, `D = 0`, is finite by gauge invariance (Exercise 11.4).
- **The electron self-energy** `Σ(p)`, `D = 1`, is only logarithmic, as shown below.
- **The vertex** `Γ^μ`, `D = 0`, is logarithmic.

The self-energy shows a symmetry at work. At one loop,

    −iΣ(p) = ∫d⁴k/(2π)⁴ (−ieγ^μ) i(k̸ + m)/(k² − m²) (−ieγ_μ) (−i)/((p − k)²).

The numerator contains `γ^μ(k̸ + m)γ_μ = −2k̸ + 4m`, by `γ^μγ_μ = 4` and `γ^μγ^νγ_μ = −2γ^ν` (Exercise 11.3). At large `k` the denominator goes as `k⁴`. The term `−2k̸/k⁴` is odd: the contributions of `k` and `−k` cancel, which is called *symmetric integration*. What survives is `4m∫d⁴k/k⁴`, a logarithm proportional to the electron mass. The reason is chiral symmetry: with `m = 0` the Lagrangian is invariant under `ψ → e^{iθγ⁵}ψ`, which forbids a mass term, so any mass correction must be proportional to `m`. A correction `δm ∝ m ln Λ` makes the mass a stable quantity. Classical electrodynamics does worse: the electrostatic self-energy of a charged sphere of radius `r` grows like `e²/r`, linearly in the cutoff `1/r`.

**Example 11.3** (The self-energy: linear becomes logarithmic). The program checks both contractions with the course's `qft.dirac_gamma_matrices` and `qft.feynman_slash` for a random `k`, and then averages `k` over 20,000 random points of the unit three-sphere together with their mirror images:

{{OUT 11.3}}

Pairing each point with its antipode is what symmetric integration does: the odd term contributes nothing at any cutoff, and the linear divergence power counting allowed is absent.

#### Furry's Theorem

The three-photon function is a fermion loop with three photons attached. There are two such diagrams, with the fermion running round the loop in opposite directions, and their sum vanishes: **Furry's theorem**.

The reason is charge conjugation `C`, which exchanges particles and antiparticles. The photon is odd under `C`, because the current it couples to changes sign; the vacuum is even. An amplitude from the vacuum to `n` photons picks up `(−1)ⁿ`, and since QED is `C`-invariant it vanishes for odd `n`. In diagrams this is a trace identity. With the charge-conjugation matrix, `Cγ^μC⁻¹ = −(γ^μ)ᵀ`; inserting `C⁻¹C` between the factors and transposing gives

    Tr[γ^{μ₁}(p̸₁ + m)γ^{μ₂}(p̸₂ + m)⋯γ^{μₙ}(p̸ₙ + m)]
        = (−1)ⁿ Tr[γ^{μ₁}(−p̸ₙ + m)γ^{μₙ}⋯γ^{μ₂}(−p̸₁ + m)].

The right-hand trace, with vertices in reverse order and momenta reversed, is the numerator of the oppositely oriented loop; the denominators depend only on `p²` and are equal. So the orientations add for even `n` and cancel for odd `n`. Picture a ring of dancers passing a ball: clockwise and anticlockwise visit the same dancers, and for an odd number of passes the two directions carry opposite signs.

**Example 11.4** (Furry's theorem). The program builds both numerators from the course's Dirac matrices for random momenta and `m = 0.7`, over all `4ⁿ` index choices, and prints the largest numerator and the largest sum and difference of the two orientations relative to it:

{{OUT 11.4}}

For three and five photons the orientations cancel to rounding although each is large: their difference is twice the numerator. For two and four photons they are equal. The vacuum polarization and light-by-light scattering survive; the triangle does not, at any order, since extra internal photons do not change the `C` argument.

#### Exercises

**Exercise 11.3.** In `d` dimensions, `{γ^μ, γ^ν} = 2g^{μν}` with `g^μ_μ = d`. Show that `γ^μγ_μ = d` and `γ^μγ^νγ_μ = (2 − d)γ^ν`. Why does dimensional regularization need these forms rather than 4 and −2?

<details><summary>Answer</summary>

`γ^μγ_μ = ½{γ^μ, γ_μ} = g^μ_μ = d`, and `γ^μγ^νγ_μ = γ^μ(2g^ν_μ − γ_μγ^ν) = (2 − d)γ^ν`. In dimensional regularization numerators multiply a pole `2/ε`, so using 4 instead of `d = 4 − ε` would change the finite part by `ε·(2/ε)`. The program checks the `d = 4` case, `γ^μγ¹γ_μ = −2γ¹`.

</details>

**Exercise 11.4.** Light-by-light scattering has `D = 0`, yet the sum of its six diagrams is finite. Use gauge invariance to explain why. What is its low-energy limit?

<details><summary>Answer</summary>

The amplitude must vanish when any polarization is replaced by its momentum, `ε_μ → k_μ`, so it is built from field strengths `k_με_ν − k_νε_μ`, one per photon, and carries at least four powers of external momenta. Dimensional analysis then takes four powers from the loop: the effective degree is `−4`. Single diagrams contain a logarithm that cancels in the sum. At low energy the result is the Euler–Heisenberg Lagrangian, quartic in `E` and `B` and suppressed by `α²/m⁴`.

</details>
