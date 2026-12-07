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

```text
--- Example 11.1: Counting loops
diagram                         N_e N_g   V  I_e I_g   L
electron self-energy             2   0   2    1   1   1
vacuum polarization              0   2   2    2   0   1
vertex correction                2   1   3    2   1   1
three-photon triangle            0   3   3    3   0   1
light-by-light box               0   4   4    4   0   1
two-photon exchange box          4   0   4    2   2   1
two-loop vacuum polarization     0   2   4    4   1   2
two-loop rainbow self-energy     2   0   4    3   2   2
```

In the two-loop vacuum polarization a photon is exchanged across the electron loop, so `V = 4`, `I_e = 4`, `I_γ = 1`, and `L = 2`.

#### The Superficial Degree of Divergence

At large loop momentum each loop contributes `d⁴k`, four powers; a fermion propagator `i(k̸ + m)/(k² − m²)` falls as `1/k`; a photon propagator `−ig_{μν}/k²` as `1/k²`. If all loop momenta are scaled by `λ`, the integral scales as `λ^D` with the **superficial degree of divergence**

    D = 4L − I_e − 2I_γ.

`D > 0` suggests a divergence `Λ^D` for a cutoff `Λ`, `D = 0` a logarithm, `D < 0` convergence. "Superficial" is a warning: symmetry can lower the true degree, and a subdiagram can diverge inside a diagram with `D < 0`.

Eliminate the internal lines. With `L = I_e + I_γ − V + 1`, `D = 3I_e + 2I_γ − 4V + 4`, and the vertex relations give `I_e = V − N_e/2`, `I_γ = (V − N_γ)/2`, so

    D = 3V − (3/2)N_e + V − N_γ − 4V + 4 = 4 − (3/2)N_e − N_γ.

The number of vertices drops out. This is the special property of QED in four dimensions, where `e` is dimensionless: however many loops a diagram has, its degree depends only on its external lines. Equivalently, `D` is the mass dimension of the amplitude with external wave functions stripped off (fermion fields have dimension `3/2`, photon fields 1), and with a dimensionless coupling only the cutoff can supply it.

**Example 11.2** (The superficial degree of divergence). The program computes `D` both ways for the diagrams of Example 11.1, then lists every set of external lines with `D ≥ 0`:

```text
--- Example 11.2: The superficial degree of divergence
diagram                        D = 4L - I_e - 2I_g   4 - 3N_e/2 - N_g
electron self-energy                      1                  1
vacuum polarization                       2                  2
vertex correction                         0                  0
three-photon triangle                     1                  1
light-by-light box                        0                  0
two-photon exchange box                  -2                 -2
two-loop vacuum polarization              2                  2
two-loop rainbow self-energy              1                  1
all (N_e, N_g) with D >= 0:
  N_e = 0, N_g = 0:  D = 4
  N_e = 0, N_g = 1:  D = 3
  N_e = 0, N_g = 2:  D = 2
  N_e = 0, N_g = 3:  D = 1
  N_e = 0, N_g = 4:  D = 0
  N_e = 2, N_g = 0:  D = 1
  N_e = 2, N_g = 1:  D = 0
```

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

```text
--- Example 11.3: The self-energy: linear becomes logarithmic
gamma^mu kslash gamma_mu + 2 kslash: max |entry| < 1e-13
gamma^mu gamma_mu - 4:               max |entry| < 1e-13
average of k_E over 40000 antipodal points on the unit 3-sphere: < 1e-15
```

Pairing each point with its antipode is what symmetric integration does: the odd term contributes nothing at any cutoff, and the linear divergence power counting allowed is absent.

#### Furry's Theorem

The three-photon function is a fermion loop with three photons attached. There are two such diagrams, with the fermion running round the loop in opposite directions, and their sum vanishes: **Furry's theorem**.

The reason is charge conjugation `C`, which exchanges particles and antiparticles. The photon is odd under `C`, because the current it couples to changes sign; the vacuum is even. An amplitude from the vacuum to `n` photons picks up `(−1)ⁿ`, and since QED is `C`-invariant it vanishes for odd `n`. In diagrams this is a trace identity. With the charge-conjugation matrix, `Cγ^μC⁻¹ = −(γ^μ)ᵀ`; inserting `C⁻¹C` between the factors and transposing gives

    Tr[γ^{μ₁}(p̸₁ + m)γ^{μ₂}(p̸₂ + m)⋯γ^{μₙ}(p̸ₙ + m)]
        = (−1)ⁿ Tr[γ^{μ₁}(−p̸ₙ + m)γ^{μₙ}⋯γ^{μ₂}(−p̸₁ + m)].

The right-hand trace, with vertices in reverse order and momenta reversed, is the numerator of the oppositely oriented loop; the denominators depend only on `p²` and are equal. So the orientations add for even `n` and cancel for odd `n`. Picture a ring of dancers passing a ball: clockwise and anticlockwise visit the same dancers, and for an odd number of passes the two directions carry opposite signs.

**Example 11.4** (Furry's theorem). The program builds both numerators from the course's Dirac matrices for random momenta and `m = 0.7`, over all `4ⁿ` index choices, and prints the largest numerator and the largest sum and difference of the two orientations relative to it:

```text
--- Example 11.4: Furry's theorem
 photons   max |N_forward|   max |N_fwd + N_rev|/max|N_fwd|   max |N_fwd - N_rev|/max|N_fwd|
   2           11.6242               2.0e+00                     < 1e-14
   3           16.6289               < 1e-14                     2.0e+00
   4           34.5636               2.0e+00                     < 1e-14
   5           59.0153               < 1e-14                     2.0e+00
```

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

## 11.2 Regularization

A divergent integral cannot be computed, only defined. A **regulator** makes every loop integral finite and depends on a parameter, a cutoff `Λ` or the number of dimensions `d`. Physics is recovered when the parameter is removed, after the divergences have been absorbed into the measured mass and charge. A regulator is scaffolding: it must leave no trace in the finished building. This sub chapter applies the two standard regulators to one integral and finds the one quantity they agree on.

### 11.2.1 Wick Rotation and a Hard Cutoff

A Minkowski loop integral has poles near the real `k⁰` axis, placed there by the Feynman `iε`. The first step of every loop computation moves the contour off those poles into a four-dimensional Euclidean space, where a cutoff has an obvious meaning.

#### Rotating the Contour

After the Feynman-parameter step of [§11.3.2](#1132-the-vacuum-polarization-function), the typical one-loop integral is

    ∫d⁴k/(2π)⁴ 1/(k² − Δ + iε)ⁿ,    k² = (k⁰)² − |k|².

At fixed `|k|`, with `E² = |k|² + Δ`, the poles in `k⁰` sit at `±(E − iε′)`: just below the positive real axis and just above the negative one, the placement the Feynman propagator of [§4.3.2](04-propagators.md#432-retarded-feynman-and-advanced) gives. [§4.3.3](04-propagators.md#433-feynmans-reading-and-the-vacuum) rotated a single mode this way; here the same rotation acts on a loop. The first and third quadrants are empty, so the contour can be turned counterclockwise by 90° onto the imaginary axis without crossing a pole; the arcs at infinity vanish because the integrand falls like `(k⁰)^{−2n}`. On the imaginary axis put `k⁰ = ik⁴`: then `dk⁰ = i dk⁴`, `k² = −k_E²` with the Euclidean `k_E = (k⁴, k)`, and

    ∫d⁴k/(2π)⁴ 1/(k² − Δ)ⁿ = i(−1)ⁿ ∫d⁴k_E/(2π)⁴ 1/(k_E² + Δ)ⁿ.

This is the **Wick rotation**. The Euclidean integrand is positive, has no poles and depends only on `|k_E|`. The `iε`, the small friction that picks the causal direction, has done its last job: it told the contour which way to swing. With the poles on the other sides the rotation would have had to go clockwise, with the opposite sign.

**Example 11.5** (Rotating the contour). Take `∫dk⁰ ((k⁰)² − E² + iε)⁻²` at `E = 1`. For finite `ε` it equals `iπ/(2a³)` with `a = √(E² − iε)`, from `∫dx/(x² + b²)² = π/(2b³)` with `b = ia`. The program integrates along the real axis for three values of `ε`, then evaluates the rotated form `i∫dk⁴ ((k⁴)² + E²)⁻²`:

```text
--- Example 11.5: Rotating the contour
   eps     real-axis quadrature           closed form i pi/(2 a^3)
  0.100   -0.23222537 +1.54172590i   -0.23222537 +1.54172590i
  0.010   -0.02355851 +1.57050184i   -0.02355851 +1.57050184i
  0.001   -0.00235619 +1.57079338i   -0.00235619 +1.57079338i
  Wick-rotated: i int dk4 (k4^2 + E^2)^-2 = 1.57079633i;  i pi/(2E^3) = 1.57079633i
```

The real-axis quadrature matches the closed form to every digit. As `ε` shrinks both approach the rotated value `iπ/2`, with an error that falls tenfold with each tenfold drop in `ε`; the real part, an artefact of finite `ε`, goes to zero. The integral wanted, at `ε → 0⁺`, is `i` times a smooth, positive Euclidean integral.

#### The Euclidean Bubble with a Cutoff

Every logarithmic divergence of this chapter reduces to the "bubble"

    I = ∫d⁴k_E/(2π)⁴ 1/(k_E² + m²)².

At large `k_E` the integrand goes as `k_E⁻⁴` and the measure as `k_E³dk_E`, so `I` diverges logarithmically. The **hard cutoff** stops the integral at `|k_E| = Λ`. The unit three-sphere has area `2π²` (compute `∫d⁴x e^{−x²} = π²` once as four Gaussians and once in radial form), so a radial integrand has `d⁴k_E/(2π)⁴ → k³dk/8π²`, and with `u = k²`,

    I(Λ) = (1/16π²) ∫₀^{Λ²} u du/(u + m²)² = [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/16π².

For `Λ ≫ m` this is `[ln(Λ²/m²) − 1]/16π² + O(m²/Λ²)`. The course's `qft.euclidean_bubble_cutoff` is the closed form:

```python
def euclidean_bubble_cutoff(cutoff, m):
    x = (np.asarray(cutoff, dtype=float) / m) ** 2
    return (np.log1p(x) - x / (1 + x)) / (16 * np.pi**2)
```

`np.log1p` keeps small `Λ` accurate, where `ln(1 + x)` and `x/(1 + x)` nearly cancel.

**Example 11.6** (The bubble with a hard cutoff). The program compares the closed form with radial quadrature at `Λ/m = 10` and 1000, and with the asymptotic form:

```text
--- Example 11.6: The bubble with a hard cutoff
  Lambda/m    closed form    radial quadrature   [ln(L^2/m^2) - 1]/16pi^2
       10     0.02295572     0.02295572         0.02283001
     1000     0.08115518     0.08115518         0.08115517
```

Closed form and quadrature agree. At `Λ = 10m` the asymptotic form is off in the fourth digit, by the `2m²/Λ²` correction of Exercise 11.6; at `Λ = 1000m` the two agree to `10⁻⁸`. Multiplying the cutoff by 100 adds about `ln(10⁴)/16π² = 0.058`. A logarithmic divergence is mild, but no finite `Λ` is privileged.

#### Exercises

**Exercise 11.5.** Wick-rotate `∫d⁴k/(2π)⁴ (k² − Δ + iε)⁻³` and evaluate it. Check the Euclidean integral numerically at `Δ = 2`.

<details><summary>Answer</summary>

The rotation gives `i(−1)³∫d⁴k_E/(2π)⁴ (k_E² + Δ)⁻³`, and the Euclidean integral is `(1/16π²)∫₀^∞u du/(u + Δ)³ = 1/(32π²Δ)`, finite because `D = −2`. So the result is `−i/(32π²Δ)`. At `Δ = 2` the program's quadrature gives 0.00158314, equal to `1/64π²`.

</details>

**Exercise 11.6.** Expand the cutoff bubble to order `m⁴/Λ⁴` and use it to explain the gap between the closed and asymptotic forms at `Λ = 10m` in Example 11.6.

<details><summary>Answer</summary>

With `x = Λ²/m²`, `ln(1 + x) = ln x + 1/x − 1/(2x²) + …` and `x/(1 + x) = 1 − 1/x + 1/x² − …`, so `16π²I = ln x − 1 + 2/x − 3/(2x²) + O(x⁻³)`. At `x = 100`, `(2/x − 3/2x²)/16π² = 1.257 × 10⁻⁴`, exactly the gap between 0.02295572 and 0.02283001. The truncated expansion gives 0.02295571.

</details>

### 11.2.2 Dimensional Regularization

A cutoff is intuitive but breaks gauge invariance, as this section's last topic shows. 't Hooft and Veltman (1972) found a regulator that respects every symmetry of QED: compute the integral in `d` dimensions, where it converges, and treat `d` as a continuous variable.

#### Integrals in d Dimensions

In `d` Euclidean dimensions, with the sphere area `S_{d−1} = 2π^{d/2}/Γ(d/2)`,

    I_d = ∫d^dk_E/(2π)^d 1/(k_E² + m²)² = (S_{d−1}/(2π)^d) ∫₀^∞ k^{d−1}dk/(k² + m²)².

For `d < 4` the radial integral converges and, with `u = k²/m²`, is a Beta function, `(m^{d−4}/2)Γ(d/2)Γ(2 − d/2)`. The `Γ(d/2)` cancels against the sphere:

    I_d = Γ(2 − d/2)/(4π)^{d/2} · m^{d−4}.

This is an analytic function of `d`, singular only where `Γ(2 − d/2)` has poles, `d = 4, 6, …`. The four-dimensional divergence has become a pole. Set `d = 4 − ε`. The charge acquires mass dimension `ε/2`, compensated by writing `e → eμ^{ε/2}` with an arbitrary scale `μ`, so the bubble becomes `I = Γ(ε/2)(4πμ²/m²)^{ε/2}/16π²`. With `Γ(ε/2) = 2/ε − γ_E + O(ε)` (Exercise 11.7), where `γ_E = 0.5772…` is Euler's constant,

    I = [2/ε − γ_E + ln 4π − ln(m²/μ²)]/16π² + O(ε).

The pole `2/ε` plays the role of the cutoff's `ln Λ²`, and both come with `−ln m²`. The method resembles the zeta-function regularization of the Casimir sum `1 + 2 + 3 + …` in [§3.4.2](03-canonical-quantization.md#342-the-casimir-energy-in-one-dimension): compute where the expression converges, find an analytic formula, and continue it. The divergence does not disappear; it becomes a pole that can be seen and subtracted.

**Example 11.7** (Integrals in d dimensions). The program checks the `d`-dimensional formula against radial quadrature at `d = 3` and 3.5, then compares the exact `Γ(ε/2)(4π)^{ε/2}/16π²` (at `m = μ = 1`) with its two-term expansion:

```text
--- Example 11.7: Integrals in d dimensions
    d     radial quadrature   Gamma(2 - d/2)/(4 pi)^(d/2)
   3.0      0.03978874          0.03978874
   3.5      0.04322787          0.04322787
  near d = 4 (m = mu = 1): exact vs [2/eps - gamma_E + ln 4 pi]/16pi^2
    eps = 0.100:  0.13992929   0.13902412   difference 9.052e-04
    eps = 0.010:  1.27897430   1.27888743   difference 8.687e-05
    eps = 0.001:  12.67752924   12.67752059   difference 8.651e-06
```

At `d = 3` the formula gives `1/(8π) = 0.03978874`; at `d = 3.5`, a dimension with no geometric meaning, quadrature agrees just as well. Near four dimensions the exact value grows like `2/ε`, while its difference from the expansion falls tenfold with `ε`: the remainder is `O(ε)` and vanishes once the pole is subtracted.

#### One Logarithm, Two Constants

The two regulators give

    cutoff:      I = [ln(Λ²/m²) − 1]/16π²,
    dim. reg.:   I = [2/ε − γ_E + ln 4π − ln(m²/μ²)]/16π².

They disagree about the constant, and that does not matter: a constant inside a divergent quantity is absorbed with the divergence into the measured charge. The conventions for what to subtract are renormalization *schemes*: subtracting `2/ε` alone is minimal subtraction (MS); subtracting `2/ε − γ_E + ln 4π` is the widely used MS-bar. Predictions expressed through measured quantities are the same in every scheme. What the regulators agree on is the coefficient of the logarithm, `1/16π²` per unit of `ln Λ²` or `ln μ²`. It says how fast the integral changes when the scale where it is cut off changes, and in [§11.3.3](#1133-the-running-coupling) it becomes the rate at which `α` runs, which is measurable. The Casimir energy of [§3.4.3](03-canonical-quantization.md#343-a-lattice-regulator-and-regulator-independence) taught the same lesson: a lattice and an exponential cutoff disagreed on every divergent term and agreed on the finite force. Two surveyors who measure heights from sea level and from a valley floor quote different heights for every hill, but agree on every slope.

**Example 11.8** (One logarithm, two constants). The program differentiates the cutoff bubble with respect to `ln Λ²` at `Λ = 1000m`, and the dimensionally regularized bubble with respect to `ln μ²`, which gives `(ε/2)Γ(ε/2)/16π² = Γ(1 + ε/2)/16π²`, at `ε = 10⁻⁶`:

```text
--- Example 11.8: One logarithm, two constants
coefficient of ln Lambda^2 (cutoff, Lambda = 1000m): 0.00633256
coefficient of ln mu^2 (dim. reg., eps = 1e-6):     0.00633257
1/16pi^2:                                           0.00633257
constants: cutoff -1;  dim. reg. 2/eps - gamma_E + ln 4pi = 2/eps + 1.9538086
```

Both slopes are `1/16π² = 0.00633257` up to corrections that vanish with the regulator: the cutoff slope is `(1 − 2m²/Λ²)/16π²`, low by a fraction `2 × 10⁻⁶` at `Λ = 1000m`. The constants differ: `−1` against `−γ_E + ln 4π = 1.9538086` beside the pole.

#### Gauge Invariance Chooses the Regulator

The Ward identity of [§8.3.2](08-photons.md#832-the-ward-identity) requires the vacuum polarization to vanish at `q = 0` ([§11.3.1](#1131-the-photon-self-energy)). There its numerator is

    Tr[γ^μ(k̸ + m)γ^ν(k̸ + m)] = 4[2k^μk^ν − g^{μν}(k² − m²)].

Under symmetric integration `k^μk^ν → g^{μν}k²/d`, the only symmetric tensor with the right trace. After Wick rotation `Π^{μν}(0)` is `g^{μν}` times

    J = ∫d^dk_E/(2π)^d [(1 − 2/d)k_E² + m²]/(k_E² + m²)².

A nonzero `J` is a photon mass term. With a cutoff in `d = 4`, using `u(u/2 + m²) = ½[(u + m²)² − m⁴]`,

    J(Λ) = (1/16π²) ∫₀^{Λ²} u(u/2 + m²)du/(u + m²)² = [Λ² − m²Λ²/(Λ² + m²)]/32π²,

which grows like `Λ²/32π²`: a photon mass squared of order `αΛ²`. In `d` dimensions the two pieces are `(d/2)Γ(1 − d/2)m^{d−2}/(4π)^{d/2}` and `Γ(2 − d/2)m^{d−2}/(4π)^{d/2}`, and since `(1 − 2/d)(d/2) = d/2 − 1` and `Γ(2 − d/2) = (1 − d/2)Γ(1 − d/2)`,

    J ∝ (d/2 − 1)Γ(1 − d/2) + (1 − d/2)Γ(1 − d/2) = 0

for every `d`, and so for its continuation to `d = 4`. The photon stays massless.

**Example 11.9** (Gauge invariance chooses the regulator). The program evaluates `J` with a cutoff by quadrature and closed form, and in dimensional regularization at `d = 1` and 1.5, where both pieces converge:

```text
--- Example 11.9: Gauge invariance chooses the regulator
  g^{mu nu} part of Pi^{mu nu}(0):  J = int d^dk_E/(2pi)^d [(1 - 2/d)k^2 + m^2]/(k^2 + m^2)^2, m = 1
    cutoff, d = 4, Lambda/m =    10:  J = 0.313494   closed form 0.313494   J/Lambda^2 = 0.003135
    cutoff, d = 4, Lambda/m =   100:  J = 31.659704   closed form 31.659704   J/Lambda^2 = 0.003166
    dimensional, d = 1.0:  J < 1e-14
    dimensional, d = 1.5:  J < 1e-14
```

With a cutoff `J/Λ²` approaches `1/32π² = 0.003166`. At `d = 1` and 1.5 the integral vanishes to quadrature precision, though its integrand changes sign at one radius only: positive and negative parts cancel exactly. A cutoff needs a photon-mass counterterm added by hand at every order; dimensional regularization builds the symmetry in.

| | Hard cutoff `Λ` | Dimensional regularization |
|---|---|---|
| divergence appears as | `ln Λ²`, `Λ²` | a pole `2/ε` |
| power divergences | present, `∝ Λ²` | absent (scaleless integrals vanish) |
| coefficient of the log | `1/16π²` | `1/16π²` |
| constant | `−1` | `−γ_E + ln 4π` (scheme dependent) |
| gauge invariance | broken: photon mass `∝ Λ²` | kept |

#### Exercises

**Exercise 11.7.** Derive `Γ(ε/2) = 2/ε − γ_E + O(ε)` from `Γ(1 + x) = xΓ(x)` and `Γ′(1) = −γ_E`, and expand `(4πμ²/m²)^{ε/2}` to obtain the dimensionally regularized bubble.

<details><summary>Answer</summary>

`Γ(x) = Γ(1 + x)/x = [1 − γ_Ex + O(x²)]/x = 1/x − γ_E + O(x)`; put `x = ε/2`. Next `A^{ε/2} = 1 + (ε/2)ln A + O(ε²)`. The product is `2/ε − γ_E + ln A + O(ε)`, and `A = 4πμ²/m²` gives the result. Only the first two terms of each factor matter, because the `O(ε)` terms multiply at most `2/ε`.

</details>

**Exercise 11.8.** The *tadpole* `∫d^dk_E/(2π)^d (k² + m²)⁻¹` has `D = 2`. Evaluate it with a cutoff and in dimensional regularization. Where has the `Λ²` gone?

<details><summary>Answer</summary>

Cutoff: `[Λ² − m² ln(1 + Λ²/m²)]/16π²`. Dimensional: `Γ(1 − d/2)m^{d−2}/(4π)^{d/2}`, and with `Γ(−1 + ε/2) = −(2/ε − γ_E + 1) + O(ε)` it is `−(m²/16π²)[2/ε − γ_E + ln 4π + 1 − ln(m²/μ²)]`. The program finds −12.683871 at `ε = 0.001` (`m = μ = 1`) against −12.683853 for the expansion, an `O(ε)` remainder. There is no `Λ²`: a pure power `∫d^dk (k²)^{−a}` has no scale to carry its dimension and is zero in dimensional regularization, so only logarithms, multiplied by the masses present, survive.

</details>

## 11.3 Vacuum Polarization and the Running of α

A photon travelling between two charges can turn into a virtual electron–positron pair and back. The pair is a tiny dipole, and a vacuum full of such dipoles is a dielectric: it screens charge. This sub chapter computes the effect, from its tensor structure and the renormalization of the charge, through the one-loop function and its limits, to the running coupling at the Z mass and the point where perturbation theory hands over to experiment.

### 11.3.1 The Photon Self-Energy

The vacuum polarization `Π^{μν}(q)` is the sum of diagrams with two external photon lines that cannot be split by cutting one internal line (*one-particle irreducible*, 1PI). At one loop it is the electron bubble.

#### Transversality

The Ward identity of [§8.3.2](08-photons.md#832-the-ward-identity), `q_μM^μ = 0`, holds because the photon couples to a conserved current. For the self-energy it says `q_μΠ^{μν}(q) = 0`. Lorentz invariance allows only `g^{μν}` and `q^μq^ν`, so `Π^{μν} = Ag^{μν} + Bq^μq^ν`, and the identity forces `A = −q²B`. Writing `Π = −B`,

    iΠ^{μν}(q) = i(q²g^{μν} − q^μq^ν)Π(q²).

The tensor `P^{μν} = q²g^{μν} − q^μq^ν` is *transverse*: it annihilates `q`. So `Π^{μν}` vanishes at `q = 0` unless `Π(q²)` has a pole there, which a loop of massive electrons cannot produce. A bare `m_γ²g^{μν}`, a photon mass, is forbidden; this is why the cutoff's `J ∝ Λ²` of Example 11.9 was fatal. Gauge invariance is the freedom to choose a reference phase at each point, and a mass term `m_γ²A_μA^μ` would make the energy depend on that arbitrary choice.

**Example 11.10** (Transversality). The program builds `P^{μν}` for a spacelike `q` and checks that `q_μP^{μν} = 0`, that `P/q²` is a projector (with one index lowered, `P·P = q²P`), and that its trace is `3q²`:

```text
--- Example 11.10: Transversality
q = [ 0.7  0.2 -0.4  1.1],  q^2 = -0.9200
max |q_mu P^(mu nu)| < 1e-13
max |P.P - q^2 P|    < 1e-13
trace P^mu_mu = -2.760000 = 3q^2 = -2.760000
```

So `P/q²` projects onto the three directions orthogonal to `q`, and the vacuum polarization never acts along `q`.

#### Summing the Bubbles

The full propagator is a chain of 1PI insertions,

    D = D₀ + D₀(iΠ)D₀ + D₀(iΠ)D₀(iΠ)D₀ + …,    D₀^{μν} = −ig^{μν}/q²,

with the Feynman-gauge propagator of [§8.3.3](08-photons.md#833-the-photon-propagator).

Each link contributes `(iΠ)D₀ = ΠP̂`, with `P̂ = g − qq/q²` the projector of Example 11.10. Because `P̂² = P̂`, the chain is a geometric series on the transverse subspace:

    D^{μν} = −i/(q²(1 − Π(q²))) (g^{μν} − q^μq^ν/q²) − i q^μq^ν/q⁴.

The `q^μq^ν` terms always meet conserved currents and drop out, so in effect `D^{μν} → −ig^{μν}/(q²(1 − Π(q²)))`. The pole stays at `q² = 0`: the photon is massless to all orders while the Ward identity holds. But its residue is now `1/(1 − Π(0))`, which multiplies every low-momentum photon exchange and is therefore indistinguishable from a change of `e²`.

**Example 11.11** (Summing the bubbles). The program sums 60 terms of the chain as 4 × 4 matrices with `Π = 0.1`, compares with the closed form, and contracts the result between two conserved currents:

```text
--- Example 11.11: Summing the bubbles
Pi = 0.1: 60 terms of D0 + D0 X D0 + ... vs -i(g - qq/q^2)/(q^2(1 - Pi)) - i qq/q^4
  max |difference| < 1e-13
  conserved currents: j1.D.j2 = +0.83438353i,  -i j1.j2/(q^2(1 - Pi)) = +0.83438353i
```

Between conserved currents the result is the free propagator divided by `1 − Π`. A geometric series is the natural shape of a chain of independent, identical events: the photon may polarize the vacuum once, twice, or any number of times on its way.

#### Charge Renormalization

The `e` in the Lagrangian, now called the *bare* charge `e₀`, is not what is measured. Coulomb's law at long distance measures the coefficient of the photon pole, so the physical charge is

    e² = e₀²/(1 − Π(0)),    α = 1/137.036.

At one loop, [§11.3.2](#1132-the-vacuum-polarization-function) finds `Π₂(0) = −(α/3π)[2/ε − γ_E + ln 4π − ln(m²/μ²)]`, or `≈ −(α/3π)ln(Λ²/m²)` with a cutoff. The bare charge diverges as the regulator is removed, but nothing measurable depends on it. Every prediction is written in terms of `e`, and what remains is the finite difference `Π̂(q²) = Π(q²) − Π(0)`, with the effective coupling

    α_eff(q²) = α/(1 − Π̂(q²)).

That is renormalization at this order: a divergent constant is absorbed into a measured parameter, whose value at one scale then predicts its value at all others. Normal ordering in [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering) was the simplest case: the zero of energy is set, like the zero of a kitchen scale, and only differences are measured. Here what is set is the strength of the charge at long distance.

**Example 11.12** (The bare charge). At leading log with the electron loop alone, `1/α₀ = 1/α − ln(Λ²/m_e²)/3π`. The program evaluates it for cutoffs at 1 TeV and the Planck mass, and finds where `1/α₀` reaches zero, the *Landau pole*:

```text
--- Example 11.12: The bare charge
leading log, electron loop only: 1/alpha_0 = 1/alpha - ln(Lambda^2/m_e^2)/(3 pi)
  Lambda = 1 TeV                  : 1/alpha_0 = 133.962
  Lambda = M_Planck = 1.22e19 GeV : 1/alpha_0 = 126.102
  1/alpha_0 = 0 (the Landau pole) at Lambda = 10^277.2 GeV
```

The bare `1/α₀` would be 133.96 at 1 TeV and 126.10 at the Planck scale, still weak; the bare coupling would become infinite only at `10^277` GeV, a scale with no physical meaning. Landau, who found this pole in the 1950s, read it as an inconsistency of QED; today QED is understood as an effective theory valid far below it. The sign is what matters: in QED the bare charge grows with the cutoff, the screening picture. Non-Abelian gauge theories reverse it, the asymptotic freedom of a second course in quantum field theory.

#### Exercises

**Exercise 11.9.** Suppose a regulator gave `Π^{μν}` an extra term `M²g^{μν}`. Sum the chain and show that the photon acquires a mass. What would that do to Coulomb's law?

<details><summary>Answer</summary>

On the transverse part each link now adds `Π + M²/q²`, and the chain sums to `−i/(q²(1 − Π) − M²)`, a pole near `q² = M²`. The static potential becomes a Yukawa potential `e^{−Mr}/r`, cut off beyond `1/M`, and a massive vector has three polarizations instead of two. Both are excluded by experiment to extraordinary precision, so a regulator that generates `M² ∝ Λ²` is unusable without extra counterterms.

</details>

**Exercise 11.10.** At leading log with the electron loop alone, at what cutoff would the bare `1/α₀` be 100?

<details><summary>Answer</summary>

`ln(Λ²/m_e²) = 3π(137.036 − 100)`, so `Λ = m_e exp(3π × 37.036/2) ≈ 10^{72.5} GeV`. A coupling only 37% stronger than the measured one needs a cutoff absurdly beyond any physical scale: the logarithm makes the running slow.

</details>

### 11.3.2 The Vacuum Polarization Function

This section computes `Π̂(q²)` at one loop. The tool is the Feynman parameter, which merges the bubble's two propagators into one.

#### Feynman Parameters

The bubble has denominators `A = k² − m²` and `B = (k + q)² − m²`. With a single denominator depending on `k²` alone, the methods of [§11.2](#112-regularization) would apply. Feynman's identity merges them:

    1/(AB) = ∫₀¹ dx 1/[xA + (1 − x)B]².

The proof is one line: `∫₀¹dx/[B + x(A − B)]² = (1/(A − B))(1/B − 1/A) = 1/(AB)`. Differentiating with respect to `A` gives `1/(A²B) = ∫₀¹dx 2x/[xA + (1 − x)B]³`, and for three factors, as the vertex of [§11.4](#114-the-vertex-g--2-and-soft-photons) needs,

    1/(ABC) = 2∫₀¹dx∫₀^{1−x}dy 1/[xA + yB + (1 − x − y)C]³.

The merged denominator is a weighted average of the separate ones, and the Feynman parameter is the weight: a loop with several denominators becomes an average, over all ways of sharing the weight, of loops with one. For the bubble, completing the square with `ℓ = k + (1 − x)q` gives

    xA + (1 − x)B = ℓ² − Δ,    Δ = m² − x(1 − x)q².

The shift of integration variable is allowed in dimensional regularization; with a cutoff it would move the boundary, one more way the cutoff misbehaves.

**Example 11.13** (Feynman parameters). The program checks the three identities for `A = 2`, `B = 5`, `C = 3`:

```text
--- Example 11.13: Feynman parameters
A = 2.0, B = 5.0, C = 3
  int_0^1 dx [xA + (1-x)B]^-2        = 0.10000000;  1/(AB)   = 0.10000000
  int_0^1 dx 2x [xA + (1-x)B]^-3     = 0.05000000;  1/(A^2 B) = 0.05000000
  int dx dy 2 [xA + yB + (1-x-y)C]^-3 = 0.03333333;  1/(ABC)  = 0.03333333
```

All three hold to quadrature precision. They are algebraic identities, valid for complex arguments as long as the merged denominator does not vanish on the range, which the propagators' `iε` ensures.

#### The Closed Form and Its Limits

The one-loop vacuum polarization of a fermion of charge `e` is

    iΠ₂^{μν}(q) = −(−ie)² ∫d^dk/(2π)^d Tr[γ^μ i(k̸ + m)γ^ν i(k̸ + q̸ + m)] / ((k² − m²)((k + q)² − m²)),

with the `−1` of a closed fermion loop from the rules of [§9.1.2](09-qed-tree-level.md#912-from-wicks-theorem-to-feynman-rules). Merge the denominators, shift to `ℓ` (the fermion momenta become `ℓ − (1 − x)q` and `ℓ + xq`), and take the trace with the theorems of [§9.2.2](09-qed-tree-level.md#922-spin-sums-and-traces). Odd terms in `ℓ` vanish, `ℓ^μℓ^ν → g^{μν}ℓ²/d`, and the `d`-dimensional integrals of [§11.2.2](#1122-dimensional-regularization) finish the job. The `g^{μν}` terms not multiplied by `q²` cancel by the identity of Example 11.9, the Ward identity at work, and the result is transverse, with

    Π₂(q²) = −(2α/π) ∫₀¹dx x(1 − x) [2/ε − γ_E + ln 4π − ln(Δ/μ²)].

Everything except `ln Δ` is independent of `q²` and cancels in `Π̂ = Π − Π(0)`. Since `Δ(0) = m²`, at spacelike `q² = −Q²`, the momentum transfer of a scattering experiment,

    Π̂(−Q²) = (2α/π) N_c Q_f² ∫₀¹dx x(1 − x) ln(1 + x(1 − x)Q²/m²),

where the colour number `N_c` and the charge `Q_f` (in units of `e`) generalize to any fermion: each colour is a separate loop, and the charge enters at both vertices. The integral is elementary. With `r = 4m²/Q²` and `β = √(1 + r)`,

    Π̂(−Q²) = (α/3π) N_c Q_f² [−5/3 + r + (1 − r/2) β ln((β + 1)/(β − 1))].

The course's `qft.vacuum_polarization` evaluates this closed form, switching to the power series of the logarithm for `Q² < 0.1m²`, where the bracket is a small difference of large terms. Its two limits are the point.

- **`Q ≫ m`.** `ln(1 + x(1 − x)Q²/m²) ≈ ln(Q²/m²) + ln(x(1 − x))`, and with `∫x(1 − x)dx = 1/6` and `∫x(1 − x)ln(x(1 − x))dx = −5/18` (Exercise 11.12),

      Π̂(−Q²) ≈ (α/3π) N_c Q_f² [ln(Q²/m²) − 5/3].

  The regulator's `ln Λ²` has become `ln Q²`, with coefficient `(α/3π)N_cQ_f²`: the bubble's `1/16π²` times `e²` and the trace factors. The bare leading log is `qft.vacuum_polarization_leading_log`.
- **`Q ≪ m`.** `ln(1 + y) ≈ y` and `6∫x²(1 − x)²dx = 1/5` give `Π̂(−Q²) ≈ (α/15π)N_cQ_f² Q²/m²`. Multiplied by the propagator's `1/Q²` this is a constant, a contact interaction: the Uehling term of the next topic.

**Example 11.14** (The electron loop from 100 keV to the Z). The program compares the closed form with quadrature of the Feynman-parameter integral at four momenta, and prints the leading log with and without the `−5/3`:

```text
--- Example 11.14: The electron loop from 100 keV to the Z
    Q [GeV]     closed form     quadrature     leading log   LL - 5/3 (alpha/3pi)
     0.0001   5.9062062e-06   5.9062062e-06   -2.525985e-03   -3.816440e-03
      0.001   4.3443392e-04   4.3443392e-04   +1.039675e-03   -2.507802e-04
          1   1.0446200e-02   1.0446200e-02   +1.173665e-02   +1.044620e-02
      91.19   1.7434663e-02   1.7434663e-02   +1.872512e-02   +1.743466e-02
  at 1 GeV: closed form - (LL - 5/3 alpha/3pi) = 1.2e-09
```

Closed form and quadrature agree to eight digits at every scale. The leading log is useless near and below `Q ≈ 2m_e`, and below `Q = m_e` it has the wrong sign, since `ln(Q²/m²) < 0` while the exact integrand is positive. At 1 GeV and above, the form with `−5/3` matches the exact result to the printed digits (the difference is `1.2 × 10⁻⁹` at 1 GeV, of order `(m²/Q²)ln(Q²/m²)`). Between 100 keV and the Z the effect grows from `6 × 10⁻⁶` to `1.7 × 10⁻²`.

#### The Uehling Potential

The static potential of a nucleus of charge `Ze` is the Fourier transform of the photon propagator at `q⁰ = 0`:

    Ṽ(q) = −Ze²/(|q|²(1 − Π̂(−|q|²))) ≈ −(Ze²/|q|²)(1 + Π̂(−|q|²)).

For `|q| ≪ m` the correction is the constant `−Ze²α/(15πm²) = −4Zα²/(15m²)`, whose transform is a delta function:

    V(r) ≈ −Zα/r − (4Zα²/(15m²)) δ³(r).

Beyond the Compton wavelength `1/m` the potential is Coulomb's with the measured `α`; inside it the charge looks larger, and the delta function summarizes that extra attraction for a probe whose wave function barely changes over `1/m`. The full radial form, the **Uehling potential** (Uehling 1935), follows from the dispersion relation of [§11.3.3](#1133-the-running-coupling):

    V(r) = −(Zα/r)[1 + (2α/3π) ∫₁^∞du (1 + 1/(2u²)) (√(u² − 1)/u²) e^{−2mur}].

Each `u` is a Yukawa potential of range `1/(2mu)`, the range of a virtual pair of mass `2mu`.

In hydrogen the delta function shifts only `s` states, with `|ψ_{nS}(0)|² = (Zαm)³/(πn³)`:

    ΔE_{nS} = −4α(Zα)⁴m/(15πn³).

The advanced quantum mechanics book, §9.4.2, wrote Bethe's Lamb-shift estimate as `(4α⁵mc²/3πn³)[ln(α⁻²) − ln(k₀/Ry) + 19/30]`, with `19/30 = 5/6 − 1/5`. The `−1/5` is this term. Vacuum polarization lowers `s` levels, opposite to the dominant self-energy, because it strengthens the attraction at short distance.

**Example 11.15** (The Uehling potential and the 2S level). The program checks that the `u`-integral weighted for a delta function gives the strength `2/5` (so that `(2α/3π)·4π·(2/5)/(4m²) = 4α/(15m²)`), then evaluates the contact shift of hydrogen's 2S level and the expectation value of the full potential by quadrature:

```text
--- Example 11.15: The Uehling potential and the 2S level
int_1^inf du (1 + 1/2u^2) sqrt(u^2 - 1)/u^4 = 0.4000000000  (2/5 gives the delta-function strength)
2S shift, contact term -4 alpha^5 m/(15 pi n^3): -27.129 MHz
2S shift, full Uehling potential:                -26.887 MHz   ratio 0.99110
next order, 1 - (25 pi/64) alpha:                                  0.99104
```

The contact term gives `−27.129 MHz`, one fifth of the 135.644 MHz prefactor of Bethe's formula. The full potential gives 0.9% less, because the 2S wave function varies slightly over the range `1/2m` of the potential, a correction of relative order `Zα`; the known next term of the `Zα` expansion predicts the ratio `1 − (25π/64)α = 0.99104`, within `7 × 10⁻⁵` of the computed 0.99110. The measured 1057.8 MHz Lamb shift is dominated by the self-energy, but its 27 MHz of vacuum polarization was early evidence that the vacuum polarizes.

#### Exercises

**Exercise 11.11.** Expand `Π̂(−Q²)` for `Q ≪ m` to show that the leading term is `αQ²/(15πm²)`, find the next term, and evaluate the ratio of the exact `Π̂` to the leading term at `Q = 10⁻⁵ GeV`.

<details><summary>Answer</summary>

`ln(1 + y) ≈ y − y²/2` with `y = x(1 − x)Q²/m²`, and `∫x²(1 − x)² = 1/30`, `∫x³(1 − x)³ = 1/140`, give `Π̂ = (2α/π)[Q²/(30m²) − Q⁴/(280m⁴)] = αQ²/(15πm²)[1 − (3/28)Q²/m² + …]`. At `Q = 10⁻⁵ GeV ≈ 0.02m_e` the ratio is 0.99996, as `qft.vacuum_polarization` confirms.

</details>

**Exercise 11.12.** Show that `∫₀¹x(1 − x)ln(x(1 − x))dx = −5/18`, and hence derive the `−5/3` of the large-`Q` limit.

<details><summary>Answer</summary>

By symmetry the integral is `2∫x(1 − x)ln x dx`, and `∫₀¹xⁿ ln x dx = −1/(n + 1)²` gives `2(−1/4 + 1/9) = −5/18`. Then `(2α/π)[(1/6)ln(Q²/m²) − 5/18] = (α/3π)[ln(Q²/m²) − 5/3]`. The program evaluates the integral as −0.2777777778.

</details>

### 11.3.3 The Running Coupling

Summing `Π̂` over all charged fermions gives the strength of electromagnetism at any momentum transfer.

#### Screening and α(Q²)

The coupling that multiplies `1/Q²` in every photon exchange at spacelike momentum transfer `Q` is

    α(Q²) = α/(1 − Σ_f Π̂_f(−Q²)) ≈ α/(1 − (α/3π) Σ_f N_c Q_f² ln(Q²/m_f²)).

It grows with `Q`, in the picture of Gell-Mann and Low (1954). A charge polarizes the virtual pairs around it, attracting opposite charges, so a cloud of opposite charge surrounds it. Seen from far away (`Q ≪ m_f`) the cloud screens part of the charge, leaving the `1/137.036` of atomic physics. A probe at shorter distances penetrates the cloud and sees more of the charge, like an ion seen through a solvent that cannot come closer than a molecular radius. Each fermion contributes only above `Q ≈ m_f`, where its pairs are light enough to respond at that resolution. The course function `qft.alpha_running` implements the formula:

```python
def alpha_running(q, fermions=None, leading_log=True, alpha=ALPHA):
    if fermions is None:
        fermions = [(mass, -1.0, 1) for mass in LEPTON_MASSES_GEV.values()]
    pol = vacuum_polarization_leading_log if leading_log else vacuum_polarization
    total = sum(pol(q, mf, qf, nc, alpha) for mf, qf, nc in fermions)
    return alpha / (1 - total)
```

By default it takes the three charged leptons, with the leading log or the full one-loop `Π̂`.

**Example 11.16** (Running to the Z with lepton loops). The program evaluates `1/α` at `Q = M_Z = 91.1876 GeV` with the electron alone and with all three leptons, at leading log and at one loop, checking each by hand or by quadrature:

```text
--- Example 11.16: Running to the Z with lepton loops
1/alpha(0) = 137.036
1/alpha(Q = M_Z), electron only: leading log 134.470, full one loop 134.647
1/alpha(Q = M_Z), e + mu + tau:  leading log 132.200, full one loop 132.730
```

The electron alone takes `1/α` from 137.036 to 134.65; the leading log, 134.47, misses the `−5/3` term, `5/(9π) ≈ 0.18`. The muon and tau bring it to 132.73. The one-loop value is the leading log plus `3 × (5/3)/(3π) = 0.531` to within `2.5 × 10⁻⁴`: at `M_Z/m_τ ≈ 51` the tau's `−5/3` limit is not yet exact. Each lepton lowers `1/α` by `Π̂_f/α`, and the electron, with the largest logarithm, lowers it most: by 2.39, against 1.26 for the muon and 0.66 for the tau.

#### The Dispersion Relation

A second route to `Π̂` needs no Feynman parameters and works even when the loop cannot be computed. `Π̂(q²)` is analytic except along the real axis above `q² = 4m²`, where the virtual photon can become a real pair. There its imaginary part is fixed by unitarity, through the optical theorem, by the rate for `γ* → f f̄`, and so by the cross section `σ(e⁺e⁻ → f f̄)`. Cauchy's theorem applied to `Π̂(q²)/q²` on a contour wrapping the cut gives

    Π̂(−Q²) = (αQ²/3π) ∫_{4m²}^∞ ds R(s)/(s(s + Q²)),

with `R(s) = σ(e⁺e⁻ → f f̄)/σ_pt` the ratio to the point-like cross section `σ_pt = 4πα²/(3s)` of [§9.3.1](09-qed-tree-level.md#931-the-cross-section), and `|Im Π̂(s)| = (α/3)R(s)`. For leptons, the massive cross section of [§9.3.3](09-qed-tree-level.md#933-threshold), `σ_ptβ(3 − β²)/2`, gives

    R_ℓ(s) = β(3 − β²)/2 = (1 + 2m²/s)√(1 − 4m²/s),    β = √(1 − 4m²/s).

The spacelike photon is a superposition of virtual states of every invariant mass `√s`, weighted by how strongly it couples to pairs of that mass, which is what `R(s)` measures. Heavy pairs (`s ≫ Q²`) contribute `∝ Q²/s²`, little; light pairs contribute `∝ 1/s`, whose integral is the logarithm.

**Example 11.17** (The dispersion relation). The program evaluates the dispersion integral with `R_ℓ(s)` and compares with `qft.vacuum_polarization` for the electron at 1 MeV and at the Z, and for the muon and tau at the Z:

```text
--- Example 11.17: The dispersion relation
  lepton  Q [GeV]   Pi, Feynman-parameter closed form   Pi, dispersion integral
  e         0.001        4.34433919e-04                 4.34433919e-04
  e         91.19        1.74346626e-02                 1.74346626e-02
  mu        91.19        9.17844129e-03                 9.17844129e-03
  tau       91.19        4.80962341e-03                 4.80962341e-03
```

The routes agree to nine digits for every lepton and scale, although the dispersion integral knows only the threshold factor of the cross section of [§9.3.3](09-qed-tree-level.md#933-threshold). When a loop cannot be calculated, one can measure `R(s)` and integrate.

#### Where It Fails: Leptons Alone

The measured coupling at the Z is `1/α(M_Z) ≈ 128.9`, not 132.73. Write `α(Q²) = α/(1 − Δα)`.

**Example 11.18** (What the leptons leave to the hadrons). The program prints each lepton's `Π̂` at the Z, their sum `Δα_lep`, and the hadronic part the measured value then requires:

```text
--- Example 11.18: What the leptons leave to the hadrons
  Pi_e  (-M_Z^2) = 0.01743
  Pi_mu (-M_Z^2) = 0.00918
  Pi_tau(-M_Z^2) = 0.00481
  Delta alpha_lep = 0.03142;  measured 1/alpha(M_Z) = 128.9 needs Delta alpha_had = 0.0279
```

The leptons give `Δα_lep = 0.03142`; the measurement needs `Δα_had = 0.0279` more, from hadronic vacuum polarization. A quark loop is the same diagram with `N_c = 3` and `Q_f = 2/3` or `−1/3`, but its `ln(Q²/m_q²)` needs a quark mass, and confined quarks have no pole mass; worse, below 1–2 GeV, where the logarithm gets much of its weight, the strong interaction is not weak enough for perturbation theory. Exercise 11.14 shows the perturbative answer swinging by half with the choice of masses. The dispersion relation is the way out. It needs only `R(s)`, which for hadrons is measured: the ratio of [§9.4.1](09-qed-tree-level.md#941-the-parton-model-r), approaching `N_cΣQ_q²` (2 with u, d, s; 10/3 with c; 11/3 with b) at high energy and dominated by the ρ, ω and φ resonances at low energy. Dispersion analyses of the measured `R(s)` agree with the 0.028 inferred here, and [Chapter 12](12-symmetry-breaking.md) uses `α(M_Z) = 1/128.9` to predict the W mass. Where perturbation theory cannot supply a number, unitarity and analyticity tie it to a measurement.

#### Exercises

**Exercise 11.13.** Compute `1/α` at `Q = 10 GeV` from the three lepton loops at one loop.

<details><summary>Answer</summary>

`1/qft.alpha_running(10.0, leading_log=False)` gives 134.120, which the program confirms by quadrature of the three Feynman-parameter integrals. From 10 GeV to the Z each fully active lepton lowers `1/α` by a further `ln(M_Z²/(10 GeV)²)/3π = 0.47`.

</details>

**Exercise 11.14.** Put the five light quarks into the leading-log formula with `N_c = 3`, first with "constituent" masses `(0.3, 0.3, 0.5, 1.5, 4.5)` GeV for u, d, s, c, b, then with "current" masses `(0.0022, 0.0047, 0.095, 1.27, 4.18)` GeV. Compare with the 0.028 needed.

<details><summary>Answer</summary>

`Δα_had = (α/3π)Σ_q 3Q_q² ln(M_Z²/m_q²)`, or `1 − α/qft.alpha_running(qft.M_Z_GEV, quarks)` with `quarks = [(m, Q, 3), …]`, gives 0.0275 with constituent masses, close to the data, and 0.0410 with current masses. The perturbative quark loop has no predictive power here: the answer is whatever mass one assumes. The constituent masses happen to work because they put the effective threshold near where hadron production really sets in.

</details>

## 11.4 The Vertex: g − 2 and Soft Photons

The third primitive divergence is the vertex. By the Ward identity its divergent part cancels against the electron's wave-function renormalization, so every particle's charge is renormalized the same way, by the photon's `Π(0)` alone; that is why an electron and a proton, with very different strong interactions, keep exactly opposite charges once their bare charges are opposite. What remains of the vertex is finite and measurable: the anomalous magnetic moment, and, at low photon momenta, an infrared divergence that teaches what an experiment can observe.

### 11.4.1 The Anomalous Magnetic Moment

The Dirac equation predicts `g = 2`, as the advanced quantum mechanics book, §12.3.1, derived from its non-relativistic limit. Experiments in the late 1940s found `g` slightly above 2, and Schwinger (1948) computed the difference from the one-loop vertex; the same book, §12.4.3, quoted his result and the two-loop term, and this section derives the first and follows the series to four loops. Today the electron's `g` is the most precisely measured and most precisely predicted property of an elementary particle.

#### Form Factors and the Gordon Identity

Between on-shell spinors, the full vertex `−ieΓ^μ(p′, p)` for an electron going from `p` to `p′ = p + q` can contain only `γ^μ`, `(p + p′)^μ` and `q^μ`. The Ward identity forbids `q^μ`, and the **Gordon identity**

    ū(p′)γ^μu(p) = ū(p′)[(p + p′)^μ/(2m) + iσ^{μν}q_ν/(2m)]u(p),    σ^{μν} = (i/2)[γ^μ, γ^ν],

trades `(p + p′)^μ` for `σ^{μν}q_ν`. So

    Γ^μ = γ^μF₁(q²) + (iσ^{μν}q_ν/2m) F₂(q²),

with two **form factors**; at tree level `F₁ = 1`, `F₂ = 0`. The Gordon identity splits the Dirac current into a convection part, the current of a spinless charge, and a spin part, the magnetization current of a dipole. Applying it to the `γ^μF₁` term,

    Γ^μ = (p + p′)^μ F₁/(2m) + (iσ^{μν}q_ν/2m)(F₁ + F₂).

In a static magnetic field the spin term becomes, in the non-relativistic limit (`ū…u → 2mχ†…χ`), `−μ·B` with `μ = (e/m)(F₁(0) + F₂(0))S`. `F₁(0)` multiplies the coupling to a constant potential, which measures the charge, so `F₁(0) = 1` after renormalization at every order. Comparing with `μ = g(e/2m)S`,

    g = 2[F₁(0) + F₂(0)] = 2 + 2F₂(0),    a ≡ (g − 2)/2 = F₂(0).

**Example 11.19** (The Gordon identity). The program checks the identity with the course's `qft.dirac_spinor_u` (normalized to `ūu = 2m`) for four random pairs of on-shell momenta, all spin combinations and all components:

```text
--- Example 11.19: The Gordon identity
u-bar(p') gamma^mu u(p) vs u-bar(p')[(p + p')^mu + i sigma^{mu nu} q_nu]u(p)/2m:
  4 momentum pairs x 4 spin pairs x 4 components: max |difference| < 1e-13
```

The identity is exact on shell and fails off shell, since its proof uses `p̸u(p) = mu(p)` on both sides; that is why the form factors are defined between spinors.

#### Schwinger's α/2π

The one-loop correction is a photon exchanged across the vertex:

    ū(p′)δΓ^μu(p) = ∫d⁴k/(2π)⁴ (−ig_{νρ}/((k − p)² + iε)) ū(p′)(−ieγ^ν) (i(k̸′ + m)/(k′² − m²)) γ^μ (i(k̸ + m)/(k² − m²)) (−ieγ^ρ)u(p),

with `k′ = k + q`. The three-parameter identity of Example 11.13, with `x`, `y` for the electron propagators and `z` for the photon, merges the denominators; the shift `ℓ = k + yq − zp` completes the square with

    Δ = −xyq² + (1 − z)²m².

After the shift, symmetric integration and the Gordon identity, the long numerator sorts into a `γ^μ` part and a `σ^{μν}q_ν` part. The `γ^μ` part carries the ultraviolet logarithm, which cancels against wave-function renormalization, and an infrared divergence ([§11.4.2](#1142-infrared-divergences)). The `σ^{μν}q_ν` part already carries a power of external momentum, so its integrand has one power of `ℓ` fewer: `D = −1`, convergent. Its `ℓ` integral is `∝ 1/Δ`:

    F₂(q²) = (α/2π) ∫₀¹dx dy dz δ(x + y + z − 1) 2m²z(1 − z)/Δ.

At `q² = 0`, `Δ = (1 − z)²m²`, and the `x`, `y` integral at fixed `z` is the length `1 − z` of the line `x + y = 1 − z`:

    F₂(0) = (α/2π) ∫₀¹dz (1 − z)·2z(1 − z)/(1 − z)² = (α/π) ∫₀¹ z dz = α/2π.

This is Schwinger's result (Schwinger 1948), `a_e = α/2π = 0.0011614`. It converges because a magnetic moment measures the size of the electron's cloud of virtual photons, set by `1/m`, not what happens at short distances. At spacelike `q² = −Q²` the substitution `x = (1 − z)ξ` separates the parameters, `Δ = (1 − z)²[m² + ξ(1 − ξ)Q²]`, the `z` integral gives 1, and

    F₂(−Q²) = (α/2π) ∫₀¹dξ 1/(1 + ξ(1 − ξ)Q²/m²) = (α/2π)(2m²/(Q²β)) ln((β + 1)/(β − 1)),

with the same `β = √(1 + 4m²/Q²)` as in the vacuum polarization.

**Example 11.20** (Schwinger's form factor). The program evaluates the two-dimensional Feynman-parameter integral by quadrature and compares with the closed form at `Q/m = 0`, 1 and 10:

```text
--- Example 11.20: Schwinger's form factor
   Q/m    F2/(alpha/2pi): Feynman-parameter quadrature   closed form
    0.0         1.00000000                         1.00000000
    1.0         0.86081788                         0.86081788
   10.0         0.09070129                         0.09070129
  F2(0) = alpha/2pi = 0.0011614097
```

At `Q = 0` both give exactly 1 in units of `α/2π`. The form factor falls to 86% at `Q = m` and to 9% at `Q = 10m`: the anomalous moment is a long-distance property, and a probe that resolves distances below the Compton wavelength sees less of it (Exercise 11.16).

#### Four Loops Against Experiment

The QED series is written in powers of `α/π`:

    a_e = Σ Cₙ(α/π)ⁿ + (terms in m_e/m_μ, m_e/m_τ) + (hadronic, weak).

The mass-independent coefficients are `C₁ = ½` (Schwinger 1948); `C₂ = 197/144 + π²/12 − (π²/2)ln 2 + (3/4)ζ(3) = −0.328479`, from seven two-loop diagrams (Petermann 1957; Sommerfield 1957); `C₃ = 1.181241`, from 72 three-loop diagrams, known analytically (Laporta and Remiddi 1996); and `C₄ = −1.912246`, from 891 four-loop diagrams, computed numerically to over a thousand digits (Laporta 2017). The course provides `qft.electron_anomaly_c2` and the partial sums `qft.electron_anomaly_qed(order)`.

A heavier lepton enters first at two loops, as a vacuum-polarization loop on the vertex's internal photon. The dispersion relation of [§11.3.3](#1133-the-running-coupling) writes the dressed photon as a superposition of massive photons weighted by `R(s)`, and a photon of mass `M` gives `(α/π)∫₀¹dx x²(1 − x)/(x² + (1 − x)M²/m²)`. Combining the two integrals,

    a^{VP} = (α/π) ∫₀¹dx (1 − x) Π̂(−x²m²/(1 − x)),

with the loop's `Π̂` at the spacelike `Q² = x²m²/(1 − x)`. For a heavy loop the Uehling limit applies and gives `(α/π)(α/15π)(m²/M²)∫x²dx = (1/45)(m/M)²(α/π)²`, the course's `qft.electron_anomaly_heavy_vp`. A heavy particle decouples like `1/M²`.

**Example 11.21** (Four loops against experiment). The program prints the partial sums against the measured `a_e = 0.00115965218046` (Fan et al. 2023; CODATA 2022), checks `C₂` against its literature value, evaluates the muon insertion exactly and in its `1/45` limit, and forms the remainder:

```text
--- Example 11.21: Four loops against experiment
a_e through (alpha/pi)^n        minus measured (CODATA 2022)
  n = 1:   0.0011614097321      +1.758e-06
  n = 2:   0.0011596374270      -1.475e-08
  n = 3:   0.0011596522312      +5.078e-11
  n = 4:   0.0011596521756      -4.892e-12
C2 = 197/144 + pi^2/12 - (pi^2/2) ln 2 + (3/4) zeta(3) = -0.328478965579
muon loop in the electron's vertex, coefficient of (alpha/pi)^2:
  insertion integral 5.19738676e-07;  (1/45)(m_e/m_mu)^2 = 5.19780096e-07
mu and tau loops: 2.814e-12;  remainder 2.08e-12 = 1.8 ppb
```

The first three orders each gain about two digits; the fourth gains one, because by then mass-dependent terms dominate the residual. The exact muon insertion reproduces the literature coefficient `5.19738676 × 10⁻⁷`, and the `1/45` limit is within 0.01% of it. After four loops and the muon and tau insertions, theory and measurement differ by `2.08 × 10⁻¹²`, 1.8 parts per billion, the size of the hadronic and five-loop terms that this chapter does not compute.

CODATA's `α` is partly fitted to `a_e` itself, so this is a consistency check. The independent test takes `α` from atom recoil (a caesium or rubidium atom absorbing a photon measures `h/m_atom`), and then tests QED at a part in `10¹⁰`.

#### Exercises

**Exercise 11.15.** For the muon, the electron loop is a *light* insertion. Evaluate the insertion formula with `m = m_μ` and the electron loop, and compare with the leading terms `(1/3)ln(m_μ/m_e) − 25/36`. Why is the result so much larger than for the electron?

<details><summary>Answer</summary>

The integral gives `1.0942583(α/π)²`, the literature value. The leading terms give 1.0827551; the next, `(π²/4)(m_e/m_μ) = 0.0119`, brings it to 1.0947, and the rest is of order `(m_e/m_μ)² ln(m_μ/m_e)`. Between `m_e` and `m_μ` the coupling runs, as in [§11.3.3](#1133-the-running-coupling), and the muon's vertex samples the stronger short-distance coupling, hence the logarithm. Conversely a heavy particle of mass `M` affects `a_ℓ` as `(m_ℓ/M)²`, so the muon's anomaly is `(m_μ/m_e)² ≈ 43,000` times more sensitive to new heavy particles than the electron's.

</details>

**Exercise 11.16.** Show that for `Q ≫ m`, `F₂(−Q²) ≈ (α/π)(m²/Q²)ln(Q²/m²)`, and evaluate the ratio of the exact form factor to this form at `Q = 100m`.

<details><summary>Answer</summary>

For `τ = Q²/m² ≫ 1`, `β ≈ 1 + 2/τ`, so `(β + 1)/(β − 1) ≈ τ` and `F₂ ≈ (α/2π)(2/τ)ln τ`. The program finds the ratio 0.99982 at `Q = 100m`. The anomalous moment fades at short distances just as the Uehling term grows: both say that the cloud of virtual particles has a size of order `1/m`.

</details>

### 11.4.2 Infrared Divergences

Ultraviolet divergences come from large loop momenta. A second kind comes from photons of very low energy. Renormalization does not cure them; asking a question an experiment can answer does.

#### Soft Photons and the Bloch–Nordsieck Cancellation

With a massless photon, the vertex's `Δ = −xyq² + (1 − z)²m²` vanishes at `z = 1`, where the photon carries all the weight, and `F₁(q²)` diverges logarithmically there, from virtual photons of vanishing energy. A small photon mass `μ_γ` adds `zμ_γ²` to `Δ`, and for `−q² ≫ m²`

    dσ_virtual = dσ₀ [1 − (α/π) ln(−q²/m²) ln(−q²/μ_γ²) + …].

A photon mass is not physical, and neither is the elastic cross section (Bloch and Nordsieck 1937). A scattered electron can emit a photon too soft to detect, and every detector has a finite resolution `E_ℓ`. The rate for emitting such a photon diverges with the opposite sign,

    dσ_real(ω < E_ℓ) = dσ₀ (α/π) ln(−q²/m²) ln(E_ℓ²/μ_γ²),

and the measured sum is finite:

    dσ_obs = dσ₀ [1 − (α/π) ln(−q²/m²) ln(−q²/E_ℓ²) + …].

The cancellation is no accident. Soft emission from a charged line factorizes: the amplitude with an extra photon of momentum `k` is the one without it times `e(p′·ε/p′·k − p·ε/p·k)`, which depends only on the external momenta. Soft photons cannot resolve the collision, only that a charge changed velocity; virtual and real soft photons are governed by the same factor, and unitarity forces their divergences to cancel.

**Example 11.22** (The photon mass cancels). For an electron scattered with `−q² = (10 GeV)²` and resolution `E_ℓ = 1 GeV`, the program evaluates the leading-log virtual and real factors for three photon masses:

```text
--- Example 11.22: The photon mass cancels
electron, -q^2 = (10 GeV)^2, resolution E_l = 1 GeV; leading logs only
   mu_gamma [GeV]   virtual factor   real (soft) factor      sum
       1e-03        +0.154363        +0.634228       0.788591
       1e-06        -0.479865        +1.268456       0.788591
       1e-09        -1.114093        +1.902683       0.788591
```

Each piece depends strongly on `μ_γ` and becomes absurd as `μ_γ → 0`: the virtual factor turns negative and the soft "probability" exceeds one. Their sum, 0.788591, is the same for every photon mass. Like a census, the answer depends on where the city limits are drawn (the resolution), not on the map's grid (the regulator).

#### The Sudakov Double Logarithm

The observable correction is a *double logarithm*, first studied by Sudakov: one logarithm from soft photons (energies between `E_ℓ` and `Q`), the other from collinear ones (angles between `m/E` and 1). Both are large at high energy, and their product can make a correction of order `α` larger than one.

**Example 11.23** (The size of the Sudakov logarithm). The program evaluates the correction for three momentum transfers and resolutions, with its exponential:

```text
--- Example 11.23: The size of the Sudakov logarithm
   -q^2 [GeV^2]  E_l [GeV]   (alpha/pi) ln(-q^2/m^2) ln(-q^2/E_l^2)   exp(-that)
          100       1.0                0.2114                     0.8094
          100       0.1                0.4228                     0.6552
        10000       0.1                0.7820                     0.4575
```

At `−q² = 100 GeV²` and 1 GeV resolution the correction is 21%; at 100 MeV resolution, 42%; at `−q² = 10⁴ GeV²`, 78%. A first-order correction of 78% means perturbation theory in `α` has broken down for this observable, though `α` is small. The cure is to sum the double logarithms to all orders: for independent soft emissions the leading terms exponentiate (Yennie, Frautschi and Suura 1961), `1 − L → e^{−L}`, so the probability of no hard photon falls to 46%, not 22%. In every gauge theory, exclusive cross sections are suppressed at high energy; inclusive ones behave well.

#### Radiation from the Beams

In `e⁺e⁻` collisions the beams themselves radiate. Squaring the soft factor of the two beams and summing over polarizations, the probability for a photon of energy `ω` in the direction `n̂` is

    dP = (α/4π²) (dω/ω) dΩ [2p₁·p₂/((p₁·n)(p₂·n)) − m²/(p₁·n)² − m²/(p₂·n)²],    n = (1, n̂).

With beam energy `E` and velocity `v`, `p₁·n = E(1 − v cos θ)`, `p₂·n = E(1 + v cos θ)`, `p₁·p₂ = E²(1 + v²)`. The first term integrates to `2(1 + v²)·2π·(1/v)ln((1 + v)/(1 − v)) ≈ 8π ln(s/m²)`, since `(1 + v)/(1 − v) ≈ 4E²/m² = s/m²`; it comes from narrow cones of width `m/E` around the beams, the collinear logarithm. Each mass term gives `2π(m²/E²)·2/(1 − v²) = 4π`. So

    dP = β dω/ω,    β = (2α/π)[ln(s/m_e²) − 1],

the **radiator**, the emission probability per unit of `ln ω`, evaluated by `qft.isr_radiator`.

**Example 11.24** (Radiation from the beams). The program checks the radiator against numerical integration of the angular factor at the φ factory, the B factories and the Z pole:

```text
--- Example 11.24: Radiation from the beams
   sqrt(s) [GeV]   beta = (2 alpha/pi)[ln(s/m^2) - 1]   eikonal angular integral
        1.02              0.065958                        0.065958
       10.58              0.087692                        0.087692
       91.19              0.107705                        0.107705
```

Closed form and angular integral agree to six digits. The radiator grows only logarithmically, from 0.066 at 1 GeV to 0.108 at the Z, because the electron mass enters only through the collinear logarithm. Every measured `e⁺e⁻` cross section must be corrected for this initial-state radiation, which lowers the effective collision energy.

#### Exercises

**Exercise 11.17.** Compute the beam radiator `β` at `√s = 10.58 GeV`. Roughly what fraction of events radiate a photon with `1% < ω/E < 10%`?

<details><summary>Answer</summary>

`qft.isr_radiator(10.58)` gives `β = 0.0877`, and `P ≈ β∫dω/ω = β ln 10 = 0.202` over the decade: one event in five. This is a first-order estimate; Exercise 11.18 refines it.

</details>

**Exercise 11.18.** Summing independent soft emissions to all orders (to leading-log accuracy), the fraction `x` of the beam energy radiated has the distribution `βx^{β−1}dx`. Check its normalization, and compute the fraction of events with `0.01 < x < 0.1` at `√s = 10.58 GeV`. Why does it differ from the first-order estimate? What happens as the resolution goes to zero?

<details><summary>Answer</summary>

`∫₀¹βx^{β−1}dx = 1`. The fraction is `0.1^β − 0.01^β = 0.149`, against 0.202 at first order: with `β ln(1/0.01) = 0.40` not small, multiple emission matters, and the first-order formula ignores events whose radiated energy went elsewhere. A fraction `0.01^β = 0.668` radiates less than 1% in total. As the resolution `x → 0`, `x^β → 0`: the probability of radiating nothing at all vanishes. Every deflection of a charge emits infinitely many soft photons with finite total energy, so only cross sections inclusive of radiation below a resolution are physical. Classically, a sudden kick radiates a flat energy spectrum at low frequency, so the photon number per unit frequency goes as `1/ω`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- J. Schwinger, *On Quantum-Electrodynamics and the Magnetic Moment of the Electron*, Physical Review, 1948.
- E. A. Uehling, *Polarization Effects in the Positron Theory*, Physical Review, 1935.
- G. 't Hooft and M. Veltman, *Regularization and renormalization of gauge fields*, Nuclear Physics B, 1972.
- M. Gell-Mann and F. E. Low, *Quantum Electrodynamics at Small Distances*, Physical Review, 1954.
- F. Bloch and A. Nordsieck, *Note on the Radiation Field of the Electron*, Physical Review, 1937.
- D. R. Yennie, S. C. Frautschi and H. Suura, *The infrared divergence phenomena and high-energy processes*, Annals of Physics, 1961.
- S. Laporta, *High-precision calculation of the 4-loop contribution to the electron g-2 in QED*, Physics Letters B, 2017.
