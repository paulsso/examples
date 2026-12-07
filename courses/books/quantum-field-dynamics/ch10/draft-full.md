# Chapter 10 — Asymptotic Freedom and Running in QCD

The strong force is strong only at long distances. Probe a proton gently, at the scale of its own size, and its quarks and gluons are bound so tightly that no one has ever pulled a single quark free. Probe it hard, at momentum transfers of tens or hundreds of GeV, and the same quarks behave almost like free particles: they scatter off a virtual photon as if they were barely tied to anything. The bridge between those two faces is the running coupling `α_s(Q)`. It falls slowly, logarithmically, as the momentum `Q` grows, and rises as `Q` falls. That fall is *asymptotic freedom*. Gross and Wilczek (1973) and Politzer (1973) found it, and it is why quantum chromodynamics (QCD) could be accepted as the theory of the strong interaction: it is the one kind of four-dimensional field theory in which the coupling gets weaker at short distances.

This chapter brings together three earlier threads. The renormalization group of [Chapter 6](06-renormalization-group.md) supplies the equation for a running coupling, `μ dg/dμ = β(g)`, and the habit of reading it as a flow. The Lie algebra of [Chapter 9](09-gauge-theories.md) supplies the colour factors `C_A`, `C_F` and `T_F`, which are all the group theory the β function needs. The QED vacuum polarization of the quantum field theory book (§11.3) supplies the template: a loop of charged fermions screens charge, and so makes a coupling grow at short distances. QCD has the same fermion loops, and they screen too. What QCD has in addition is a gluon that itself carries colour. Its loop has the opposite sign and wins, as long as there are fewer than 16.5 quark flavours.

After this chapter you will be able to build the one-loop coefficient `β₀` from the colour factors and explain its sign in two ways, by counterterms and by the magnetic response of the vacuum; integrate the β function in closed form at one loop and numerically at up to four loops, through the charm and bottom thresholds; turn the dimensionless coupling into the scale `Λ_QCD` and explain why no order of perturbation theory can see it; set QCD's running beside QED's, which goes the other way; and say where the whole perturbative description fails, and why that failure belongs to the lattice of [Chapter 12](12-lattice-field-theory.md).

The conventions are those of [Chapter 9](09-gauge-theories.md): natural units `ħ = c = 1`, the Minkowski metric `(+, −, −, −)` and the weight `e^{iS}`. A running coupling is evaluated at a *spacelike* momentum transfer, `Q² = −q² > 0`, so `Q` is the size of a Euclidean momentum. Loop integrals are regulated in `d = 4 − ε` dimensions, the convention of [Chapter 5](05-phi4-renormalization.md) onward, in which the one-loop pole reads `2/ε`. The scheme is MS-bar, energies are in GeV, and `a = α_s/4π` is the expansion parameter. The course functions are in the Chapter 10 block of `qfd.py`, the notebook `notebooks/ch10-asymptotic-freedom.ipynb` draws the plots that this chapter describes in words, and the program `book/examples/ch10.py` prints and checks every number quoted below.

## 10.1 The QCD β Function

The β function of a gauge theory is a single series whose coefficients are numbers built from group theory. This sub chapter writes it down for QCD, fixes the conventions in which it is quoted, and then explains its first coefficient, whose sign decides everything else in the chapter.

### 10.1.1 QCD and Its Running Coupling

QCD is the SU(3) Yang–Mills theory of [Chapter 9](09-gauge-theories.md), coupled to quarks. This section names the ingredients, fixes the form of the flow equation, and shows that its coefficients are polynomials in three colour factors.

#### The Lagrangian and Its Colour Factors

Each quark flavour `q` (up, down, strange, charm, bottom, top) is a Dirac field with three colour components, a triplet `ψ_q` in the fundamental representation of SU(3). The gluon field `A^a_μ` has one component for each of the eight generators `T^a = λ^a/2`. In Minkowski signature,

    L_QCD = −¼ F^a_μν F^{aμν} + Σ_q ψ̄_q (iγ^μ D_μ − m_q) ψ_q,
    D_μ = ∂_μ − ig A^a_μ T^a,     F^a_μν = ∂_μA^a_ν − ∂_νA^a_μ + g f^{abc} A^b_μ A^c_ν,

plus the gauge-fixing and ghost terms of Chapter 9 when the theory is quantized. One coupling `g` sets the strength of every interaction: the quark–gluon vertex, the three-gluon vertex hidden in `F²` through the `f^{abc}` term, and the four-gluon vertex. That universality is gauge invariance at work. If the three couplings were different, the theory would not be invariant under local SU(3) rotations, and the unphysical gluon polarizations would no longer cancel. The strong *fine-structure constant* is `α_s = g²/4π`, the analogue of QED's `α = e²/4π`.

Every colour sum in a Feynman diagram reduces to three numbers, which Chapter 9 computed from the matrices. A quark that emits and reabsorbs a gluon picks up `Σ_a T^aT^a = C_F·1`. A gluon loop attached to a gluon line gives `Σ_{cd} f^{acd}f^{bcd} = C_A δ^{ab}`, the Casimir of the adjoint representation. A quark loop inserted in a gluon line gives `Tr(T^aT^b) = T_F δ^{ab}`. These play the role that the charge `Q_f²` plays in QED. They are the "colour charges" of the different loops, and the β function is assembled from them in the same way that a QED loop is assembled from `e²Q_f²`.

**Example 10.1** (Colour factors from the SU(3) matrices). The program builds the generators from `qfd.gell_mann_matrices`, the structure constants with `qfd.structure_constants`, the adjoint generators `(T_A^a)_{bc} = −i f^{abc}` with `qfd.adjoint_generators`, and reads off the Casimirs with `qfd.quadratic_casimir` and `qfd.dynkin_index`:

```text
--- Example 10.1: Colour factors from the SU(3) matrices
generators T^a = lambda^a/2: 8 gluons acting on 3 colours
C_F = 1.333333   C_A = 3.000000   T_F = 0.500000   T_A = 3.000000
sum_abc (f^abc)^2 = 24.000000 = C_A x (number of gluons)
```

The numbers are the exact rationals `C_F = (N² − 1)/2N = 4/3`, `C_A = N = 3` and `T_F = ½`, and the program checks each against the formula. The last line is a consistency test that ties two of them together: summing `f^{acd}f^{bcd} = C_A δ^{ab}` over `a = b` gives `C_A` times the number of gluons, `3 × 8 = 24`. For the adjoint representation the index `T_A` equals `C_A`, because the generators of the adjoint are built from the same `f^{abc}` that define `C_A`.

#### Conventions for the Running

Renormalize QCD in MS-bar at a scale `μ`. The renormalized coupling then depends on `μ`, and the dependence obeys

    μ² dα_s/dμ² = −β₀ α_s²/(4π) − β₁ α_s³/(4π)² − β₂ α_s⁴/(4π)³ − β₃ α_s⁵/(4π)⁴ − …

The cleanest way to write it uses `a = α_s/4π`, in which every coefficient appears without stray factors of `π`:

    da/d ln μ² = −β₀a² − β₁a³ − β₂a⁴ − β₃a⁵ − …,
    β₀ = (11 C_A − 4 T_F n_f)/3 = 11 − 2n_f/3,     β₁ = 102 − 38n_f/3.

Here `n_f` is the number of quark flavours light enough to take part at the scale `μ`. The two-loop coefficient is due to Caswell (1974) and Jones (1974). The three- and four-loop coefficients `β₂` and `β₃` were computed by Tarasov, Vladimirov and Zharkov (1980) and by van Ritbergen, Vermaseren and Larin (1997), and `qfd.qcd_beta_coefficients` returns all four. The module's docstring states the convention once and for all:

```python
#  β-function convention: with a = α_s/(4π),
#      da/d ln μ² = −β₀a² − β₁a³ − β₂a⁴ − β₃a⁵,
#  so that at one loop μ dα_s/dμ = −(β₀/2π) α_s².
```

Several other conventions are in use. Many texts write `μ dα_s/dμ` instead of `μ² dα_s/dμ²`, which doubles every coefficient, and some expand in `α_s/π` rather than `α_s/4π`, which divides `β_k` by `4^{k+1}`. Peskin and Schroeder write `β(g) = μ dg/dμ = −b₀g³/(16π²)` with `b₀ = β₀`. The physics is the same in every form. Only the bookkeeping changes, so it is worth translating any quoted coefficient into one convention before comparing.

Conventions aside, the first coefficient carries the physics. A positive `β₀` makes `α_s` decrease as `μ` increases. That is asymptotic freedom, and with six quarks `β₀ = 11 − 4 = 7`.

**Example 10.2** (The four coefficients and the rate of running at M_Z). With five active flavours, the case at the Z mass, the program prints the coefficients and converts each term into a contribution to `μ dα_s/dμ` at `α_s = 0.118`. It then compares their sum with the slope of the numerical four-loop solution `qfd.alpha_s_run`, taken by a central difference in `ln Q`:

```text
--- Example 10.2: The four coefficients and the rate of running at M_Z
n_f = 5:  beta0 = 7.6666667  beta1 = 38.666667  beta2 = 180.907407  beta3 = 4826.1563
mu d(alpha_s)/d mu at alpha_s = 0.118, term by term:
  -1.6990e-02  -8.0462e-04  -3.5350e-05  -8.8553e-06   total -0.017839
  slope of the four-loop solution alpha_s_run at M_Z: -0.017839
```

The coefficients are `β₀ = 23/3`, `β₁ = 116/3` and `β₂ = 9769/54`. The program checks the first three as exact fractions and `β₃` against the published decimal form of the four-loop result. The coefficients grow fast, but each comes with an extra power of `a = 0.118/4π = 0.0094`. At the Z mass the second term is 21 times smaller than the first and the third 23 times smaller again. The fourth is only 4 times smaller than the third, because `β₃/β₂ ≈ 27` almost cancels the factor `a`: the fast growth of the coefficients is already visible. One loop gives 95 % of the slope, two loops a further 4.5 %, and three and four loops together a quarter of a percent. The sum agrees with the slope of the integrated solution to all six printed digits, which is a check that `alpha_s_run` integrates the equation it claims to. The rate itself is small: a factor of `e` in `Q` lowers `α_s` by about 0.018.

#### The Coefficients from Group Theory

`β₀` is linear in the colour factors. The higher coefficients are polynomials of higher degree in them, and that is the most useful way to write them: the same formulas hold for any gauge group and any representation of the fermions, once `C_A`, `C_F` and `T_F` are known. The two-loop coefficient is

    β₁ = (34/3) C_A² − 4 C_F T_F n_f − (20/3) C_A T_F n_f,

and the three-loop coefficient is

    β₂ = (2857/54) C_A³ + 2 C_F² T_F n_f − (205/9) C_F C_A T_F n_f − (1415/27) C_A² T_F n_f
         + (44/9) C_F T_F² n_f² + (158/27) C_A T_F² n_f².

Each term has a diagrammatic origin you can read off. A term in `C_A²` comes from two-loop diagrams with only gluons and ghosts. A term in `C_F T_F n_f` has a quark loop (`T_F n_f`) with a gluon exchanged across it (`C_F`). A term in `T_F² n_f²` needs two separate quark loops. At `n_f = 0` only the pure-glue terms survive, and all four known coefficients of pure Yang–Mills theory are positive.

**Example 10.3** (β₁ and β₂ from the Casimirs; β₃ against the literature). The program evaluates both formulas with the exact rationals from Example 10.1 and compares them with the module's QCD-specific expressions `β₁ = 102 − 38n_f/3` and `β₂ = 2857/2 − 5033n_f/18 + 325n_f²/54`. It also checks the module's `β₃` against the decimal form `29242.964 − 6946.2896 n_f + 405.08904 n_f² + 1.4993141 n_f³` given by van Ritbergen, Vermaseren and Larin:

```text
--- Example 10.3: beta1 and beta2 from the Casimirs; beta3 against the literature
 n_f   beta1(Casimirs)  beta1(module)   beta2(Casimirs)  beta2(module)   beta3(module)
  3      64.000000       64.000000     643.833333      643.833333     12090.3781
  4      51.333333       51.333333     406.351852      406.351852      8035.1864
  5      38.666667       38.666667     180.907407      180.907407      4826.1563
  6      26.000000       26.000000     -32.500000      -32.500000      2472.2837
```

The two routes agree exactly, so the module's coefficients are the general group-theory formulas evaluated for SU(3). Notice that `β₂` turns negative at `n_f = 6`. Asymptotic freedom does not depend on that: it is decided by `β₀` alone, because at small enough `a` the `β₀a²` term dominates any finite number of higher terms. The higher coefficients decide how fast the coupling approaches zero, not whether it does.

#### Exercises

**Exercise 10.1.** Convert `da/d ln μ² = −Σ_k β_k a^{k+2}` into the form `μ dα_s/dμ = −Σ_k c_k β_k α_s^{k+2}` and find `c₀ … c₃`.

<details><summary>Answer</summary>

`α_s = 4πa` and `d/d ln μ = 2 d/d ln μ²`, so `μ dα_s/dμ = 8π da/d ln μ² = −8π Σ_k β_k α_s^{k+2}/(4π)^{k+2}`. Hence `c_k = 8π/(4π)^{k+2}`: `c₀ = 1/2π`, `c₁ = 1/8π²`, `c₂ = 1/32π³` and `c₃ = 1/128π⁴`. These are the factors the program used in Example 10.2.

</details>

**Exercise 10.2.** Suppose the generators were normalized to `Tr(T^aT^b) = δ^{ab}` instead of `½δ^{ab}`. What happens to `C_A`, `T_F`, `g`, `α_s` and `β₀`? Does the number of flavours at which asymptotic freedom is lost change?

<details><summary>Answer</summary>

The new generators are `T′ = √2 T`, so `C_A′ = 2C_A = 6` and `T_F′ = 1`. The covariant derivative contains `gT = g′T′`, so `g′ = g/√2` and `α_s′ = α_s/2`. The formula gives `β₀′ = (11·6 − 4n_f)/3 = 2β₀`, and then `μ dα_s′/dμ = ½ μ dα_s/dμ = −(β₀/4π)α_s² = −(β₀′/2π)α_s′²`: the same running, written in a rescaled coupling. The zero of `β₀′` is still at `n_f = 16.5`. Only ratios such as `C_A/T_F` are physical.

</details>

**Exercise 10.3.** Use the total slope of Example 10.2 to estimate `α_s(100 GeV)` by linear extrapolation from `M_Z`, and compare with `qfd.alpha_s_run(100, loops=4)`.

<details><summary>Answer</summary>

`ln(100/91.1876) = 0.0922`, so `α_s ≈ 0.118 − 0.017839 × 0.0922 = 0.11635`. The four-loop function gives 0.11638. The difference, `3 × 10⁻⁵`, is the curvature of `α_s(ln Q)` that a linear estimate leaves out. Over a short range the running really is that gentle.

</details>

### 10.1.2 Where the Sign Comes From

Why is `β₀` positive? The answer has two parts. The quarks contribute exactly what electrons contribute in QED, multiplied by a colour factor, and so they screen. The gluons contribute with the opposite sign and a larger weight. This section derives the quark part from QED, assembles the whole of `β₀` from the one-loop counterterms, and then gives a physical picture of the gluon part as a magnetic effect of the gluon's spin.

#### Quark Loops Screen

In QED a virtual electron–positron pair polarizes the vacuum around a charge (the quantum field theory book, §11.3.3). The pair cloud screens the charge seen from far away, and a probe that comes closer sees more of it. In the language of this chapter, one Dirac fermion of unit charge gives

    μ dα/dμ = +(2/3π) α²,    that is,    β₀^QED = −4/3 per unit-charge Dirac fermion,

in the `a = α/4π` convention. The negative `β₀` is the signature of screening.

A quark loop in a gluon line is the same diagram. The Dirac algebra and the momentum integral are identical. Only the vertex factors change: `−ieQ_fγ^μ` at each end becomes `igγ^μT^a`, and summing over the colours running round the loop gives `Tr(T^aT^b) = T_F δ^{ab}` where QED had `Q_f²`. So each quark flavour contributes `−(4/3)T_F` to `β₀`, which is `−2/3` for `T_F = ½`. This accounts for the `−2n_f/3` in `β₀ = 11 − 2n_f/3`. Quarks screen colour charge exactly as electrons screen electric charge. If quarks were the only charged fields, QCD would be QED with a colour factor, and its coupling would grow at short distances.

**Example 10.4** (A quark loop screens like an electron loop). The program takes the difference `qcd_beta0(4) − qcd_beta0(5)`, the change one flavour makes. It then compares two slopes of an inverse coupling against `ln Q`: the slope of `1/α` produced by the electron alone (from `qfd.qed_inverse_alpha_leptonic` at `Q = 10 MeV`, between the electron and muon masses), and the change in the slope of `1/α_s` when a sixth flavour is added (from `qfd.alpha_s_one_loop`):

```text
--- Example 10.4: A quark loop screens like an electron loop
one more flavour lowers beta0 by 0.666667 = (4/3) T_F
QED, one unit-charge Dirac fermion: beta0 = -4/3 = -1.333333
d(1/alpha)/d ln Q from the electron alone: -0.21220659
d(1/alpha_s)/d ln Q from one extra quark:  -0.10610330
```

The electron lowers the slope of `1/α` by `2/3π = 0.2122`, and one quark lowers that of `1/α_s` by `1/3π = 0.1061`, exactly half. The half is `T_F/Q_e² = ½`. Both slopes are negative: each fermion makes the inverse coupling fall, and so the coupling rise, at short distances. Fermion loops screen whatever the group.

#### Counterterms Assemble β₀

The gluon's contribution is harder, because a gluon couples to itself and because gauge fixing introduces ghosts. The cleanest route is the counterterm bookkeeping of [Chapter 5](05-phi4-renormalization.md), applied to the quark–gluon vertex. In terms of renormalized fields `ψ = Z₂^{−1/2}ψ_B` and `A = Z₃^{−1/2}A_B`, the bare vertex `g_B ψ̄_B A̸_B ψ_B` equals `Z₁F g μ^{ε/2} ψ̄A̸ψ`, where `Z₁F` is the vertex counterterm. The factor `μ^{ε/2}` keeps `g` dimensionless in `d = 4 − ε`. Therefore

    g_B = μ^{ε/2} Z_g g,      Z_g = Z₁F / (Z₂ Z₃^{1/2}).

At one loop each `Z` is `1 + z a (2/ε)` with a number `z`. The pole coefficients in a covariant gauge with parameter `ξ` (`ξ = 0` is Landau gauge, `ξ = 1` Feynman gauge) are

    z₂ = −C_F ξ,
    z₃ = (13/6 − ξ/2) C_A − (4/3) T_F n_f,
    z₁F = −[C_F ξ + C_A(3 + ξ)/4].

The quark self-energy gives `z₂`, the gluon self-energy (gluon, ghost and quark loops) gives `z₃`, and the two vertex diagrams give `z₁F`. In Feynman gauge these are the values Peskin and Schroeder derive in their Section 16.5. To one loop, `z_g = z₁F − z₂ − z₃/2`.

The β function follows from the fact that the bare coupling does not know about `μ`. Write `a_B = μ^ε Z_g² a` and take `d/d ln μ` of its logarithm at fixed `a_B`:

    0 = ε + (1/a + d ln Z_g²/da) da/d ln μ   ⇒   da/d ln μ = −εa / (1 + 4z_g a/ε) = −εa + 4z_g a² + O(a³/ε).

At `ε → 0` this leaves `da/d ln μ² = 2z_g a²`, so

    β₀ = −2 z_g.

This is the same logic as the φ⁴ case of Chapter 6. The bare coupling is the fixed physical input, the counterterm compensates the divergence, and the price of the compensation is a renormalized coupling that depends on the scale at which the compensation is made. Counterterms are the recalibration of an instrument whose zero drifts with the range it is set to. The β function is the rate of that drift.

**Example 10.5** (Counterterms assemble β₀ in any covariant gauge). With the colour factors as exact fractions, the program combines the three pole coefficients for `n_f = 5` in Landau gauge (`ξ = 0`), Feynman gauge (`ξ = 1`) and Yennie gauge (`ξ = 3`):

```text
--- Example 10.5: Counterterms assemble beta0 in any covariant gauge
pole coefficients z in Z = 1 + z a (2/eps), d = 4 - eps, n_f = 5:
  xi       Z_2       Z_3        Z_1F       Z_g = Z_1F/(Z_2 Z_3^(1/2))   beta0 = -2 x Z_g
  0           0      19/6       -9/4          -23/6                  23/3
  1        -4/3       5/3      -13/3          -23/6                  23/3
  3          -4      -4/3      -17/2          -23/6                  23/3
```

Every individual `Z` depends on the gauge. The quark wave-function renormalization even vanishes in Landau gauge and changes sign between gauges. The combination `Z_g` does not depend on the gauge, and it gives `β₀ = 23/3 = qcd_beta0(5)` every time. It has to: `g` determines physical cross sections, and those cannot depend on how the gauge was fixed. The cancellation of `ξ` is the Slavnov–Taylor identity, the non-Abelian Ward identity that follows from the BRST symmetry of Chapter 9, at work. In QED the stronger statement `Z₁ = Z₂` holds, so the charge is renormalized by the photon self-energy alone. In QCD `Z₁F ≠ Z₂`, because the vertex diagram in which the gluon attaches to a virtual gluon has no QED counterpart, and its `C_A` contributes to `β₀`. Set `C_A = 0` in the table and you get QED's `β₀ = −(4/3)T_F n_f` back.

#### Gluons Antiscreen: A Spin Effect

The counterterms give the right number but little intuition. A physical picture comes from treating the vacuum as a medium. A medium has a dielectric constant `ϵ` and a magnetic permeability `μ_m`. Lorentz invariance of the vacuum requires `ϵμ_m = 1`, because light must travel at speed 1 in it. Screening of charge means `ϵ > 1`, so a screening vacuum must be *diamagnetic*, `μ_m < 1`. An antiscreening vacuum is *paramagnetic*. So the sign of `β₀` can be found from the response of the vacuum to a background magnetic field instead of an electric one, and that response is easier to picture (Nielsen 1981).

A charged field in a magnetic field has two responses. Its orbital motion forms Landau levels and produces a diamagnetic response, the same for every spin. Its magnetic moment lines up with the field, producing a paramagnetic response proportional to the square of the spin projection, `(2s_z)²` for a particle with gyromagnetic ratio 2. Counted per charged field and per unit colour factor, the vacuum's response is

    (−1)^{2s} [ (2s)² − 1/3 ],

where `−1/3` is the diamagnetic (Landau) term, `(2s)²` the paramagnetic (Pauli) term, and `(−1)^{2s}` the minus sign of a fermion loop. For the gluon, spin 1 gives `4 − 1/3 = 11/3`, multiplied by `C_A`. For a Dirac quark, spin ½ gives `−(1 − 1/3) = −2/3` for each of its two Weyl components, so `−(4/3)T_F` per flavour. A complex scalar has only the diamagnetic `−1/3`, multiplied by its index `T_R`.

**Example 10.6** (Antiscreening as a spin effect). The program evaluates the two terms, multiplies by the colour factors of Example 10.1, and checks that the sum equals `qcd_beta0(n_f)` for every `n_f` from 0 to 6:

```text
--- Example 10.6: Antiscreening as a spin effect
per helicity pair: (-1)^(2s) [ (2 s)^2 - 1/3 ]   paramagnetic + diamagnetic
  gluon (s = 1):  +4.0000 -0.3333 = +3.666667   times C_A = +11.000000
  quark (s = 1/2): -(1.0000 -0.3333) = -0.666667   times 2 T_F per flavour = -0.666667
  scalar (s = 0):  -0.333333   times T_R per complex scalar
  gluon without its spin term: C_A x (-1/3) = -1.000000  (it would screen)
```

The `11` of `β₀ = 11 − 2n_f/3` splits as `12 − 1`. A charged spin-1 particle with no spin magnetism would screen, contributing `−1`, like any charged scalar. It is the gluon's magnetic moment, the `(2s_z)² = 4` aligning with the field, that turns the vacuum paramagnetic and the gluon contribution antiscreening. In this picture asymptotic freedom is a spin effect. The decomposition is clean in the background-field gauge, where the gluon's `11/3 = 4 − 1/3` appears directly. In a covariant gauge the same total arises from the gluon and ghost loops and the vertex corrections of Example 10.5, in a less transparent split.

The picture also explains why QED cannot be asymptotically free. Its only charged fields are fermions and, in extensions, scalars, and both screen. Antiscreening needs charged vector bosons, and a vector boson can carry the charge it responds to only when the gauge group is non-Abelian. Coleman and Gross (1973) showed that among renormalizable four-dimensional theories only non-Abelian gauge theories can be asymptotically free.

#### The Number 16.5

Every quark flavour subtracts `2/3` from `β₀ = 11`. Asymptotic freedom therefore survives only while

    n_f < 33/2 = 16.5.

For SU(N) with `n_f` flavours in the fundamental, `β₀ = (11N − 2n_f)/3`, and the bound is `n_f < 11N/2`. Nature has six quark flavours, so QCD is asymptotically free with room to spare. Only between the top mass and infinity do all six take part, and there `β₀ = 7`.

**Example 10.7** (Where asymptotic freedom is lost). The program finds the zero of `qfd.qcd_beta0` by root bracketing, and for SU(2) to SU(5) it computes `C_A` from the adjoint matrices built out of `qfd.sun_generators`, forming `n_f* = 11C_A/(4T_F)`:

```text
--- Example 10.7: Where asymptotic freedom is lost
QCD: beta0(n_f) = 0 at n_f = 16.500000; nature has 6, beta0(6) = 7.0000
  N   C_A (adjoint matrices)   T_F    n_f* = 11 C_A/(4 T_F)   11N/2
  2   2.000000                 0.500     11.0000               11.00
  3   3.000000                 0.500     16.5000               16.50
  4   4.000000                 0.500     22.0000               22.00
  5   5.000000                 0.500     27.5000               27.50
```

The limit grows linearly with `N` because the antiscreening grows with the number of gluon colours, `C_A = N`, while each quark's screening `T_F = ½` does not depend on `N`. The notebook plots `β₀` against `n_f` for SU(2), SU(3) and SU(4): three straight lines of slope `−2/3`, starting at `11N/3` and crossing zero at 11, 16.5 and 22.

#### Exercises

**Exercise 10.4.** For SU(N) with `n_f` fundamental Dirac flavours, find the `n_f` at which asymptotic freedom is lost. Evaluate it for SU(2) and SU(4).

<details><summary>Answer</summary>

`β₀ = (11N − 2n_f)/3 = 0` at `n_f = 11N/2`: 11 for SU(2) and 22 for SU(4). The program confirms both by root finding on `qcd_beta0(n_f, n_c=N)`.

</details>

**Exercise 10.5.** In `N = 4` supersymmetric Yang–Mills theory every field is in the adjoint: one gauge field, four Weyl fermions and six real scalars. Use the rules of Example 10.6 (a Weyl fermion counts half a Dirac fermion, a real scalar half a complex one) to find `β₀`. Then do the same for `N = 1` super Yang–Mills, which has one gauge field and one adjoint Weyl fermion.

<details><summary>Answer</summary>

In units of `C_A`: the gauge field gives `11/3`, each Weyl fermion `−2/3`, each real scalar `−1/6`. For `N = 4`: `11/3 − 4·(2/3) − 6·(1/6) = 0`. The one-loop β function vanishes, and in fact `N = 4` super Yang–Mills is finite to all orders. For `N = 1`: `11/3 − 2/3 = 3`, so `β₀ = 3C_A = 3N`.

</details>

**Exercise 10.6.** In which gauge does the one-loop quark wave-function counterterm vanish? Does that make it a better gauge for computing `β₀`?

<details><summary>Answer</summary>

`z₂ = −C_F ξ` vanishes in Landau gauge, `ξ = 0`. It does not matter for `β₀`: `Z_g` is gauge independent (Example 10.5), so any gauge gives the same answer, and a convenient gauge only moves the work between diagrams. Landau gauge is popular for other reasons. Its gluon propagator is transverse, and it is the gauge most lattice studies of gluon propagators fix.

</details>

## 10.2 Solving the Renormalization Group Equation

A β function is a local statement: it says how fast the coupling changes at one scale. To compare a measurement at the Z mass with one at the τ mass, the equation has to be integrated across a factor of 50 in energy. At one loop that integration has a closed form, which shows at once what "running" means. Beyond one loop the closed forms become implicit or disappear, and the module integrates numerically. This sub chapter does both, and then asks which parts of the β function are physics and which are conventions.

### 10.2.1 One-Loop Running

At one loop, with a fixed number of flavours, the flow equation can be solved with pencil and paper. The solution resums an infinite series of large logarithms, and it turns Chapter 6's ultraviolet Landau pole of φ⁴ theory inside out.

#### Integrating the Flow

Keep only `β₀`. The equation `μ dα_s/dμ = −(β₀/2π)α_s²` separates, because `d(1/α_s) = −dα_s/α_s²`:

    μ d(1/α_s)/dμ = β₀/2π    ⇒    1/α_s(Q) = 1/α_s(μ) + (β₀/2π) ln(Q/μ).

The *inverse* coupling is a straight line in `ln Q`, with slope `β₀/2π`. Positive `β₀` means that `1/α_s` grows with `Q`, so `α_s` shrinks. This linearity is the single most useful fact about running couplings. On a plot of `1/α` against `ln Q` every one-loop running coupling is a straight line, and the slopes of QED and QCD, compared in Sub chapter 10.4, are the whole story of screening against antiscreening.

The solution can be put in a form with no reference scale. Collect everything that does not depend on `Q` into one constant, written as `(β₀/2π) ln(1/Λ)`:

    1/α_s(Q) = (β₀/2π) ln(Q/Λ)    ⇔    α_s(Q) = 4π / (β₀ ln(Q²/Λ²)).

The pair `(α_s(μ), μ)` and the single number `Λ` carry the same information. Any point on the line fixes the line, because the slope is known. Section 10.4.1 takes up the meaning of `Λ`. For now it is a constant of integration.

The module has the closed form as `qfd.alpha_s_one_loop`:

```python
def alpha_s_one_loop(q, alpha_ref, q_ref, n_f):
    return 1.0 / (1.0 / alpha_ref + qcd_beta0(n_f) / (2 * np.pi) * np.log(np.asarray(q) / q_ref))
```

and the general integrator `qfd.alpha_s_run`, which solves the differential equation numerically in `ln μ²` with an eighth-order Runge–Kutta method (DOP853) at a relative tolerance of `10⁻¹²`. At one loop and fixed `n_f` the two must agree.

**Example 10.8** (One-loop α_s at the bottom mass). Run from `α_s(M_Z) = 0.118` down to `m_b = 4.18 GeV` with five flavours. By hand, `1/α_s(m_b) = 1/0.118 − (23/6π) ln(91.1876/4.18)`:

```text
--- Example 10.8: One-loop alpha_s at the bottom mass
1/alpha_s(M_Z) = 8.474576;  ln(M_Z/m_b) = 3.082608;  (beta0/2pi) ln = 3.761361
1/alpha_s(m_b) = 4.713216  ->  alpha_s(m_b) = 0.212169
alpha_s_one_loop: 0.212169   alpha_s_run(loops=1): 0.212169
```

Over a factor of 22 in energy, `ln(M_Z/m_b) = 3.08`, the inverse coupling falls from 8.47 to 4.71 and the coupling almost doubles, from 0.118 to 0.212. The hand calculation, the closed-form function and the numerical integrator agree to the six printed digits, and the program checks the integrator to `10⁻¹⁰`. A factor of 22 in `Q` is modest. Hadron colliders reach a few TeV and B-meson decays happen at a few GeV, and `α_s` changes by a factor of two between them.

#### Leading Logarithms Resummed

Why bother with the differential equation at all? Fixed-order perturbation theory could compute the effective coupling at `Q` directly in terms of `α_s(M_Z)`. The one-loop result would be

    α_s(Q) ≈ α₀ − (β₀/2π) α₀² ln(Q/M_Z),     α₀ = α_s(M_Z).

The correction is small only if `(β₀/2π) α₀ |ln(Q/M_Z)| ≪ 1`. At `m_b` that product is 0.44, which is not small at all. Each further order in fixed-order perturbation theory brings a further power of `α₀ ln`, and the *leading logarithms* `α₀ⁿ⁺¹ lnⁿ` all have to be kept. The one-loop solution does exactly that. Write `x = (β₀/2π) α₀ ln(Q/M_Z)`:

    α_s(Q) = α₀/(1 + x) = α₀ (1 − x + x² − x³ + …).

It is a geometric series of leading logarithms, summed in closed form. This is the *RG improvement* of Chapter 6 again. A large logarithm in a fixed-order result is traded for a coupling evaluated at the physical scale, and the trade sums the logarithms to all orders. A zoom lens is a good picture. Fixed-order perturbation theory takes a photograph at one focal length and tries to extrapolate the picture at another, while the RG turns the zoom ring continuously, refocusing at every step.

**Example 10.9** (Leading logarithms summed). The program prints the partial sums of the series at `Q = m_b`:

```text
--- Example 10.9: Leading logarithms summed
x = (beta0/2pi) alpha_s(M_Z) ln(m_b/M_Z) = -0.443841
  terms kept   alpha_s(m_b) = alpha0 (1 - x + x^2 - ...)
  1            0.118000
  2            0.170373
  3            0.193619
  4            0.203936
  5            0.208515
  6            0.210547
  7            0.211449
  8            0.211850
  all (resummed) 0.212169
```

Because `x` is negative (running down), all terms are positive and the series creeps upward. Fixed order at one loop, the second row, gives 0.170, which is 20 % below the answer. Eight terms are needed to come within 0.2 %. The sum converges only for `|x| < 1`. Running down with five flavours, that means `Q` above `M_Z e^{−2π/(β₀α₀)} = 87.8 MeV`. Below that point the closed form `α₀/(1 + x)` is still a formula, but the series it sums no longer converges. That point is `Λ`, and Section 10.4.1 shows that it is where the one-loop coupling blows up.

#### Asymptotic Freedom in Numbers

Running upward, `x` is positive, the series alternates, and the coupling falls. It falls slowly: `1/α_s` grows only like `ln Q`. The top quark, at `m_t = 172.5 GeV`, adds a sixth flavour, and above it `β₀ = 7`.

**Example 10.10** (Asymptotic freedom in numbers). The program runs `α_s` upward at one loop through the top threshold to 1 TeV, 10 TeV, `10¹⁶ GeV` and the Planck mass, `1.22089 × 10¹⁹ GeV`, checking each value against the two-segment closed form. It also compares with the φ⁴ Landau pole of Chapter 6:

```text
--- Example 10.10: Asymptotic freedom in numbers
  Q (GeV)      alpha_s, one loop   1/alpha_s
  9.1188e+01   0.118000            8.4746
  1.0000e+03   0.089204            11.2103
  1.0000e+04   0.072592            13.7755
  1.0000e+16   0.022442            44.5588
  1.2209e+19   0.019056            52.4770
phi^4 with lambda0 = 1 reaches its Landau pole after ln(mu/mu0) = 52.64
QCD over the same span from M_Z: alpha_s = 0.014899 (n_f = 6)
```

Seventeen orders of magnitude in energy reduce `α_s` by a factor of six, from 0.118 to 0.019. Freedom is approached, never reached: `α_s` would vanish only at infinite `Q`. This logarithmic slowness is typical of a *marginal* coupling in Chapter 6's classification, one with mass dimension zero, whose flow is driven by loops rather than by power counting. The comparison with φ⁴ theory shows the reversal. For `λφ⁴/4!` the one-loop coefficient `3/16π²` is positive, so the coupling *grows* toward the ultraviolet. Starting from `λ₀ = 1`, it diverges after `ln(μ/μ₀) = 16π²/3 = 52.64`. Over the same span QCD's coupling, run with six flavours from `M_Z` for simplicity, has dropped to 0.0149. The equation is the same, `dg/dt = −bg²`. Only the sign of `b` differs, and the sign moves the pole from the ultraviolet, where it threatens the consistency of the theory, to the infrared, where Section 10.4.3 shows it to be an artifact of perturbation theory.

#### Exercises

**Exercise 10.7.** Derive the one-loop solution from the differential equation, and show that `Λ = μ exp(−2π/(β₀α_s(μ)))` gives the same value at every `μ`.

<details><summary>Answer</summary>

`d(1/α_s)/d ln μ = −α_s^{−2} dα_s/d ln μ = β₀/2π`, so `1/α_s` is linear in `ln μ`. Then `ln Λ = ln μ − 2π/(β₀α_s(μ))`, and `d ln Λ/d ln μ = 1 − (2π/β₀) d(1/α_s)/d ln μ = 1 − 1 = 0`.

</details>

**Exercise 10.8.** At one loop, at what scale has `α_s` fallen to half its `M_Z` value? Take `β₀ = 23/3` up to `m_t` and `β₀ = 7` above.

<details><summary>Answer</summary>

`1/α_s` must rise by `1/0.118 = 8.475`. The five-flavour segment to `m_t` supplies `(23/6π) ln(172.5/91.19) = 0.778`, and the rest needs `ln(Q/m_t) = 7.697/(7/2π) = 6.908`, so `Q = 1.7264 × 10⁵ GeV`, about 170 TeV. Halving the coupling takes more than three orders of magnitude in energy, as the program confirms by root finding on `alpha_s_run`.

</details>

**Exercise 10.9.** In Chapter 6, a relevant coupling changes like a power of the scale. Why does `α_s` change only logarithmically?

<details><summary>Answer</summary>

`g` is dimensionless in four dimensions, a marginal coupling, so the classical scaling `b^{[g]}` with `[g] = 0` does nothing. Only the loop term `−β₀g³/16π²` moves it, and a flow of the form `dg/dt ∝ g³` gives `1/g² ∝ t = ln μ`. A power law would need a nonzero mass dimension.

</details>

### 10.2.2 Two Loops and Beyond

Two-loop running still has an exact, if implicit, solution. Beyond that the module integrates numerically. This section checks the two-loop solution, finds out which coefficients are conventions and which are physics, and measures how large each term of the series is in practice.

#### The Two-Loop Equation and Its Exact Solution

With `t = ln μ²` the two-loop equation `da/dt = −β₀a² − β₁a³` again separates:

    dt = −da / (a²(β₀ + β₁a)).

Partial fractions split the integrand as

    1/(a²(β₀ + β₁a)) = 1/(β₀a²) − β₁/(β₀²a) + β₁²/(β₀²(β₀ + β₁a)),

and integrating term by term gives

    ln(μ²/μ₀²) = G(a) − G(a₀),      G(a) = 1/(β₀a) + (β₁/β₀²) ln(a/(β₀ + β₁a)).

`G` is monotonic in `a`, so the equation can be solved for `a` at any `μ` by root finding. The program uses `brentq`. For small `a`, `G ≈ 1/(β₀a) + (β₁/β₀²) ln(a/β₀)`. The first term is the one-loop solution. The second is a logarithm of the coupling itself, a correction of relative size `β₁a/β₀ · ln(1/a)`. For `n_f = 5`, `β₁/β₀ = 5.04`, so the two-loop term moves faster than a naive power counting in `a` suggests.

**Example 10.11** (Two loops at the bottom mass). The program compares the two-loop `alpha_s_run` with the implicit solution:

```text
--- Example 10.11: Two loops at the bottom mass
alpha_s(m_b): two-loop ODE 0.22358181   exact implicit solution 0.22358181
two loops minus one loop: +0.011412  (5.38 %)
```

The two agree to all eight digits printed. The program checks them to `10⁻¹⁰`. Two-loop running gives a coupling 5.4 % larger at `m_b`. Since `β₁ > 0`, the second term adds to the first: it makes the coupling grow faster toward the infrared. A 5 % change matters, because `α_s(m_b)` is measured to a few percent.

#### What Is Universal: Changes of Scheme

A renormalized coupling is a definition. A different subtraction rule (MS instead of MS-bar, or a momentum-subtraction scheme like Chapter 5's MOM) defines a different coupling `a′`. In a massless theory, two such couplings at the same scale are related by a power series, `a′ = a + c₁a² + c₂a³ + …`, with constant `c_k`. The new coupling obeys its own β function `da′/dt = (da′/da)(da/dt)`. Expand, substitute `a = a′ − c₁a′² + (2c₁² − c₂)a′³ + …`, and collect powers of `a′`:

    β₀′ = β₀,      β₁′ = β₁,      β₂′ = β₂ − c₁β₁ + (c₂ − c₁²)β₀.

The first two coefficients are the same in every scheme. Every higher coefficient depends on the scheme. There even exist schemes, first used by 't Hooft, in which `β₂′ = β₃′ = … = 0`, so that the two-loop equation is exact. The reason for the universality is simple. `β₀` is the coefficient of the leading logarithm, which a finite redefinition cannot touch. `β₁` survives because the `c₁` shifts it receives from `da′/da` and from re-expressing `a²` in terms of `a′` cancel exactly. That cancellation does not happen at the next order.

**Example 10.12** (A change of scheme leaves β₀ and β₁ alone). The program composes truncated power series with exact fractions. It inverts `a′(a) = a + 2a² − 3a³`, multiplies `da′/da` by the five-flavour β function, substitutes, and reads off the new coefficients:

```text
--- Example 10.12: A change of scheme leaves beta0 and beta1 alone
a' = a + 2 a^2 + (-3) a^3,  n_f = 5
  beta0' = 23/3   beta1' = 116/3   beta2' = 2695/54 = 49.907407
  beta2 - c1 beta1 + (c2 - c1^2) beta0 = 2695/54 = 49.907407
```

`β₀` and `β₁` come through unchanged, and `β₂` drops from 180.9 to 49.9, exactly as the formula predicts. With a different choice of `c₁` and `c₂` it could be made zero or negative. The lesson concerns which numbers to compare: the two-loop coefficients are unambiguous, while `β₂` and `β₃` are meaningful only together with the scheme in which they were computed, here MS-bar. Within MS-bar they do not depend on the gauge parameter, for the reason Example 10.5 showed at one loop: `Z_g` does not.

#### How Large Is Each Term?

The four known coefficients grow quickly with the loop order: `β₃/β₀` is 630 for five flavours. What decides whether the series is useful is the product `β_k a^k`, compared with `β₀`. That product depends on where the coupling is evaluated.

**Example 10.13** (How large is each term of the β function?). The program evaluates the ratios `β_k a^k/β₀` with the four-loop coupling at the Z mass, the τ mass and 1 GeV, using the number of flavours active at each:

```text
--- Example 10.13: How large is each term of the beta function?
  scale    n_f  alpha_s(4 loop)  beta1 a/beta0  beta2 a^2/beta0  beta3 a^3/beta0
  M_Z      5    0.1180           0.0474         0.0021           0.0005
  m_tau    4    0.3191           0.1564         0.0314           0.0158
  1 GeV    3    0.4730           0.2677         0.1014           0.0716
```

At the Z mass the series is excellent. The two-loop term is a 5 % correction to the one-loop term and the four-loop term a 0.05 % one. At the τ mass the two-loop term is 16 % and the four-loop term still 1.6 %. At 1 GeV the two-loop term is 27 % of the one-loop term, and the three- and four-loop terms are 10 % and 7 %: the last step shrinks the term by a factor of only 1.4. A series whose terms decrease that slowly gives no reliable estimate of what the unknown fifth term will do. This is the quantitative content of "perturbation theory degrades at low `Q`". Sub chapter 10.3 shows what it does to the running coupling itself.

#### Exercises

**Exercise 10.10.** Show that `β₁` changes sign at `n_f = 153/19`. For `n_f` just below 16.5 the two-loop β function then has an infrared fixed point `α* = −4πβ₀/β₁` (Banks and Zaks 1982). Evaluate it for `n_f = 16` and for `n_f = 15`.

<details><summary>Answer</summary>

`102 − 38n_f/3 = 0` at `n_f = 306/38 = 153/19 = 8.0526`. At `n_f = 16`, `β₀ = 1/3` and `β₁ = −302/3`, so `α* = 4π/302 = 0.04161`: running toward the infrared, the coupling stops at this value instead of growing, and the theory becomes a weakly coupled conformal theory at long distances. At `n_f = 15`, `β₀ = 1` and `β₁ = −88`, so `α* = 4π/88 = 0.1428`. The fixed point is stronger, and less trustworthy at two loops, the further `n_f` is from 16.5.

</details>

**Exercise 10.11.** Verify the partial-fraction decomposition used for the two-loop solution, and show that `G′(a) = −1/(a²(β₀ + β₁a))`.

<details><summary>Answer</summary>

Put the three fractions over the common denominator `β₀²a²(β₀ + β₁a)`. The numerator is `β₀(β₀ + β₁a) − β₁a(β₀ + β₁a) + β₁²a² = β₀²`, as required. Differentiating `G`: `−1/(β₀a²) + (β₁/β₀²)(1/a − β₁/(β₀ + β₁a)) = −1/(β₀a²) + β₁/(β₀a(β₀ + β₁a))`. Over a common denominator this is `−1/(a²(β₀ + β₁a))`.

</details>

**Exercise 10.12.** MS subtracts the pole `2/ε` alone; MS-bar subtracts `2/ε − γ_E + ln 4π`. At one loop this makes `a_MS-bar = a_MS + c₁a²` with `c₁ = β₀(ln 4π − γ_E)`. Show that a scheme change `a′ = a + c₁a²` multiplies `Λ` by `exp(c₁/2β₀)`, and evaluate `Λ_MS-bar/Λ_MS`.

<details><summary>Answer</summary>

`1/a′ = 1/a − c₁ + O(a)`, and `1/a = β₀ ln(μ²/Λ²)`. So `1/a′ = β₀ ln(μ²/Λ²) − c₁ = β₀ ln(μ²/Λ′²)` with `ln(Λ′²/Λ²) = c₁/β₀`. Hence `Λ_MS-bar/Λ_MS = exp((ln 4π − γ_E)/2) = √(4π e^{−γ_E}) = 2.6562`. A value of Λ quoted without its scheme is meaningless.

</details>

## 10.3 Running Through the Quark Thresholds

The six quarks have masses from a few MeV to 172 GeV, so the number of flavours that take part in the running changes along the way. This sub chapter explains how the running is joined across a quark mass, and then runs `α_s` from the Z mass down to 1 GeV and compares the result with the coupling measured in τ decays.

### 10.3.1 Decoupling

A quark much heavier than the momentum flowing through a diagram cannot be produced, even virtually, for long. Its effects should fade, and the β function should forget it. In MS-bar they do not fade by themselves, and decoupling has to be put in by hand.

#### Heavy Quarks Fall Out

Appelquist and Carazzone (1975) showed that in a physical, momentum-dependent scheme a particle of mass `m` decouples at momenta `Q ≪ m`: its loops contribute only corrections suppressed by powers of `Q/m`. The quark loop of [§10.1.2](10-asymptotic-freedom.md#1012-where-the-sign-comes-from) shows this directly. Its vacuum polarization depends on `ln(Q²/m²)` for `Q ≫ m`, and so screens. For `Q ≪ m` it tends to a constant, which is absorbed into the coupling, plus terms of order `Q²/m²`. The heavy quark's virtual pairs live for a time of order `1/m` and spread only that far. A probe whose resolution `1/Q` is much coarser sees their screening as a fixed part of the charge, not as a running one: the quark is present, but it no longer makes the coupling run.

MS-bar is a *mass-independent* scheme. Its counterterms subtract only the `2/ε` poles, which do not know about masses, so its β function counts every quark at every scale. Used naively below a heavy-quark mass, MS-bar would keep that quark in `β₀` and leave large logarithms `ln(μ/m)` in the amplitudes, which spoil perturbation theory just as the logarithms of Example 10.9 did. The cure is an *effective theory*. Below `m_q`, integrate the heavy quark out and describe the physics by QCD with `n_f − 1` flavours, with its own coupling `α_s^{(n_f−1)}`. The two couplings are matched at a scale near `m_q`. At one loop the matching condition is

    α_s^{(n_f−1)}(μ) = α_s^{(n_f)}(μ) [1 − (α_s/6π) ln(μ²/m_q²)],

which makes `α_s` continuous at `μ = m_q`. Its slope changes there, because `β₀` changes by `2/3`. The running is a chain of segments, one per flavour number, each a straight line in `1/α_s` against `ln Q` at one loop, joined without a jump. This is the same coarse-graining logic as Wilson's picture in Chapter 6. Degrees of freedom heavier than the resolution are integrated out, and their effect is folded into the couplings of the theory that remains.

`qfd.n_flavours` implements the rule. It counts the quarks lighter than `Q`, with thresholds at the MS-bar masses `m_c(m_c) = 1.27 GeV` and `m_b(m_b) = 4.18 GeV` and the top mass 172.5 GeV:

```python
def n_flavours(q):
    return 3 + (q >= M_CHARM_GEV) + (q >= M_BOTTOM_GEV) + (q >= M_TOP_GEV)
```

`alpha_s_run` integrates each segment separately with its own `n_f`, carrying `α_s` across each boundary unchanged.

**Example 10.14** (The slope of 1/α_s changes at each threshold). The program differentiates `1/α_s` with respect to `ln Q` at one loop, at points on either side of each threshold, and compares with `β₀/2π` for the active `n_f`:

```text
--- Example 10.14: The slope of 1/alpha_s changes at each threshold
  Q (GeV)  n_f   d(1/alpha_s)/d ln Q (one loop)   beta0/2pi
    1.0000  3     1.432394                         1.432394
    1.2000  3     1.432394                         1.432394
    1.4000  4     1.326291                         1.326291
    4.0000  4     1.326291                         1.326291
    4.4000  5     1.220188                         1.220188
   91.1876  5     1.220188                         1.220188
  180.0000  6     1.114085                         1.114085
alpha_s just below and above m_b: 0.21216937  0.21216937
```

The slope steps down by `1/3π = 0.1061` at each threshold as a flavour joins in, from `9/2π` with three flavours to `7/2π` with six. The coupling itself is continuous to all eight digits at `m_b`. On a plot of `1/α_s` against `ln Q`, the running is a broken line with kinks at 1.27, 4.18 and 172.5 GeV. Each added flavour screens a little more, so the line is less steep above each kink: the coupling falls more slowly at high energy than it would have with only three flavours.

#### Matching Beyond One Loop

At higher orders the matching relation has a constant term, and the coupling jumps at the threshold even when `μ = m_q`. With the threshold at the MS-bar mass `m_q(m_q)`, the first such term is of relative size `(11/72)(α_s/π)²`. It appears at the same order as three-loop running. `alpha_s_run` neglects it, and the module's docstring says so. Two questions remain: whether the neglect matters, and why the threshold may be placed at `m_q` at all.

The second question has a short answer. The choice of matching scale is free. Moving it from `m_q` to `2m_q` changes the coupling below by terms of order `α_s² ln 2`, which a consistent higher-order matching would cancel. Choosing `μ = m_q` makes the logarithm in the one-loop relation vanish and leaves only a small constant at the next order. Choosing it far from `m_q` would reintroduce the large logarithms that the effective theory was built to remove.

**Example 10.15** (The size of the neglected matching step). The program evaluates the step with the four-loop couplings at the two thresholds:

```text
--- Example 10.15: The size of the neglected matching step
  threshold  alpha_s (4 loops)   step (11/72)(alpha_s/pi)^2
  m_b        0.2246              0.078 %
  m_c        0.3868              0.232 %
```

The step is 0.08 % at the bottom threshold and 0.2 % at the charm threshold, as the module states. That is smaller than the 1 % difference between three- and four-loop running at `m_c` in the next example, and much smaller than the spread of the τ-decay determinations. A program aiming at the precision of the Particle Data Group's average (Navas et al. 2024) would include the matching at the same loop order as the running. For this chapter's purpose, which is to show how the loop orders behave, a continuous coupling is accurate enough.

#### Exercises

**Exercise 10.13.** At one loop `α_s` is continuous at `m_b`. Show that this relates the Λ parameters of the two effective theories by `Λ⁽⁴⁾ = m_b (Λ⁽⁵⁾/m_b)^{β₀⁽⁵⁾/β₀⁽⁴⁾}`, and evaluate `Λ⁽⁴⁾` from `Λ⁽⁵⁾ = 87.8 MeV`.

<details><summary>Answer</summary>

Continuity gives `(β₀⁽⁵⁾/2π) ln(m_b/Λ⁽⁵⁾) = (β₀⁽⁴⁾/2π) ln(m_b/Λ⁽⁴⁾)`, so `ln(Λ⁽⁴⁾/m_b) = (β₀⁽⁵⁾/β₀⁽⁴⁾) ln(Λ⁽⁵⁾/m_b)`. With `β₀⁽⁵⁾/β₀⁽⁴⁾ = 23/25` this gives `Λ⁽⁴⁾ = 119.6 MeV`, which Example 10.21 confirms. Each effective theory has its own Λ, and removing a flavour raises it.

</details>

**Exercise 10.14.** Why is it not a contradiction that MS-bar counts a heavy quark in the β function at all scales, while physics at `Q ≪ m_q` cannot depend on the quark?

<details><summary>Answer</summary>

The coupling is not an observable. In full six-flavour MS-bar the heavy quark does enter `β₀`, but its effect on low-energy amplitudes is cancelled by explicit `ln(μ/m_q)` terms in those amplitudes. The physics is right but the perturbative series is badly behaved, because those logarithms are large. Integrating the quark out moves its effects into the matching, after which no large logarithm appears anywhere.

</details>

### 10.3.2 From M_Z to the τ Mass

Now everything comes together. Starting from `α_s(M_Z) = 0.118`, the coupling is run down through `m_b` and `m_c` at one, two, three and four loops, and compared with the value measured at the τ mass.

#### The Four-Loop Table

The τ lepton, with `m_τ = 1.7768 GeV`, is light enough to decay into hadrons and heavy enough for the decay to be computed in perturbative QCD. Its hadronic width, normalized to the leptonic one, is the low-energy measurement of `α_s` with the longest lever arm against the Z-pole measurements. Between the two lie the bottom threshold and nearly two orders of magnitude in energy.

**Example 10.16** (α_s from M_Z to 1 GeV at one to four loops). `alpha_s_run` integrates each truncation of the β function from `M_Z` down through the thresholds. The program checks the one-loop column against the segment-by-segment closed form and the two-loop column against the implicit solution of [§10.2.2](10-asymptotic-freedom.md#1022-two-loops-and-beyond), at every scale:

```text
--- Example 10.16: alpha_s from M_Z to 1 GeV at one to four loops
  Q        Q/GeV     1-loop   2-loop   3-loop   4-loop
  M_Z       91.1876  0.1180   0.1180   0.1180   0.1180
  m_b        4.1800  0.2122   0.2236   0.2243   0.2246
  m_tau      1.7768  0.2794   0.3133   0.3174   0.3191
  m_c        1.2700  0.3192   0.3743   0.3828   0.3868
  1 GeV      1.0000  0.3583   0.4444   0.4627   0.4730
```

Read the table down a column and the coupling grows toward the infrared, faster and faster. Read it across a row and each loop order adds to the coupling, because at this `n_f` all four `β_k` are positive, so every term pushes `α_s` up as `Q` falls. The increments shrink at high `Q` and stop shrinking at low `Q`. At `m_b` the columns differ in the third decimal, from 0.2122 to 0.2246. At 1 GeV they range from 0.358 to 0.473.

#### Against τ Decays

The τ hadronic width gives `α_s(m_τ) ≈ 0.31–0.33`. The analyses reviewed by the Particle Data Group (Navas et al. 2024), and the analysis of the ALEPH spectral functions by Davier et al. (2014), fall in that range. The spread comes mainly from how the perturbative series of the τ width itself is summed, not from the experimental data.

**Example 10.17** (Against the τ-decay determinations). The program splits the four-loop value at `m_τ` into its pieces:

```text
--- Example 10.17: Against the tau-decay determinations
alpha_s(m_tau): one loop 0.2794, two loops add +0.0339, loops 3 + 4 add +0.0058, four loops 0.3191
one loop is 12.4 % below four loops; tau decays: 0.31 - 0.33
```

The four-loop coupling, 0.319, lands inside the measured range. The one-loop coupling, 0.279, falls 12 % short and outside it. Two loops recover most of the difference. One-loop running is not enough at this level of precision, because the two-loop term of the β function is suppressed only by `β₁α_s/(4πβ₀)`, which is 16 % at the τ mass (Example 10.13). The agreement is a test of QCD. A single parameter fixed at the Z mass, run by a β function computed from Feynman diagrams, predicts a coupling measured in a completely different process at an energy 50 times lower.

#### The Lever Arm

The agreement can be turned around. A precise low-energy measurement fixes `α_s(M_Z)` precisely, because running *up* compresses differences. At one loop the closed form gives the sensitivity exactly. Differentiating `1/α_s(Q) = 1/α_ref + const` gives `dα_s(Q)/α_s(Q)² = dα_ref/α_ref²`, so

    dα_s(Q)/dα_s(M_Z) = (α_s(Q)/α_s(M_Z))².

A coupling that has grown by a factor of 2.4 has had its uncertainty magnified by 5.6.

**Example 10.18** (The lever arm between M_Z and m_τ). The program runs three starting values and differentiates numerically:

```text
--- Example 10.18: The lever arm between M_Z and m_tau
  alpha_s(M_Z)   alpha_s(m_tau), 4 loops   1 loop
  0.117          0.3111                    0.2739
  0.118          0.3191                    0.2794
  0.119          0.3274                    0.2851
d alpha_s(m_tau) / d alpha_s(M_Z): four loops 8.165, one loop 5.609, (alpha(m_tau)/alpha(M_Z))^2 at one loop 5.608
```

At one loop the numerical derivative matches the squared ratio, 5.61. At four loops the magnification is 8.2, larger because the coupling grows faster. A change of 0.001 at the Z mass, under 1 %, becomes a change of 0.008 at the τ mass, 2.6 %. Read the other way, relative errors shrink by a factor of `8.165 × 0.118/0.319 = 3` on the way up, so a 3 % determination of `α_s(m_τ)` fixes `α_s(M_Z)` to 1 %. This is why τ decays, despite their low energy, compete with high-energy measurements of the strong coupling. The notebook's last cell repeats this calculation for the reader to vary.

#### Exercises

**Exercise 10.15.** If `α_s(M_Z) = 0.118 ± 0.001`, what is the four-loop uncertainty of `α_s(m_τ)`? Is the spread 0.31–0.33 of τ determinations consistent with it?

<details><summary>Answer</summary>

`±0.001 × 8.165 = ±0.0082`, so `α_s(m_τ) = 0.319 ± 0.008`, which spans 0.311 to 0.327. That is almost the full range of the τ determinations. Conversely, the τ range by itself pins `α_s(M_Z)` to about `±0.0012`.

</details>

**Exercise 10.16.** Start from `α_s(m_τ) = 0.32` and run up to `M_Z` at one and at four loops. Which flavour numbers are active on the way?

<details><summary>Answer</summary>

`m_τ = 1.777 GeV` is above `m_c = 1.27 GeV`, so the run starts with four flavours and switches to five at `m_b`. At one loop, `1/α_s(M_Z) = 1/0.32 + (25/6π) ln(m_b/m_τ) + (23/6π) ln(M_Z/m_b)`, giving 0.1247. At four loops, `qfd.alpha_s_run(qfd.M_Z_GEV, 0.32, qfd.M_TAU_GEV, loops=4)` gives 0.1181. The one-loop extraction would be off by 6 %, far outside any modern error bar.

</details>

## 10.4 Dimensional Transmutation and the Limits of Perturbation Theory

The running coupling has one more consequence, and it may be the most important. A theory with no mass parameter acquires a mass scale. This sub chapter defines that scale, `Λ_QCD`, sets QCD beside QED, whose coupling runs the other way, and ends where perturbation theory itself ends.

### 10.4.1 Λ_QCD

Classical QCD with massless quarks has no scale at all. Its only parameter, `g`, is dimensionless, so the classical theory looks the same at every magnification. The quantum theory does have a scale, and every hadron mass is a multiple of it.

#### A Scale from Nothing

Section 10.2.1 introduced `Λ` as a constant of integration of the one-loop flow:

    Λ = μ exp(−2π/(β₀α_s(μ))) = μ exp(−8π²/(β₀g²(μ))).

By Exercise 10.7 it has the same value whichever `μ` is used to compute it. It is an *RG invariant*. The renormalization group therefore trades the dimensionless pair `(g(μ), μ)`, in which `μ` is arbitrary, for one dimensionful number. Coleman named this exchange *dimensional transmutation*. The classical theory is a map without a scale bar: its coupling is a pure number, and nothing in it says how large anything is. The quantum theory draws the bar. Because `g` runs, the statement "the coupling is 0.118" is incomplete until it says at which `μ`. The pairs (0.118, 91.19 GeV) and (0.173, 10 GeV) describe the same theory, and the one number they share is `Λ`.

The proton's mass is almost entirely of this origin. The up and down quarks weigh a few MeV, about 1 % of the proton's 938 MeV. The rest is the energy of confined quarks and gluons, and in the limit of massless quarks it would be a pure number times `Λ`. Computing that number is a non-perturbative problem, one for the lattice of [Chapter 12](12-lattice-field-theory.md).

**Example 10.19** (Λ⁽⁵⁾ at one loop from four starting scales). The program runs the one-loop coupling to four scales between 10 and 150 GeV and evaluates `qfd.lambda_qcd_one_loop` at each:

```text
--- Example 10.19: Lambda^(5) at one loop from four starting scales
  Q (GeV)    alpha_s(Q), 1 loop   Lambda^(5) = Q exp(-2pi/(beta0 alpha_s)) (MeV)
   10.0000   0.173084             87.8271
   30.0000   0.140488             87.8271
   91.1876   0.118000             87.8271
  150.0000   0.110109             87.8271
M_Z exp(-6 pi/(23 x 0.118)) = 87.8271 MeV;  Lambda/M_Z = 9.6315e-04
```

The coupling changes by more than 50 % across the table, while `Λ⁽⁵⁾` is the same to all six printed digits, and the program checks it to `10⁻¹²` GeV. The superscript records the number of flavours of the effective theory in which it is defined. The scale is about a thousandth of the Z mass, 87.8 MeV. The exponent `2π/(β₀α_s) = 6.95` explains the hierarchy: a coupling of 0.118 at the Z mass implies a strong-interaction scale a factor `e^{6.95} ≈ 1000` lower.

#### Invisible to Perturbation Theory

The formula `Λ = μ e^{−8π²/(β₀g²)}` has a remarkable property. As a function of `g²` near zero, every derivative vanishes, so its Taylor series about `g = 0` is identically zero. No finite order of perturbation theory, which is an expansion in powers of `g²`, can produce it. Every perturbative amplitude is a power series in `g²` multiplied by logarithms of `Q/μ`. Only after the logarithms are resummed by the RG does `Λ` appear. The scale is a property of the whole series, and no single term shows it.

**Example 10.20** (Λ is invisible at every order). The program tabulates `Λ/μ` for five values of `α_s` with `β₀ = 23/3`, and divides it by `α_s⁵`. A perturbative contribution of order `α_s⁵` would give a constant in the last column:

```text
--- Example 10.20: Lambda is invisible at every order
  alpha_s    Lambda/mu = exp(-2pi/(beta0 alpha_s))   divided by alpha_s^5
  0.300      6.5101e-02                           2.6790e+01
  0.200      1.6610e-02                           5.1907e+01
  0.118      9.6315e-04                           4.2100e+01
  0.050      7.6123e-08                           2.4359e-01
  0.020      1.5988e-18                           4.9962e-10
```

At large couplings the ratio first rises: over a narrow range an exponential can pass for a power. Below `α_s = 0.2` the exponential takes over. By `α_s = 0.02` the ratio has fallen to `5 × 10⁻¹⁰`, and it tends to zero for every power, not only the fifth. The same structure appears in the instanton effects of Chapter 11, which carry a factor `e^{−8π²/g²}`. Both are effects that perturbation theory cannot see, however far it is carried.

#### One Scale, Many Definitions

`Λ` is a parameter, not an observable. Its value depends on the scheme (Exercise 10.12), on the number of active flavours, and on the loop order of the relation that defines it. At two loops the module uses the exact relation of [§10.2.2](10-asymptotic-freedom.md#1022-two-loops-and-beyond) with a particular choice of constant,

    ln(Q²/Λ²) = 1/(β₀a) + (β₁/β₀²) ln(β₀²a/(β₀ + β₁a)),

whose expansion at large `Q` is the standard `a = 1/(β₀L) − β₁ ln L/(β₀³L²)` with `L = ln(Q²/Λ²)` (Bardeen, Buras, Duke and Muta 1978).

**Example 10.21** (Two-loop Λ and the Λs of fewer flavours). The program evaluates `qfd.lambda_qcd_two_loop` at the Z mass, checks it by hand and for invariance under two-loop running, and finds the one-loop `Λ⁽⁴⁾` and `Λ⁽³⁾` of the effective theories below `m_b` and `m_c`:

```text
--- Example 10.21: Two-loop Lambda and the Lambdas of fewer flavours
two loops: ln(M_Z^2/Lambda^2) = 12.129239 (one loop: 13.890609)
Lambda^(5): one loop 87.8 MeV, two loops 211.9 MeV, ratio 2.413
two-loop Lambda^(5) from Q = 10, 30, 150 GeV: 211.8874, 211.8874, 211.8874 MeV
one loop: Lambda^(4) = 119.6 MeV, Lambda^(3) = 142.5 MeV
```

The one-loop and two-loop `Λ⁽⁵⁾` differ by a factor of 2.4, yet each is exactly invariant under its own running. They are not two estimates of one quantity with a large error. They are two definitions, like a temperature quoted in kelvin and in degrees Fahrenheit. The second-order term moves `ln(M_Z²/Λ²)` by 1.76, and the exponential turns that into a factor of 2.4. Removing flavours raises `Λ`, from 87.8 to 119.6 to 142.5 MeV, because the effective theory with fewer quarks has a larger `β₀` and so reaches strong coupling sooner.

#### Exercises

**Exercise 10.17.** Show that `μ e^{−8π²/(β₀g²)}` and `μ e^{−2π/(β₀α_s)}` are the same, and that the first has a vanishing Taylor series in `g²` at `g = 0`.

<details><summary>Answer</summary>

`8π²/g² = 8π²/(4πα_s) = 2π/α_s`. With `x = g²`, `f(x) = e^{−c/x}`, every derivative is `e^{−c/x}` times a polynomial in `1/x`, which tends to zero as `x → 0⁺`. So every Taylor coefficient vanishes.

</details>

**Exercise 10.18.** By what factor does the one-loop `Λ⁽⁵⁾` change if `α_s(M_Z)` is 0.119 instead of 0.118?

<details><summary>Answer</summary>

`Λ′/Λ = exp((2π/β₀)(1/0.118 − 1/0.119)) = exp(0.8196 × 0.0712) = 1.0601`. A 0.85 % change in the coupling moves `Λ⁽⁵⁾` by 6 %. Through the thresholds, at fixed quark masses, `Λ⁽³⁾ ∝ (Λ⁽⁵⁾)^{23/27}` (Exercise 10.13 twice), so the scale of light hadron masses moves by 5 %. The exponential relation magnifies small changes in `α_s` into large changes in `Λ`.

</details>

### 10.4.2 QED Runs the Other Way

QED's β function is the quark part of QCD's without the gluon part. Setting the two theories side by side shows the meaning of the sign of `β₀` more clearly than any formula.

#### Only Screening

Photons carry no electric charge, so the only loops that renormalize `α` are those of charged fermions, and they screen:

    μ dα/dμ = (2α²/3π) Σ_f N_c Q_f²,

the result of the quantum field theory book, §11.3.3. In this chapter's language, QED has `β₀ = −(4/3) Σ_f N_c Q_f²`, negative. On a plot of inverse coupling against `ln Q`, QCD's `1/α_s` rises with slope `β₀/2π` and QED's `1/α` falls.

**Example 10.22** (QED and QCD run in opposite directions). The program differentiates `qfd.qed_inverse_alpha_leptonic`, which keeps only the three charged leptons, and the five-flavour `1/α_s` at the Z mass:

```text
--- Example 10.22: QED and QCD run in opposite directions
d(1/alpha)/d ln Q at M_Z: QED (3 leptons) -0.636620, QCD (5 flavours) +1.220188
```

The QED slope is `−(2/3π) × 3 = −2/π` and the QCD slope `+23/6π`. The magnitudes are of the same order and the signs opposite. Screening makes the coupling grow at short distances, antiscreening makes it shrink. In the dielectric picture of [§10.1.2](10-asymptotic-freedom.md#1012-where-the-sign-comes-from), the QED vacuum is an ordinary dielectric that hides part of the charge from distant observers. The QCD vacuum is paramagnetic, so it hides part of the colour charge from *close* observers and shows its full strength only far away.

#### From 137 to 132

A charge seen from far away has `1/α = 137.036`, the value of atomic physics. Closer in, the screening cloud is penetrated and the charge looks larger.

**Example 10.23** (1/α from 137 to 132 with the leptons). The program evaluates `1/α(Q)` at each lepton mass, at 10 GeV and at `M_Z`, checking each against the hand formula with the lepton masses:

```text
--- Example 10.23: 1/alpha from 137 to 132 with the leptons
  Q (GeV)     1/alpha, leptons only, one loop
  5.1100e-04  137.036
  1.0566e-01  135.905
  1.7768e+00  134.707
  1.0000e+01  133.607
  9.1188e+01  132.200
measured 1/alpha(M_Z) = 128.9 lies 3.3 lower
```

The electron alone lowers `1/α` by 1.13 between its own mass and the muon's. With all three leptons, `1/α` reaches 132.200 at the Z, the leading-log value of the quantum field theory book, §11.3.3. The measured 128.9 lies 3.3 lower. About 0.5 of that is the non-logarithmic part of the lepton loops, which the leading log leaves out (the full one-loop lepton value is 132.73). The rest is hadronic vacuum polarization, the quark loops. It cannot be computed in perturbation theory, because the quark loops run through the strongly coupled region below 1–2 GeV, where Section 10.4.3 shows perturbation theory failing. It is taken from data through a dispersion relation. The two halves of this chapter meet here: QCD's strong coupling at low energy is what prevents a clean perturbative prediction of QED's running.

#### Exercises

**Exercise 10.19.** Locate the one-loop Landau pole of QED with the three charged leptons only.

<details><summary>Answer</summary>

`1/α(μ) = 1/α − (2/3π) Σ_ℓ ln(μ/m_ℓ) = 0` gives `ln μ = [3π/(2α) + ln(m_e m_μ m_τ)]/3`, so `μ ≈ 10^{92.14}` GeV, far beyond the Planck scale of `10^{19}` GeV. QED's pole is a matter of principle, not of practice. With the electron alone and at leading log, the quantum field theory book (§11.3.1) puts the corresponding pole at `10^{277}` GeV. More charged particles screen more and bring the pole down, but never into a physically relevant range.

</details>

**Exercise 10.20.** Add the five quarks below the top to the leptons, with `N_c = 3` and charges `2/3` and `−1/3`. What is the slope of `1/α` against `ln Q` above the bottom mass?

<details><summary>Answer</summary>

`Σ_f N_c Q_f² = 3 + 3(4/9 + 1/9 + 1/9 + 4/9 + 1/9) = 3 + 11/3 = 20/3`, so the slope is `−(2/3π)(20/3) = −40/9π = −1.4147`, more than twice the leptons' `−2/π`. Quarks screen electric charge more strongly than leptons, because each comes in three colours.

</details>

### 10.4.3 Where Perturbation Theory Ends

Running down, the coupling grows, and eventually the perturbative description fails. This section locates the failure in three ways: the pole of the one-loop formula, the disagreement between loop orders, and the dependence of the pole on the truncation.

#### The Infrared Landau Pole

With three flavours below the charm mass, the one-loop coupling is `α_s(Q) = 4π/(9 ln(Q²/Λ⁽³⁾²))`, which diverges at `Q = Λ⁽³⁾`. This is the Landau pole of φ⁴ theory and QED, moved from the far ultraviolet to a few hundred MeV.

**Example 10.24** (The one-loop Landau pole of three-flavour QCD). The program computes `Λ⁽³⁾` from the one-loop `α_s(m_c)`, checks that it reproduces that coupling, and continues the one-loop coupling below 1 GeV:

```text
--- Example 10.24: The one-loop Landau pole of three-flavour QCD
alpha_s(m_c), one loop = 0.31916124;  Lambda^(3) = m_c exp(-2pi/(9 alpha_s)) = 142.5 MeV
4pi/(beta0 ln(m_c^2/Lambda^2)) = 0.31916124
  Q = 1.00 GeV: one-loop alpha_s = 0.3583
  Q = 0.50 GeV: one-loop alpha_s = 0.5562
  Q = 0.30 GeV: one-loop alpha_s = 0.9378
  Q = 0.20 GeV: one-loop alpha_s = 2.0597
  Q = 0.15 GeV: one-loop alpha_s = 13.6199
```

From 1 GeV to 0.5 GeV the coupling rises by half. Just below 0.3 GeV it passes 1, and at 0.15 GeV, just above `Λ⁽³⁾ = 142.5 MeV`, it is 13.6. Long before the pole the expansion parameter `α_s/π` has stopped being small.

#### The Loop Orders Part Ways

**Example 10.25** (The loop orders part ways). The program takes the difference between the four-loop and one-loop columns of Example 10.16:

```text
--- Example 10.25: The loop orders part ways
  Q        4-loop minus 1-loop   relative to 4-loop
  m_b      0.0124               5.5 %
  m_tau    0.0397               12.4 %
  m_c      0.0676               17.5 %
  1 GeV    0.1147               24.2 %
```

The gap grows steadily toward low `Q`: from 5.5 % at `m_b` to 24 % at 1 GeV, where the coupling is 0.358 at one loop and 0.473 at four. Example 10.13 showed the reason: at 1 GeV successive terms of the β function shrink too slowly to estimate the remainder. The coupling is still finite there, but its value depends on the truncation by a quarter, so its numerical value means little.

#### Confinement and the Lattice

**Example 10.26** (Where each truncation puts its pole). Every truncation with positive coefficients reaches infinity at some finite `Q*`, where `ln(Q*²/m_c²) = −∫ da/β(a)` from `a(m_c)` to infinity. The program evaluates the integral by quadrature for each truncation, starting from that truncation's own `α_s(m_c)`. It checks the one-loop pole against `Λ⁽³⁾`, and the two-loop pole against the closed form `G(∞) − G(a)` of [§10.2.2](10-asymptotic-freedom.md#1022-two-loops-and-beyond):

```text
--- Example 10.26: Where each truncation puts its pole
  loops   alpha_s(m_c)   pole of the truncated flow (MeV)
  1       0.3192         142.5
  2       0.3743         391.8
  3       0.3828         502.2
  4       0.3868         587.3
```

The pole moves from 142.5 MeV at one loop to 587 MeV at four, more than a factor of four. A physical singularity could not depend on how many terms of a series were kept. The pole is an artifact of truncating perturbation theory, and it marks where the approximation fails, not where anything physical happens. Analyticity forbids a physical singularity there as well: correlation functions at spacelike momenta are smooth, and their only singularities lie at timelike momenta where real states can be produced.

What really happens below about 1 GeV is confinement. Quarks and gluons are bound into hadrons, and `α_s(Q)` stops being a useful variable. The physics has to be computed without expanding in it, on a lattice ([Chapter 12](12-lattice-field-theory.md)). Couplings defined non-perturbatively, for example from the force between two static quarks computed on the lattice, grow smoothly with distance and have no pole at any finite distance. The lattice also closes the loop opened by Example 10.19: it computes hadron masses in units of a scale that perturbation theory can relate to `α_s(M_Z)`.

#### Exercises

**Exercise 10.21.** At what `Q` does the one-loop three-flavour `α_s`, run from `α_s(m_c)`, reach 1?

<details><summary>Answer</summary>

`α_s = 4π/(9 ln(Q²/Λ²)) = 1` gives `ln(Q/Λ) = 2π/9`, so `Q = Λ⁽³⁾ e^{2π/9} = 0.2864 GeV`. That is far inside the region where one loop cannot be trusted (Example 10.25).

</details>

**Exercise 10.22.** A student argues that since the four-loop pole lies at 587 MeV, a five-loop calculation would locate "the true" pole more precisely. What is wrong with the argument?

<details><summary>Answer</summary>

There is no true pole to converge to. The poles of Example 10.26 move by factors, not by small corrections, so the sequence shows no sign of converging. Near the pole `α_s` is of order 1 or larger, where each new term of the β function can be as large as the last. The truncated flows can only say that perturbation theory fails somewhere around a few hundred MeV. What happens there is decided non-perturbatively, by confinement, which no finite truncation contains.

</details>

## Further reading

- D. J. Gross and F. Wilczek, *Ultraviolet behavior of non-Abelian gauge theories*, Physical Review Letters, 1973.
- H. D. Politzer, *Reliable perturbative results for strong interactions?*, Physical Review Letters, 1973.
- S. Coleman and D. J. Gross, *Price of asymptotic freedom*, Physical Review Letters, 1973.
- W. E. Caswell, *Asymptotic behavior of non-Abelian gauge theories to two-loop order*, Physical Review Letters, 1974.
- T. van Ritbergen, J. A. M. Vermaseren and S. A. Larin, *The four-loop β-function in quantum chromodynamics*, Physics Letters B, 1997.
- N. K. Nielsen, *Asymptotic freedom as a spin effect*, American Journal of Physics, 1981.
- T. Appelquist and J. Carazzone, *Infrared singularities and massive fields*, Physical Review D, 1975.
- T. Banks and A. Zaks, *On the phase structure of vector-like gauge theories with massless fermions*, Nuclear Physics B, 1982.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- S. Navas et al. (Particle Data Group), *Review of Particle Physics*, Physical Review D, 2024.
