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
