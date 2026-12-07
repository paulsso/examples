## 3.4 Where It Fails: Conventions

Nothing in this chapter is approximate, so it cannot fail numerically. It fails in practice through conventions. Three independent choices change signs and factors: the order of coupling, the phase of each multiplet, and the normalization of the reduced matrix element. Each is self-consistent. Mixing a coefficient table from one source with reduced matrix elements from another gives wrong signs in interference terms with no warning; only observables such as probabilities `|⟨…⟩|²`, energies and line strengths are convention-free.

### 3.4.1 Phases of the Coefficients

The first two choices concern the coefficients themselves.

#### The Order of Coupling

Coupling `j₂` to `j₁` is not the same calculation as coupling `j₁` to `j₂`: the Condon–Shortley rule makes the coefficient with the largest `m` of the *first* factor positive, and which factor is first changes. The two tables are related by

    ⟨j₂ m₂; j₁ m₁|J M⟩ = (−1)^{j₁+j₂−J} ⟨j₁ m₁; j₂ m₂|J M⟩.

The top multiplet `J = j₁ + j₂` keeps its signs; the next one flips; the next keeps, and so on. So a `½ ⊗ 1` table and a `1 ⊗ ½` table disagree in the sign of the `J = ½` column. Physically this is harmless, since the two "coupled states" differ by an overall sign, but a formula derived with `|l s; j m⟩` and evaluated with a `|s l; j m⟩` table changes the sign of every term that interferes `J = ½` with `J = 3/2`.

**Example 3.26** (Swapping j₁ and j₂). The program compares the two orders for `1 ⊗ ½`, `3/2 ⊗ 1` and `2 ⊗ 1`:

```text
--- Example 3.26: Swapping j1 and j2
order of coupling: <1 1; 1/2 -1/2|1/2 1/2> = +0.816497, <1/2 -1/2; 1 1|1/2 1/2> = -0.816497
  (-1)^(j1+j2-J) rule for 1 x 1/2, 3/2 x 1, 2 x 1: 75 coefficients, max deviation < 1e-13
```

The first line is the convention trap in one line: the same product state, the same coupled state, opposite signs. The rule holds for all 75 coefficients tested, and Racah's formula reproduces the swapped value.

#### Another Phase for Each Multiplet

Condon–Shortley is common but not universal. Any table obtained by multiplying whole multiplets by signs is equally orthonormal and equally valid. Such a change cannot alter a probability, because it multiplies a whole state by `±1`. It does alter the *meaning* of a superposition of different `J`, because the relative sign between `|3/2, ½⟩` and `|½, ½⟩` is part of the definition of each.

**Example 3.27** (Probabilities do not see the phase; interference does). The program builds an alternative `1 ⊗ ½` table with the `J = ½` columns negated, which is the `½ ⊗ 1` convention of Example 3.26, and evaluates `⟨L_z⟩` in the state `(|3/2, ½⟩ + |½, ½⟩)/√2` with each table:

```text
--- Example 3.27: Probabilities do not see the phase; interference does
alternative table: J = 1/2 columns times -1; max change of |C|^2: 0.0
  (|3/2,1/2> + |1/2,1/2>)/sqrt 2 with the Condon-Shortley  table: <L_z> = 0.971405
  (|3/2,1/2> + |1/2,1/2>)/sqrt 2 with the flipped J = 1/2  table: <L_z> = 0.028595
```

Every squared coefficient is unchanged, yet the same formula names two different physical states, one almost pure `m_l = 1` and one almost pure `m_l = 0`. By hand, `⟨L_z⟩ = (1 ± 2√2/3)/2`: the cross term `2√2/3` is the interference, and its sign is the convention. A paper that writes such a superposition without stating its phase convention has not specified the state.

#### Exercises

**Exercise 3.25.** Use the exchange rule to find `⟨½ −½; 1 1|½ ½⟩`.

<details><summary>Answer</summary>

`(−1)^{1 + ½ − ½} = −1`, so `⟨½ −½; 1 1|½ ½⟩ = −⟨1 1; ½ −½|½ ½⟩ = −√(2/3) = −0.816497`. In the `½ ⊗ 1` order, Condon–Shortley makes the coefficient with `m₁ = +½` (the spin up) positive, `⟨½ ½; 1 0|½ ½⟩ > 0`, which forces the opposite sign here.

</details>

**Exercise 3.26.** For `½ ⊗ ½`, which columns change sign when the two spins are swapped? Relate the answer to Exercise 3.6.

<details><summary>Answer</summary>

`(−1)^{1−J}` is `+1` for the triplet and `−1` for the singlet, so only the singlet column flips. The program finds `+1, +1, +1, −1`. For equal `j₁ = j₂`, swapping the labels is the exchange operator of Exercise 3.6, and the sign is the exchange symmetry of the multiplet: the antisymmetric singlet is the only state that notices which spin is called "first".

</details>

### 3.4.2 Reduced Matrix Elements and Their Normalizations

The third choice is where the `√(2J + 1)` goes in the Wigner–Eckart theorem, and it changes magnitudes, not just signs.

#### Three Books, Three Formulas

This book follows the course: `⟨J′M′|T_q|JM⟩ = ⟨J M; k q|J′ M′⟩⟨J′‖T‖J⟩/√(2J′ + 1)`, which gives `⟨J‖J‖J⟩ = √(J(J + 1)(2J + 1))`. Two other forms are widespread.

- **Sakurai and Napolitano** divide by `√(2J + 1)` of the ket: `⟨J′M′|T_q|JM⟩ = ⟨J M; k q|J′ M′⟩⟨J′‖T‖J⟩_S/√(2J + 1)`. So `⟨J′‖T‖J⟩_S = ⟨J′‖T‖J⟩ √((2J + 1)/(2J′ + 1))`. The diagonal blocks agree; off-diagonal ones differ in magnitude.
- **Edmonds (1957)** writes a 3j symbol and a phase: `⟨J′M′|T_q|JM⟩ = (−1)^{J′−M′} (J′ k J; −M′ q M) ⟨J′‖T‖J⟩_E`. Converting the 3j symbol back to a Clebsch–Gordan coefficient with the symmetries of Section 3.2.3 shows that `⟨J′‖T‖J⟩_E = ⟨J′‖T‖J⟩` exactly (Exercise 3.27). Edmonds' formula looks different but defines the same number: the Racah–Edmonds reduced elements, common in atomic physics, are the ones of this book.

**Example 3.28** (Reduced matrix elements in three conventions). The program extracts the reduced elements of `L` on `1 ⊗ ½` in each form, Edmonds' from the 3j formula with Racah's coefficients, and checks Sakurai's form on individual matrix elements:

```text
--- Example 3.28: Reduced matrix elements in three conventions
  (J', J)     this book   Edmonds (3j form)   Sakurai-Napolitano
  (1.5, 1.5)   +2.581989    +2.581989           +2.581989
  (1.5, 0.5)   +1.154701    +1.154701           +0.816497
  (0.5, 1.5)   -1.154701    -1.154701           -1.632993
  (0.5, 0.5)   +1.632993    +1.632993           +1.632993
```

The first two columns are identical. In the third, the off-diagonal blocks are no longer equal and opposite: `0.816497 = (2/√3)√(2/4)` and `−1.632993 = −(2/√3)√(4/2)`. Each column is correct in its own formula; the numbers alone do not say which formula they belong to.

#### What Is Convention-Free

Physical quantities cannot depend on bookkeeping. The **line strength** of a transition between two levels sums the squared matrix elements over all `M`, `M′` and `q`:

    S(J′, J) = Σ_{M M′ q} |⟨J′M′|T_q|JM⟩|² = |⟨J′‖T‖J⟩|²,

the last form following from `Σ_{M q} |⟨J M; k q|J′ M′⟩|² = 1` for each `M′`. In Sakurai's normalization the same quantity is `|⟨J′‖T‖J⟩_S|² (2J′ + 1)/(2J + 1)`. The line strength is symmetric in `J` and `J′`, as it must be for a sum of `|matrix element|²` of a Hermitian operator.

**Example 3.29** (Line strengths are convention-free). The program sums the squares directly and compares with both conventions, then evaluates one matrix element with a reduced element from the wrong book:

```text
--- Example 3.29: Line strengths are convention-free
  S(1.5, 1.5) = sum |<J'M'|L_q|JM>|^2 = 6.666667 = 20/3;  R^2 = 6.666667;  R_S^2 (2J'+1)/(2J+1) = 6.666667
  S(1.5, 0.5) = sum |<J'M'|L_q|JM>|^2 = 1.333333 = 4/3;  R^2 = 1.333333;  R_S^2 (2J'+1)/(2J+1) = 1.333333
  S(0.5, 1.5) = sum |<J'M'|L_q|JM>|^2 = 1.333333 = 4/3;  R^2 = 1.333333;  R_S^2 (2J'+1)/(2J+1) = 1.333333
  S(0.5, 0.5) = sum |<J'M'|L_q|JM>|^2 = 2.666667 = 8/3;  R^2 = 2.666667;  R_S^2 (2J'+1)/(2J+1) = 2.666667
  sum of the four = 12.000000 = Tr(L.L) = l(l+1) x 6 = 12
<1/2 1/2|L_0|3/2 1/2>: true 0.471405; Sakurai's reduced element in this book's formula gives 0.666667
```

The four strengths add up to `Tr(L·L) = 2 × 6 = 12`, a sum rule independent of how the six states are grouped. The last line is the failure the section warns about: inserting `⟨½‖L‖3/2⟩_S = −1.632993` into this book's formula gives `2/3` instead of `√2/3`, wrong by `√2`, with nothing to flag it. Squared, it would give a transition rate twice too large. The safe practice is to state the convention next to every reduced matrix element, and to test a formula on one case where the answer is known, such as `⟨J‖J‖J⟩`.

#### Exercises

**Exercise 3.27.** Show that Edmonds' form `(−1)^{J′−M′} (J′ k J; −M′ q M) ⟨J′‖T‖J⟩_E` equals this book's form with `⟨J′‖T‖J⟩_E = ⟨J′‖T‖J⟩`.

<details><summary>Answer</summary>

Swap the first and third columns of the 3j symbol (an odd permutation): `(J′ k J; −M′ q M) = (−1)^{J+k+J′} (J k J′; M q −M′)`. By the definition of Section 3.2.3, `(J k J′; M q −M′) = (−1)^{J−k+M′} ⟨J M; k q|J′ M′⟩/√(2J′ + 1)`. The total phase is `(−1)^{J′−M′+J+k+J′+J−k+M′} = (−1)^{2J′+2J}`. Since `J′ − J` is an integer (a vector operator changes `J` by an integer), `2J′ + 2J = 4J + 2(J′ − J)` is even, for half-integer `J` as well as integer. So the phase is `+1` and the two forms coincide. The program confirms the equality in Example 3.28's first two columns.

</details>

**Exercise 3.28.** For a Hermitian vector operator, `(V_q)† = (−1)^q V_{−q}`. Show that in this book's convention `⟨J‖V‖J′⟩ = (−1)^{J−J′}⟨J′‖V‖J⟩*`, and find the corresponding relation in Sakurai's. Check both on Example 3.28.

<details><summary>Answer</summary>

Take the complex conjugate of the theorem for `⟨J′M′|V_q|JM⟩` and use `⟨J′M′|V_q|JM⟩* = (−1)^q⟨JM|V_{−q}|J′M′⟩`. Applying the theorem to the right side and relating the two coefficients with the swap and `m`-flip symmetries gives `⟨J‖V‖J′⟩ = (−1)^{J−J′}⟨J′‖V‖J⟩*`. For `J = ½`, `J′ = 3/2` the sign is `−1`, matching `−1.154701` against `+1.154701`. With `R_S(J′, J) = R(J′, J)√((2J + 1)/(2J′ + 1))` the relation becomes `R_S(J, J′) = (−1)^{J−J′} R_S(J′, J)* (2J′ + 1)/(2J + 1)`: `R_S(½, 3/2) = −(4/2)(0.816497) = −1.632993`, as the table shows. The program checks both relations.

</details>

## Further reading

- E. U. Condon and G. H. Shortley, *The Theory of Atomic Spectra*, Cambridge University Press, 1935.
- G. Racah, "Theory of complex spectra. II", *Phys. Rev.* 62, 438–462 (1942).
- C. Eckart, "The application of group theory to the quantum dynamics of monatomic systems", *Rev. Mod. Phys.* 2, 305–380 (1930).
- E. P. Wigner, *Group Theory and Its Application to the Quantum Mechanics of Atomic Spectra*, Academic Press, 1959.
- A. R. Edmonds, *Angular Momentum in Quantum Mechanics*, Princeton University Press, 1957.
- M. E. Rose, *Elementary Theory of Angular Momentum*, Wiley, 1957.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Vol. 2, Wiley, 1977.
- R. N. Zare, *Angular Momentum: Understanding Spatial Aspects in Chemistry and Physics*, Wiley, 1988.
