# Chapter 3 — Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart

An electron in a hydrogen `2p` orbital carries two angular momenta at once: the orbital `L`, with `l = 1`, and the spin `S`, with `s = ½`. A deuteron carries the spins of a proton and a neutron. A helium atom carries two electron spins and two orbital momenta. In each case the physics, from the fine structure of a spectral line to the selection rules of a decay, depends on the *total* angular momentum, and the first course gave only the simplest instance of it: two spins one-half combining into a triplet and a singlet (the quantum mechanics book, §12.2.2). This chapter builds the general machinery. Given any `j₁` and `j₂`, it finds which total `J` can occur, writes each state of definite `J` in terms of the states of definite `m₁` and `m₂`, and shows how to compute the coefficients of that change of basis, the **Clebsch–Gordan coefficients**, both by a short numerical algorithm and by Racah's closed formula.

The second half of the chapter turns the same coefficients from a bookkeeping device into a physical law. Operators, like states, carry angular momentum. A position vector, a dipole moment, a quadrupole tensor each transform under rotations in a definite way, and the **Wigner–Eckart theorem** says that all their matrix elements between the states of two multiplets are one number times a Clebsch–Gordan coefficient. Every selection rule of atomic and nuclear spectroscopy follows from it, and so does the **projection theorem**, which says that inside one multiplet every vector operator acts like `J`. The Landé `g`-factor, which sets the pattern of the anomalous Zeeman effect, is the first application.

After this chapter you will be able to construct coupled states by hand and by machine, read and use a Clebsch–Gordan table, evaluate 3j symbols and use their symmetries, recognize a spherical tensor operator, reduce a block of matrix elements to a single reduced matrix element, predict which transitions are forbidden, compute Landé factors and weak-field Zeeman shifts, and recognize the three conventions whose silent mixing produces sign errors in published work. The chapter leans on the angular-momentum algebra of the quantum mechanics book, Chapter 9, and on the rotation operators and parity selection rules of Chapter 2. Its results are used in Chapter 4 (the angular factors of dipole transition rates), Chapter 9 (fine structure, Zeeman and hyperfine effects, all computed in the coupled basis) and Chapter 12 (where only the total `J = L + Σ/2` of the Dirac electron is conserved).

Angular momenta are measured in units of `ħ` throughout, so `J_z` has eigenvalues `m` and `J²` has eigenvalues `j(j + 1)`. The Zeeman numbers at the end of Sub chapter 3.3 are in SI units and GHz. The course module `aqm.py` provides `coupled_basis`, `clebsch_gordan`, `wigner_3j`, `spherical_components`, `lande_g_factor` and `bohr_magneton_frequency`; the book's program `book/examples/ch03.py` uses them and checks every number below against a hand calculation, a closed form or Racah's formula. The notebook `notebooks/ch03-clebsch-gordan.ipynb` draws the tables as coloured matrices and plots the Zeeman pattern.

## 3.1 Two Bases for One Space

Two angular momenta live in a product space, and that space has two natural orthonormal bases. One is built from the states of each part separately; the other from states of definite total angular momentum. This sub chapter sets up both, counts their states, constructs the second from the first by hand, and arrives at the matrix that connects them.

### 3.1.1 The Product Space and the Total Angular Momentum

The first task is to say exactly what "adding" two angular momenta means, and why the result is again an angular momentum.

#### Operators on a Product Space

Let the first system have angular momentum `J₁` with quantum number `j₁`, so that its states `|j₁ m₁⟩` span a space of dimension `2j₁ + 1`. Let the second have `J₂` with `j₂`. The composite system lives in the tensor product of the two spaces (the quantum mechanics book, §12.3.1), of dimension `(2j₁ + 1)(2j₂ + 1)`, with the product basis

    |j₁ m₁⟩|j₂ m₂⟩ ≡ |j₁ m₁⟩ ⊗ |j₂ m₂⟩,      m₁ = j₁, …, −j₁,   m₂ = j₂, …, −j₂.

An operator of the first system acts on the composite as `J₁ ⊗ I`: it does its work on the first factor and leaves the second alone. The **total angular momentum** is

    J = J₁ ⊗ I + I ⊗ J₂,

usually written `J = J₁ + J₂` with the identities understood. In code the tensor product is the Kronecker product, `aqm.kron`, and the module orders the product basis with `m₁` as the slow index and `m₂` as the fast one, the order `kron` produces. For `1 ⊗ ½` the six basis states are therefore `|1,↑⟩, |1,↓⟩, |0,↑⟩, |0,↓⟩, |−1,↑⟩, |−1,↓⟩`, where the first label is `m₁` and the arrow is `m₂ = ±½`.

Why is `J` an angular momentum? Because the components of `J₁` commute with those of `J₂`: they act on different factors. In `[J_x, J_y]` the cross terms `[J₁x, J₂y]` vanish, and what remains is `[J₁x, J₁y] + [J₂x, J₂y] = iJ₁z + iJ₂z = iJ_z`. Every result the first course derived from the commutation relations alone therefore holds for `J`. Its `J²` has eigenvalues `J(J + 1)` with `J` integer or half-integer, each multiplet has `2J + 1` states with `M = J, …, −J`, and `J₊`, `J₋` move up and down a multiplet with the matrix elements `√(J(J + 1) − M(M ± 1))`. Physically, `J` generates rotations of the *whole* system: rotating both parts by the same angle is `e^{−iθn·J₁} ⊗ e^{−iθn·J₂} = e^{−iθn·J}`, the identity that Chapter 2 uses to build the time-reversal operator of several spins.

**Example 3.1** (The total J obeys the algebra). The program builds `J` for `1 ⊗ ½` and for `3/2 ⊗ 2` from `angular_momentum_matrices` and `kron`, checks the three commutators, and diagonalizes `J²`:

```text
--- Example 3.1: The total J obeys the algebra
1 x 1/2: dimension 6; max |[J_x, J_y] - i J_z| (and cyclic) < 1e-13
  J^2 eigenvalues: 3.75 (x4), 0.75 (x2)  ->  J = 3/2, 1/2
3/2 x 2: dimension 20; max |[J_x, J_y] - i J_z| (and cyclic) < 1e-13
  J^2 eigenvalues: 15.75 (x8), 8.75 (x6), 3.75 (x4), 0.75 (x2)  ->  J = 7/2, 5/2, 3/2, 1/2
```

Every eigenvalue of `J²` has the form `J(J + 1)`, and each appears exactly `2J + 1` times: `15.75 = (7/2)(9/2)` eight times, `8.75 = (5/2)(7/2)` six times. The six states of a `p` electron with spin split into a quartet with `J = 3/2` and a doublet with `J = ½`, the two fine-structure levels `²P₃/₂` and `²P₁/₂` of Chapter 9. The twenty states of `3/2 ⊗ 2` split into four multiplets, one for each `J` from `7/2` down to `½`.

#### Two Complete Sets of Commuting Observables

A basis is specified by naming a complete set of commuting observables whose joint eigenstates it consists of. The product basis is labelled by the eigenvalues of

    {J₁², J₂², J₁z, J₂z}       (the uncoupled basis, |j₁ m₁⟩|j₂ m₂⟩).

The coupled basis is labelled by

    {J₁², J₂², J², J_z}        (the coupled basis, |j₁ j₂; J M⟩, written |J M⟩).

Both sets contain `J₁²` and `J₂²`, which commute with everything here. Both contain information about `z` components, since `J_z = J₁z + J₂z` commutes with `J₁z` and `J₂z`. The difference is `J²` against the pair `J₁z`, `J₂z`, and these do not commute. Write

    J² = J₁² + J₂² + 2 J₁·J₂ = J₁² + J₂² + 2J₁z J₂z + J₁₊J₂₋ + J₁₋J₂₊.

The last two terms are **flip-flop** terms: `J₁₊J₂₋` raises `m₁` by one and lowers `m₂` by one, keeping `M = m₁ + m₂` fixed but changing `m₁`. So `J²` mixes product states with the same `M`, and its eigenstates are superpositions of product states. A state cannot have sharp `J` and sharp `m₁` at the same time, unless it is one of the special states (the top and bottom of the ladder) where no partner exists.

A picture helps. Think of the product space as a room, and of the two bases as two sets of coordinate axes in that room, one aligned with the walls and one rotated. Every vector in the room is the same object whichever axes you use; only its components change. The uncoupled axes are natural when the two parts are measured separately, for example in a strong magnetic field that decouples `L` from `S`. The coupled axes are natural when the parts interact through a rotationally invariant coupling such as `L·S`, because then the energy depends only on `J`. Changing from one set of axes to the other is a rotation of the room, and the Clebsch–Gordan coefficients are the entries of that rotation.

**Example 3.2** (J² is not diagonal in the product basis). For two spins one-half, in the basis `|↑↑⟩, |↑↓⟩, |↓↑⟩, |↓↓⟩`, the program writes `J²` and three commutators. It also checks `J²` against `3/2 + 2S₁·S₂`, built from the course's `heisenberg_dimer`:

```text
--- Example 3.2: J^2 is not diagonal in the product basis
basis |up up>, |up dn>, |dn up>, |dn dn>; J^2 =
  +2.0000  +0.0000  +0.0000  +0.0000
  +0.0000  +1.0000  +1.0000  +0.0000
  +0.0000  +1.0000  +1.0000  +0.0000
  +0.0000  +0.0000  +0.0000  +2.0000
max |[J^2, J1z]| = 1.000000;  max |[J^2, J1^2]| = 0.0;  max |[J^2, J_z]| = 0.0
```

The diagonal entries `2, 1, 1, 2` are `J₁² + J₂² + 2m₁m₂ = 3/4 + 3/4 ± 1/2`. The off-diagonal `1` between `|↑↓⟩` and `|↓↑⟩` is the flip-flop term. `|↑↑⟩` and `|↓↓⟩` are already eigenstates with eigenvalue `2 = 1·2`, the top and bottom of the triplet. The middle `2 × 2` block has eigenvalues `2` and `0`, so it holds the `M = 0` member of the triplet and the singlet. The commutator `[J², J₁z]` is not zero, while `[J², J₁²]` and `[J², J_z]` are: `J²` is compatible with `M` but not with `m₁`. Exercise 3.2 identifies the commutator as `2i(J₁ × J₂)_z`.

#### Counting States: the Triangle Rule

Which values of `J` occur, and how many times? A counting argument answers this without any algebra. The total `M = m₁ + m₂` is a good quantum number in both bases, so the number of states with a given `M` must be the same in both. In the product basis, call it `n(M)`: the number of pairs `(m₁, m₂)` with `m₁ + m₂ = M`. In the coupled basis, each multiplet with `J ≥ |M|` contributes exactly one state with that `M`.

Now walk down from the top. The largest `M` is `j₁ + j₂`, reached only by `m₁ = j₁`, `m₂ = j₂`, so `n = 1`, and it must belong to a multiplet with `J = j₁ + j₂`. At `M = j₁ + j₂ − 1` there are two product states; one belongs to the `J = j₁ + j₂` multiplet already found, and the other must start a new multiplet with `J = j₁ + j₂ − 1`. Each time `n(M)` grows by one as `M` decreases, a new multiplet starts. Assume `j₁ ≥ j₂`. Then `n(M)` grows from 1 up to `2j₂ + 1`, reached at `M = j₁ − j₂`, and stays flat after that, because the smaller ladder has run out of new partners. So exactly one multiplet starts at each of

    J = j₁ + j₂,  j₁ + j₂ − 1,  …,  |j₁ − j₂|.

This is the **triangle rule**: `j₁`, `j₂` and `J` must be able to form the sides of a triangle, `|j₁ − j₂| ≤ J ≤ j₁ + j₂`, with `j₁ + j₂ + J` an integer. Classically, two vectors of lengths `j₁` and `j₂` can add to any resultant between `|j₁ − j₂|` and `j₁ + j₂`. Quantum mechanics keeps the range and makes it discrete.

**Example 3.3** (Counting states with each M). For `j₁ = 2` and `j₂ = 3/2` the program tallies `n(M)` and the first differences, then checks the dimension identity `Σ_J (2J + 1) = (2j₁ + 1)(2j₂ + 1)` for several pairs:

```text
--- Example 3.3: Counting states with each M
j1 = 2, j2 = 3/2: M      +7/2  +5/2  +3/2  +1/2  -1/2  -3/2  -5/2  -7/2
   product states n(M)      1     2     3     4     4     3     2     1
   n(M) - n(M+1), M > 0     1     1     1     1     .     .     .     .
   multiplets start at M = J = 7/2, 5/2, 3/2, 1/2
dimension check  (2j1+1)(2j2+1) = sum over J of (2J+1):
  1/2 x 1/2: 4 = 3 + 1
  1 x 1: 9 = 5 + 3 + 1
  2 x 3/2: 20 = 8 + 6 + 4 + 2
  3 x 2: 35 = 11 + 9 + 7 + 5 + 3
```

The staircase `1, 2, 3, 4` climbs until it reaches `2j₂ + 1 = 4`, and each step announces a new multiplet. If `n(M)` is drawn as a bar chart against `M`, it has the shape of a trapezoid (a triangle with its top cut off), symmetric about `M = 0`. Peeling off one multiplet removes a full-width bottom layer of height one, `2J + 1` bars wide; the next multiplet is the next layer up, two bars narrower. The four layers of the `2 ⊗ 3/2` trapezoid are 8, 6, 4 and 2 bars wide, the multiplicities Example 3.1 found for `3/2 ⊗ 2`: adding in the other order changes nothing in the count.

#### Exercises

**Exercise 3.1.** List the allowed `J` for `3/2 ⊗ 3/2` and check the dimension count. Then couple three spins one-half: first two to `S₁₂ = 1` or `0`, then add the third. Which total spins occur, and how many times?

<details><summary>Answer</summary>

`J = 3, 2, 1, 0`, and `7 + 5 + 3 + 1 = 16 = 4 × 4`. For three spins, `1 ⊗ ½ = 3/2 ⊕ ½` and `0 ⊗ ½ = ½`, so `½ ⊗ ½ ⊗ ½ = 3/2 ⊕ ½ ⊕ ½`: `S = 3/2` once and `S = ½` twice, `4 + 2 + 2 = 8`. The program diagonalizes `S²` for three spins and finds the eigenvalue `15/4` four times and `3/4` four times. The repeated `½` shows that `J` and `M` alone do not always label a state: the two doublets are distinguished by the intermediate `S₁₂`, an extra quantum number of the kind written `α` in Sub chapter 3.3.

</details>

**Exercise 3.2.** Show that `[J², J₁z] = 2i(J₁ × J₂)_z = 2i(J₁x J₂y − J₁y J₂x)`. Why does this vanish on `|j₁ j₁⟩|j₂ j₂⟩`?

<details><summary>Answer</summary>

`J₁²` and `J₂²` commute with `J₁z`, so only `2J₁·J₂` contributes. With `[J₁x, J₁z] = −iJ₁y` and `[J₁y, J₁z] = iJ₁x`,

    [J₁·J₂, J₁z] = [J₁x, J₁z] J₂x + [J₁y, J₁z] J₂y = −iJ₁y J₂x + iJ₁x J₂y = i(J₁ × J₂)_z.

Doubling gives the result; the program confirms it for `½ ⊗ ½`, `1 ⊗ ½` and `3/2 ⊗ 2` to below `10⁻¹³`. Written with ladder operators, `(J₁ × J₂)_z = (J₁₋J₂₊ − J₁₊J₂₋)/(2i)`: on the top state `J₁₊` and `J₂₊` annihilate the factors, so both terms vanish there, and the top state is a joint eigenstate of `J²` and `J₁z`.

</details>

**Exercise 3.3.** Prove `Σ_{J=|j₁−j₂|}^{j₁+j₂} (2J + 1) = (2j₁ + 1)(2j₂ + 1)` algebraically.

<details><summary>Answer</summary>

Take `j₁ ≥ j₂`. The sum has `2j₂ + 1` terms, from `J = j₁ − j₂` to `j₁ + j₂`, forming an arithmetic series. Its average term is the average of the first and the last, `[(2(j₁ − j₂) + 1) + (2(j₁ + j₂) + 1)]/2 = 2j₁ + 1`. Number of terms times average gives `(2j₂ + 1)(2j₁ + 1)`. The program checks the identity for all `j₁, j₂ ≤ 6` in half-integer steps.

</details>

### 3.1.2 Building Coupled States by Hand

The counting argument says which multiplets exist. Constructing them needs only two tools from the first course: the lowering operator and orthogonality.

#### The Top State and the Lowering Operator

The state with the largest `M = j₁ + j₂` is unique, `|j₁ j₁⟩|j₂ j₂⟩`, so it must be the top of the `J = j₁ + j₂` multiplet:

    |j₁+j₂, j₁+j₂⟩ = |j₁ j₁⟩|j₂ j₂⟩.

Apply `J₋ = J₁₋ + J₂₋` to both sides. On the left, `J₋|J M⟩ = √(J(J + 1) − M(M − 1)) |J, M−1⟩` produces the next state of the multiplet. On the right, `J₁₋` lowers the first factor and `J₂₋` the second, each with its own ladder coefficient. Dividing by the left coefficient gives `|J, M−1⟩` in the product basis. Repeating walks the whole multiplet down to `M = −J`.

Lowering cannot leave the multiplet, because `J₋` commutes with `J²`. It also cannot pick up an arbitrary phase, because its matrix elements are fixed real non-negative numbers. Once the top state is chosen, the whole multiplet is determined.

**Example 3.4** (Two spins one-half: triplet and singlet). For `½ ⊗ ½`, `J₋|↑↑⟩ = |↓↑⟩ + |↑↓⟩` and the left side has coefficient `√(1·2 − 1·0) = √2`, so `|1 0⟩ = (|↑↓⟩ + |↓↑⟩)/√2`. Lowering once more gives `|↓↓⟩`. The singlet is the remaining orthogonal state in the `M = 0` subspace. `coupled_basis(0.5, 0.5)` returns:

```text
--- Example 3.4: Two spins one-half: triplet and singlet
|1, +1> = +1.000000 |up up>
|1, 0> = +0.707107 |up dn> +0.707107 |dn up>
|1, -1> = +1.000000 |dn dn>
|0, 0> = +0.707107 |up dn> -0.707107 |dn up>
```

These are the triplet and singlet of the quantum mechanics book, §12.2.2, with the singlet's sign fixed so that the `|↑↓⟩` coefficient is positive. The triplet is symmetric under exchange of the two spins and the singlet antisymmetric. Exercise 3.6 shows that this exchange symmetry alternates with `J` in general.

#### The Next Multiplet by Orthogonality

At `M = j₁ + j₂ − 1` the product space has two states, and lowering has produced one combination of them, the member of the top multiplet. The other combination belongs to `J = j₁ + j₂ − 1` and must be orthogonal to the first, because states with different `J²` eigenvalues are orthogonal. In a two-dimensional space, orthogonality fixes the vector up to a factor `±1`. That state is the top of the second multiplet; lowering generates the rest. At the next `M` there are three product states, two already used by the first two multiplets, and the orthogonal complement is one-dimensional again. The recipe repeats until `J = |j₁ − j₂|`.

**Example 3.5** (1 ⊗ ½ by hand). Start from `|3/2, 3/2⟩ = |1,↑⟩`. With `J₁₋|1⟩ = √2|0⟩` and `J₂₋|↑⟩ = |↓⟩`,

    J₋|1,↑⟩ = √2 |0,↑⟩ + |1,↓⟩,     and on the left   J₋|3/2, 3/2⟩ = √3 |3/2, ½⟩,

so `|3/2, ½⟩ = √(1/3)|1,↓⟩ + √(2/3)|0,↑⟩`. The orthogonal combination is `±(√(2/3)|1,↓⟩ − √(1/3)|0,↑⟩)`. The program does each step with the matrices and compares with `coupled_basis(1, 0.5)`:

```text
--- Example 3.5: 1 x 1/2 by hand
J- |1,up> = 1.000000 |1,dn> + 1.414214 |0,up>   (norm^2 = 3.000000)
|3/2, +1/2> = +0.577350 |1,dn> +0.816497 |0,up>
|1/2, +1/2> = +0.816497 |1,dn> -0.577350 |0,up>
```

Read these as the answer to a physical question. An electron in a `p` orbital with `m_l = 0` and spin up is in the state `|0,↑⟩`. If the fine-structure level is then measured, it is found in `²P₃/₂` with probability `(√(2/3))² = 2/3` and in `²P₁/₂` with probability `1/3` (Exercise 3.8). The coefficients are probability amplitudes for moving between the two descriptions.

#### The Condon–Shortley Phase

Each new multiplet top was fixed only up to a sign, and in general (with complex vectors) up to a phase `e^{iδ}`. Any choice gives a valid orthonormal coupled basis; the choice is a **convention**, and it must be made once and used consistently. The standard is that of Condon and Shortley (1935):

- all coefficients are real;
- the lowering and raising operators have real non-negative matrix elements, as in the first course;
- within each multiplet the top state has a positive component along the product state with the largest `m₁`: `⟨j₁ j₁; j₂ J−j₁|J J⟩ > 0`.

The last rule picks the sign of each multiplet; the others then fix all the rest. A useful image is a building whose floors are numbered from the top: every multiplet is a staircase, and the convention says where the first step of each staircase points.

**Example 3.6** (Two signs for one eigenvector). In the `M = ½` subspace of `1 ⊗ ½`, spanned by `|1,↓⟩` and `|0,↑⟩`, the matrix of `J²` is `2 × 2`. The program builds it and diagonalizes it:

```text
--- Example 3.6: Two signs for one eigenvector
M = +1/2 subspace of 1 x 1/2 (basis |1,dn>, |0,up>):
  J^2 = [[1.750000, 1.414214], [1.414214, 2.750000]]
  eigenvalues 0.750000 (J = 1/2) and 3.750000 (J = 3/2)
  J = 1/2 eigenvector: +/-(+0.816497, -0.577350); Condon-Shortley keeps the + sign
```

The diagonal entries are `l(l + 1) + s(s + 1) + 2m₁m₂`: `2 + 3/4 − 1 = 1.75` and `2 + 3/4 = 2.75`. The off-diagonal `√2` is the flip-flop element `⟨0,↑|J₁₋J₂₊|1,↓⟩ = √2 · 1`. The eigenvalue `3/4 = ½ · 3/2` belongs to `J = ½`, and its eigenvector is fixed only up to sign. A numerical eigensolver may return either sign, and different libraries do. Condon–Shortley keeps the sign with a positive `|1,↓⟩` component, since `m₁ = 1` is the largest `m₁` present. Without such a rule the table would not be reproducible between programs, let alone between books.

#### Exercises

**Exercise 3.4.** Construct the `J = 0` state of two spin-1 particles and read off `⟨1 1; 1 −1|0 0⟩`.

<details><summary>Answer</summary>

Only `M = 0` states can form `J = 0`, so write `|0 0⟩ = a|1,−1⟩ + b|0,0⟩ + c|−1,1⟩` (labels `m₁, m₂`). A `J = 0` state is annihilated by `J₊ = J₁₊ + J₂₊`. With `J₊|1⟩ = 0`, `J₊|0⟩ = √2|1⟩`, `J₊|−1⟩ = √2|0⟩`,

    J₊|0 0⟩ = √2 (a + b) |1,0⟩ + √2 (b + c) |0,1⟩ = 0,

so `b = −c` and `a = −b`. Normalizing, `|0 0⟩ = (|1,−1⟩ − |0,0⟩ + |−1,1⟩)/√3`. The Condon–Shortley rule requires the coefficient of the largest `m₁` (here `a`) to be positive, which this choice satisfies. Hence `⟨1 1; 1 −1|0 0⟩ = 1/√3 = 0.577350`, and the program finds the vector `(0.57735, −0.57735, 0.57735)` in `coupled_basis(1, 1)`.

</details>

**Exercise 3.5.** In `1 ⊗ 1`, lower `|2 2⟩ = |1,1⟩` twice to get `|2 0⟩`, then find `|1 1⟩` by orthogonality and lower it to `|1 0⟩`.

<details><summary>Answer</summary>

`J₋|1,1⟩ = √2(|0,1⟩ + |1,0⟩)` and `J₋|2 2⟩ = 2|2 1⟩`, so `|2 1⟩ = (|1,0⟩ + |0,1⟩)/√2`. Lowering again, `J₋|2 1⟩ = (√2|0,0⟩ + √2|1,−1⟩ + √2|−1,1⟩ + √2|0,0⟩)/√2 = |1,−1⟩ + 2|0,0⟩ + |−1,1⟩`, and `J₋|2 1⟩ = √6|2 0⟩`, so `|2 0⟩ = (|1,−1⟩ + 2|0,0⟩ + |−1,1⟩)/√6`. The orthogonal state at `M = 1` with a positive `|1,0⟩` coefficient is `|1 1⟩ = (|1,0⟩ − |0,1⟩)/√2`. Lowering, `J₋|1 1⟩ = (√2|0,0⟩ + √2|1,−1⟩ − √2|−1,1⟩ − √2|0,0⟩)/√2 = |1,−1⟩ − |−1,1⟩` and `J₋|1 1⟩ = √2|1 0⟩`, so `|1 0⟩ = (|1,−1⟩ − |−1,1⟩)/√2`. The program confirms `(0.707107, 0, −0.707107)` and `(0.408248, 0.816497, 0.408248)` on `|1,−1⟩, |0,0⟩, |−1,1⟩`. Note `⟨1 0; 1 0|1 0⟩ = 0`: a zero that no selection rule on `m` explains (Exercise 3.16 traces it to a symmetry).

</details>

**Exercise 3.6.** For two equal angular momenta `j₁ = j₂ = j`, the exchange operator `P` swaps the two factors. Show that `P|J M⟩ = (−1)^{2j−J}|J M⟩`, and check it for `1 ⊗ 1`.

<details><summary>Answer</summary>

`P` commutes with `J` (it just relabels the two parts), so it acts on each multiplet as a single sign. On the top state `|2j, 2j⟩ = |j⟩|j⟩` it gives `+1`. For lower multiplets use the top state's coefficients: by the swap rule of Sub chapter 3.4, `⟨j m₂; j m₁|J M⟩ = (−1)^{2j−J}⟨j m₁; j m₂|J M⟩`, which says that swapping the labels multiplies the whole state by `(−1)^{2j−J}`. For `1 ⊗ 1` the program finds `+1, −1, +1` for `J = 2, 1, 0`, matching Exercise 3.5 (`|1 0⟩` is antisymmetric, `|2 0⟩` and `|0 0⟩` symmetric). For two spins one-half it gives the symmetric triplet and antisymmetric singlet. For two identical bosons in the same orbital state, the spin state must be symmetric, so two spin-1 bosons in one orbital can only have total spin 2 or 0.

</details>

### 3.1.3 The Clebsch–Gordan Matrix

Every coupled state is a combination of product states. Collecting all the combinations in one matrix makes the structure visible at a glance.

#### Definition and Selection Rules

Insert the completeness relation of the product basis in front of a coupled state:

    |J M⟩ = Σ_{m₁ m₂} |j₁ m₁⟩|j₂ m₂⟩ ⟨j₁ m₁; j₂ m₂|J M⟩.

The numbers `⟨j₁ m₁; j₂ m₂|J M⟩` are the **Clebsch–Gordan coefficients** (named after Alfred Clebsch and Paul Gordan, who studied the corresponding problem for invariants of binary forms). The notation is an inner product: the coefficient is the overlap of the product state `|j₁ m₁⟩|j₂ m₂⟩` with the coupled state `|J M⟩`. Two **selection rules** follow from what we already know:

- `m₁ + m₂ = M`, since `J_z = J₁z + J₂z` is diagonal in both bases;
- `|j₁ − j₂| ≤ J ≤ j₁ + j₂`, with `j₁ + j₂ + J` an integer (the triangle rule).

A coefficient that breaks either rule is zero, and `clebsch_gordan` returns an exact `0.0` for it without consulting any table. It also returns zero when an `m` is not on its ladder, for example a half-integer `m₁` with an integer `j₁`.

**Example 3.7** (Selected coefficients). The program compares four entries with the closed forms found by hand above and evaluates three forbidden ones:

```text
--- Example 3.7: Selected coefficients
<1 +1; 1 -1|0 0> = +0.5773502692   closed form 1/sqrt 3 = +0.5773502692
<1 0; 1 0|0 0> = -0.5773502692   closed form -1/sqrt 3 = -0.5773502692
<1/2 +1/2; 1/2 -1/2|1 0> = +0.7071067812   closed form 1/sqrt 2 = +0.7071067812
<1 0; 1/2 +1/2|3/2 +1/2> = +0.8164965809   closed form sqrt(2/3) = +0.8164965809
forbidden: <1 1; 1 0|1 0> = 0.0 (m1 + m2 != M), <1/2 1/2; 1/2 1/2|0 1> = 0.0 (|M| > J), <1 0; 1 0|3 0> = 0.0 (triangle)
```

The first two come from Exercise 3.4, the third from the triplet of Example 3.4, the fourth from Example 3.5. All agree to the ten digits printed. The minus sign of `⟨1 0; 1 0|0 0⟩` is not a convention: once the first coefficient of the multiplet is positive, `J₊|0 0⟩ = 0` forces the alternation.

#### A Real Orthogonal Matrix

Arrange the coefficients as a square matrix `C` with rows labelled by `(m₁, m₂)` and columns by `(J, M)`. Column `k` is the coupled state `|J M⟩` written in the product basis; that is exactly what `coupled_basis(j1, j2)` returns, with the column labels in the order `J = j₁ + j₂, …, |j₁ − j₂|` and, inside each `J`, `M = J, …, −J`. Because both bases are orthonormal and the Condon–Shortley coefficients are real, `C` is a **real orthogonal matrix**:

    Cᵀ C = I     (the coupled states are orthonormal),
    C Cᵀ = I     (the product states are orthonormal).

In components, `Σ_{m₁m₂} ⟨j₁ m₁; j₂ m₂|J M⟩⟨j₁ m₁; j₂ m₂|J′ M′⟩ = δ_{JJ′}δ_{MM′}` and `Σ_{JM} ⟨j₁ m₁; j₂ m₂|J M⟩⟨j₁ m₁′; j₂ m₂′|J M⟩ = δ_{m₁m₁′}δ_{m₂m₂′}`. The second relation is the inverse expansion: since `C⁻¹ = Cᵀ`, a row of the table gives a product state in the coupled basis,

    |j₁ m₁⟩|j₂ m₂⟩ = Σ_{J M} ⟨j₁ m₁; j₂ m₂|J M⟩ |J M⟩.

Back to the room: the coordinate change between two orthonormal sets of axes is a rotation (or a reflection), and its matrix read by columns gives the new axes in the old coordinates, read by rows the old axes in the new. Nothing about lengths or angles changes, which is why the squares of the coefficients in each row and each column add up to one.

**Example 3.8** (The 1 ⊗ ½ table). The program prints the whole matrix of `coupled_basis(1, 0.5)` and checks both orthogonality relations:

```text
--- Example 3.8: The 1 x 1/2 table
  m1, m2  |   3/2,+3/2   3/2,+1/2   3/2,-1/2   3/2,-3/2   1/2,+1/2   1/2,-1/2
  +1, +1/2 |  +1.000000  +0.000000  +0.000000  +0.000000  +0.000000  +0.000000
  +1, -1/2 |  +0.000000  +0.577350  +0.000000  +0.000000  +0.816497  +0.000000
   0, +1/2 |  +0.000000  +0.816497  +0.000000  +0.000000  -0.577350  +0.000000
   0, -1/2 |  +0.000000  +0.000000  +0.816497  +0.000000  +0.000000  +0.577350
  -1, +1/2 |  +0.000000  +0.000000  +0.577350  +0.000000  +0.000000  -0.816497
  -1, -1/2 |  +0.000000  +0.000000  +0.000000  +1.000000  +0.000000  +0.000000
nonzero entries 10 = 1 + 4 + 4 + 1;  max |C^T C - I|, |C C^T - I| < 1e-14
```

Most of the 36 entries vanish. Reordering the rows and columns by `M` would make `C` block diagonal, with blocks of size `n(M) = 1, 2, 2, 1`; the ten non-zero entries are the `1 + 4 + 4 + 1` positions of those blocks. Each `2 × 2` block is itself an orthogonal matrix. The `M = −½` block is the `M = +½` block with the weights `1/3` and `2/3` exchanged, a reflection of the whole table through `M = 0`: the state `|3/2, −½⟩` is mostly `|0,↓⟩`, just as `|3/2, ½⟩` is mostly `|0,↑⟩`. The sign of the `J = ½` column also moves: at `M = +½` the minus sign sits on `|0,↑⟩`, at `M = −½` on `|−1,↑⟩`, as lowering from the top requires.

#### Exercises

**Exercise 3.7.** Use the table to write the product state `|1,↓⟩` (that is, `m₁ = 1`, `m₂ = −½`) in the coupled basis. What is the probability that a measurement of `J²` gives `15/4`?

<details><summary>Answer</summary>

Read the second row: `|1,↓⟩ = √(1/3)|3/2, ½⟩ + √(2/3)|½, ½⟩`, with coefficients `+0.577350` and `+0.816497`. The probability of `J = 3/2` is `1/3`. Only `M = ½` states appear, since `M = m₁ + m₂ = ½` is sharp in the product state.

</details>

**Exercise 3.8.** An electron has `m_l = 0` and spin up. Find the probabilities of `J = 3/2` and `J = ½`, and `⟨J²⟩`. Check `⟨J²⟩` against the diagonal entry of Example 3.6.

<details><summary>Answer</summary>

From the third row, `|0,↑⟩ = √(2/3)|3/2, ½⟩ − √(1/3)|½, ½⟩`, so `P(3/2) = 2/3` and `P(½) = 1/3`. Then `⟨J²⟩ = (2/3)(15/4) + (1/3)(3/4) = 2.5 + 0.25 = 2.75`, which is the diagonal entry `⟨0,↑|J²|0,↑⟩ = 2.75` of Example 3.6. The program checks all three numbers.

</details>

**Exercise 3.9.** Predict the number of non-zero entries of the `9 × 9` table of `1 ⊗ 1` before printing it.

<details><summary>Answer</summary>

The `M` blocks have sizes `n(M) = 1, 2, 3, 2, 1`, so at most `1 + 4 + 9 + 4 + 1 = 19` entries can be non-zero. Exercise 3.5 found one accidental zero inside a block, `⟨1 0; 1 0|1 0⟩ = 0`, and no other, so the table has 18 non-zero entries, as the program confirms.

</details>

## 3.2 Computing the Coefficients

Building tables by hand is instructive for `1 ⊗ ½` and tedious for `3/2 ⊗ 2`, whose table has 400 entries. This sub chapter gives two independent ways to compute any coefficient: a numerical construction that mirrors the hand method, and Racah's closed formula. Agreement between the two, over thousands of coefficients, is the strongest check that both the convention and the code are right. The sub chapter ends with the 3j symbol, a repackaging of the coefficients that makes their symmetries visible.

### 3.2.1 The Algorithm in `coupled_basis`

The hand method had two steps: find the top state of each multiplet, then lower. The module automates both, replacing "orthogonal to everything found so far" by a small eigenvalue problem.

#### Diagonalize J² Where Each J Appears Once

The top state of the multiplet `J` has `M = J`. In the subspace of product states with `M = J`, every multiplet with `J′ ≥ J` has exactly one member, so `J²` restricted to that subspace has the eigenvalues `J′(J′ + 1)` for `J′ = J, J + 1, …, j₁ + j₂`, each **once**. The smallest of them, `J(J + 1)`, is non-degenerate, so its eigenvector is unique up to sign, and it is the top state we want. No explicit orthogonalization is needed; the eigensolver does it. The heart of `_coupled_basis_cached` in `aqm.py` reads:

```python
while big_j >= abs(j1 - j2) - 1e-9:
    idx = np.flatnonzero(np.abs(mtot - big_j) < 1e-9)        # product states with M = J
    w, v = linalg.eigh(j2op[np.ix_(idx, idx)])                # J^2 in that subspace
    k = np.argmin(np.abs(w - big_j * (big_j + 1)))            # the eigenvalue J(J+1)
    top = np.zeros(d1 * d2, dtype=complex)
    top[idx] = v[:, k]
    lead = idx[np.argmax(m1[idx])]                            # the component with the largest m1
    top *= np.conj(top[lead]) / abs(top[lead])                # Condon-Shortley sign
    state, m = top, big_j
    while m >= -big_j - 1e-9:                                 # lower through the multiplet
        cols.append(state); labels.append((big_j, m))
        if m - 1 >= -big_j - 1e-9:
            state = jminus @ state / np.sqrt(big_j * (big_j + 1) - m * (m - 1))
        m -= 1
    big_j -= 1
```

The result is cached by `lru_cache`, so `clebsch_gordan` can look up single entries cheaply after the first call for a given `(j₁, j₂)`.

**Example 3.9** (The top-M subspaces of 3/2 ⊗ 2). For each `J`, the program forms the `M = J` subspace and lists the eigenvalues of `J²` there:

```text
--- Example 3.9: The top-M subspaces of 3/2 x 2
M = 7/2: subspace dimension 1, J^2 eigenvalues 15.7500; picked J(J+1) = 15.7500
M = 5/2: subspace dimension 2, J^2 eigenvalues 8.7500, 15.7500; picked J(J+1) = 8.7500
M = 3/2: subspace dimension 3, J^2 eigenvalues 3.7500, 8.7500, 15.7500; picked J(J+1) = 3.7500
M = 1/2: subspace dimension 4, J^2 eigenvalues 0.7500, 3.7500, 8.7500, 15.7500; picked J(J+1) = 0.7500
```

The subspace dimension grows by one at each step, the staircase of Example 3.3, and each new eigenvalue is the new multiplet. Neighbouring eigenvalues differ by `(J + 1)(J + 2) − J(J + 1) = 2(J + 1) ≥ 2`, so the selection by `argmin` can never confuse two of them. The largest problem solved is `4 × 4`, rather than the full `20 × 20` space, where every eigenvalue would be degenerate.

#### Lowering, Normalizing and Fixing the Sign

After the top state, each column comes from the previous one by `J₋|J M⟩/√(J(J + 1) − M(M − 1))`. Two properties are worth checking for every table: the columns are eigenvectors of `J²` and `J_z` with the labelled eigenvalues, and `J₋` connects consecutive columns with exactly the Condon–Shortley coefficient. The sign convention says that the top state's component along the largest `m₁` is positive. It has a striking consequence for the whole top state. Applying `J₊ = J₁₊ + J₂₊` to `|J J⟩ = Σ c_{m₁}|m₁⟩|J − m₁⟩` must give zero; collecting the coefficient of `|μ⟩|J + 1 − μ⟩` gives the two-term recursion

    c_{μ−1} a(j₁, μ − 1) + c_μ a(j₂, J − μ) = 0,      a(j, m) = √(j(j + 1) − m(m + 1)),

so consecutive coefficients have opposite signs, and none can vanish within the allowed range. With the first one positive, the sign of `⟨j₁ m₁; j₂ J−m₁|J J⟩` is `(−1)^{j₁−m₁}`.

**Example 3.10** (Residuals of all sixteen tables). For every pair `j₁, j₂ ∈ {½, 1, 3/2, 2}` the program applies `J²`, `J_z` and `J₋` to the columns of `coupled_basis`:

```text
--- Example 3.10: Residuals of all sixteen tables
j1, j2 in {1/2, 1, 3/2, 2}: max |J^2 C - C J(J+1)| < 1e-12, max |J_z C - C M| < 1e-12
  max |J- |J M> - sqrt(J(J+1) - M(M-1)) |J M-1>| < 1e-12, max |C^T C - I| < 1e-13
```

**Example 3.11** (The sign pattern of the top states). It then tests the alternating-sign prediction on every top state of the sixteen tables, and prints one:

```text
--- Example 3.11: The sign pattern of the top states
<j1 m1; j2 J-m1|J J> over all sixteen tables: 96 coefficients, all nonzero with sign (-1)^(j1-m1): yes
  3/2 x 2, |3/2, 3/2>: m1 = +3/2: +0.447214, m1 = +1/2: -0.632456, m1 = -1/2: +0.632456
```

The residuals are at the level of rounding, so each column is an exact coupled state. The 96 top-state coefficients all alternate as the recursion predicts; in the printed state, `+1/√5, −√(2/5), +√(2/5)`. The alternation is also a picture: the top state of a lower multiplet is the vector most "anti-aligned" with the multiplets above it, and anti-alignment shows up as alternating signs, just as the singlet `(|↑↓⟩ − |↓↑⟩)/√2` is the anti-aligned partner of the triplet.

#### Exercises

**Exercise 3.10.** Why does `coupled_basis` not simply diagonalize `J²` on the whole product space and read off its eigenvectors as the columns?

<details><summary>Answer</summary>

On the whole space each eigenvalue `J(J + 1)` is `(2J + 1)`-fold degenerate. An eigensolver may return any orthonormal basis of a degenerate eigenspace, and in general its vectors are mixtures of different `M`, not eigenvectors of `J_z`. Even if one diagonalized `J² + εJ_z` to break the degeneracy, each column would carry an arbitrary sign, and the relative signs within a multiplet, which the convention fixes through `J₋`, would be lost. Working in the `M = J` subspace, where `J(J + 1)` is non-degenerate, and generating the rest with `J₋` fixes everything except one sign per multiplet, which the Condon–Shortley rule then fixes.

</details>

**Exercise 3.11.** Use the recursion above to construct `|½, ½⟩` of `1 ⊗ ½` without lowering anything, and compare with Example 3.5.

<details><summary>Answer</summary>

Here `J = ½`, and `m₁ = 1, 0` (with `m₂ = −½, +½`). Take `μ = 1`: `c₀ a(1, 0) + c₁ a(½, −½) = 0`, with `a(1, 0) = √2` and `a(½, −½) = 1`. So `c₀/c₁ = −1/√2`. Normalizing with `c₁ > 0`: `c₁ = √(2/3)`, `c₀ = −√(1/3)`, which is Example 3.5's `|½, ½⟩ = √(2/3)|1,↓⟩ − √(1/3)|0,↑⟩`. The program finds the ratio `−0.707107`.

</details>

### 3.2.2 Racah's Closed Form

Closed formulas for every coefficient were found by Wigner and by van der Waerden in the early 1930s; Racah (1942) gave the symmetric form used here. It is the independent check the program uses against the diagonalization.

#### The Formula and How to Read It

For `m₁ + m₂ = M` and `(j₁, j₂, J)` obeying the triangle rule,

    ⟨j₁ m₁; j₂ m₂|J M⟩ = √[ (2J+1) (J+j₁−j₂)! (J−j₁+j₂)! (j₁+j₂−J)! / (j₁+j₂+J+1)! ]
                          × √[ (J+M)! (J−M)! (j₁−m₁)! (j₁+m₁)! (j₂−m₂)! (j₂+m₂)! ]
                          × Σ_k (−1)^k / [ k! (j₁+j₂−J−k)! (j₁−m₁−k)! (j₂+m₂−k)! (J−j₂+m₁+k)! (J−j₁−m₂+k)! ].

The sum runs over all integers `k` for which every factorial argument is non-negative. Three features are worth noticing. Every factorial argument is an integer, even when the `j` and `m` are half-integers, because the triangle rule and `m ≡ j (mod 1)` make each combination whole. The square of the prefactor is a rational number and the sum is rational, so every coefficient is the square root of a rational number with a sign; this is why tables can be printed exactly as `√(2/3)`, `−√(1/6)` and so on. And the alternating sign `(−1)^k` makes the formula numerically delicate for large `j`: terms of size `10²⁰` can cancel to a result of order one, losing all digits in floating point. The diagonalization has no such cancellation, which is one reason the module uses it. For small `j`, with exact factorials, Racah's formula is ideal as an independent check.

**Example 3.12** (Racah's formula by hand). For `⟨1 0; ½ ½|3/2 ½⟩`, `j₁ + j₂ − J = 0`, so only `k = 0` contributes. The first prefactor is `4 · 2! 1! 0!/4! = 1/3`, the second `2! 1! 1! 1! 0! 1! = 2`, so the prefactor squared is `2/3`; the `k = 0` term is `1/(0! 1! 1! 1! 0!) = 1`. For `⟨1 0; 1 0|0 0⟩`, `j₁ + j₂ − J = 2`, but `k = 0` and `k = 2` give negative arguments, leaving `k = 1` with the term `−1/(1! 1! 0! 0! 0! 0!) = −1`. The program does the same with exact fractions:

```text
--- Example 3.12: Racah's formula by hand
<1 0; 1/2 +1/2|3/2 +1/2>: prefactor^2 = 2/3, terms k=0: 1  ->  +0.816497  (module +0.816497)
<1 0; 1 0|0 0>: prefactor^2 = 1/3, terms k=1: -1  ->  -0.577350  (module -0.577350)
```

The minus sign of `⟨1 0; 1 0|0 0⟩` appears here as the `(−1)^k` of the one surviving term. In the hand construction of Exercise 3.4 it appeared as the alternation forced by `J₊|0 0⟩ = 0`. Two very different routes give the same sign, because Racah built the Condon–Shortley convention into his formula.

#### Two Methods, 2916 Coefficients

**Example 3.13** (Two methods, 2916 coefficients). The program builds all sixteen tables with `j₁, j₂ ∈ {½, 1, 3/2, 2}` by diagonalization and compares every entry, zero or not, with Racah's formula:

```text
--- Example 3.13: Two methods, 2916 coefficients
CG matrices for j1, j2 in {1/2, 1, 3/2, 2}: max |C^T C - I| < 1e-13, max deviation from Racah's formula < 1e-13 over 2916 coefficients
  2916 = (2^2 + 3^2 + 4^2 + 5^2)^2 = 2916
```

A table for `j₁ ⊗ j₂` has `[(2j₁ + 1)(2j₂ + 1)]²` entries; summing over the sixteen pairs gives `(4 + 9 + 16 + 25)² = 54² = 2916`. Agreement to `10⁻¹³` everywhere tests three things at once: that the eigenvectors are right, that the normalizations of the lowering steps are right, and that the module's sign rule is the same convention as Racah's. A single wrong sign in any multiplet would show up as a deviation of order one.

#### Closed Forms for j₂ = ½ and for J = 0

Two families of coefficients are needed so often that their closed forms are worth memorizing. Adding a spin one-half to any `j₁` gives `J = j₁ ± ½`, and

    ⟨j₁ M−½; ½ ½|j₁+½ M⟩ = √[(j₁ + M + ½)/(2j₁ + 1)],     ⟨j₁ M+½; ½ −½|j₁+½ M⟩ = √[(j₁ − M + ½)/(2j₁ + 1)],
    ⟨j₁ M−½; ½ ½|j₁−½ M⟩ = −√[(j₁ − M + ½)/(2j₁ + 1)],    ⟨j₁ M+½; ½ −½|j₁−½ M⟩ = √[(j₁ + M + ½)/(2j₁ + 1)].

These are the spin–orbit states `|l ½; j m_j⟩` of every one-electron atom, with `j₁ = l`. Coupling two equal angular momenta to zero gives

    ⟨j m; j −m|0 0⟩ = (−1)^{j−m}/√(2j + 1),

an equal-weight superposition with alternating signs, of which the singlet and Exercise 3.4's state are the cases `j = ½` and `j = 1`.

**Example 3.14** (Closed forms for j₂ = ½ and for J = 0). The program checks the first family for `j₁ = ½, 1, …, 4` and the second for `j = 0, ½, …, 4`, and prints two coefficients of a `d` electron:

```text
--- Example 3.14: Closed forms for j2 = 1/2 and for J = 0
j2 = 1/2, j1 = 1/2 ... 4: 160 coefficients, max deviation from sqrt((j1 +- M + 1/2)/(2j1 + 1)) < 1e-13
J = 0, j = 0 ... 4: 45 coefficients, max deviation from (-1)^(j-m)/sqrt(2j + 1) < 1e-13
  d electron: <2 0; 1/2 1/2|5/2 1/2> = 0.774597 = sqrt(3/5), <2 1; 1/2 -1/2|5/2 1/2> = 0.632456 = sqrt(2/5)
```

The `j₂ = ½` formulas have a simple reading. In `|j₁ + ½, M⟩` the weight of spin up is `(j₁ + M + ½)/(2j₁ + 1)`, which grows linearly with `M` from `0` at the bottom, `M = −(j₁ + ½)`, to `1` at the top: the more the total points up, the more the spin does. In the `J = 0` state each `m` has the same weight `1/(2j + 1)`. A state of zero total angular momentum has no preferred direction, so it cannot favour any `m` of its parts.

#### Exercises

**Exercise 3.12.** Evaluate `⟨½ ½; ½ −½|1 0⟩` from Racah's formula by hand.

<details><summary>Answer</summary>

`J = 1`, so `j₁ + j₂ − J = 0` and only `k = 0` survives. The first prefactor is `3 · 1! 1! 0!/3! = ½`, the second `1! 1! 0! 1! 1! 0! = 1`, so the prefactor is `1/√2`. The `k = 0` term has arguments `0, 0, 0, 1, 1` and equals `1`. Result: `1/√2`, the triplet coefficient of Example 3.4. The program finds prefactor squared `1/2` and the single term `1`.

</details>

**Exercise 3.13.** List the distinct values of the squared coefficients in the `1 ⊗ 1` table. Why must they be rational?

<details><summary>Answer</summary>

From Exercises 3.4 and 3.5 and the top states: `1, 1/2, 1/3, 1/6, 2/3`. Racah's formula gives each coefficient as the square root of a rational prefactor times a rational sum, so its square is rational. The algebraic reason is the same: the matrix elements of `J±` are square roots of integers, and the coefficients come from repeated lowering and normalization, which keep squares rational.

</details>

**Exercise 3.14.** Write `|3/2, ½⟩` of `2 ⊗ ½` (a `d` electron with `j = 3/2`) in the product basis.

<details><summary>Answer</summary>

With `j₁ = 2`, `M = ½`, `J = j₁ − ½`: `⟨2 0; ½ ½|3/2 ½⟩ = −√((2 − ½ + ½)/5) = −√(2/5)` and `⟨2 1; ½ −½|3/2 ½⟩ = √((2 + ½ + ½)/5) = √(3/5)`. So `|3/2, ½⟩ = √(3/5)|1,↓⟩ − √(2/5)|0,↑⟩`, orthogonal to Example 3.14's `|5/2, ½⟩ = √(2/5)|1,↓⟩ + √(3/5)|0,↑⟩`. The program prints `−0.632456` and `+0.774597`.

</details>

### 3.2.3 Wigner 3j Symbols

The Clebsch–Gordan coefficient treats its three angular momenta unequally: two are coupled, one is the result. Wigner's 3j symbol treats them alike.

#### A Symmetric Repackaging

Coupling `j₁` and `j₂` to `j₃` is the same as coupling `j₁`, `j₂` and `j₃` to a total of zero, after reversing the direction of `j₃`. That suggests putting all three on an equal footing. The **3j symbol** is defined by

    ( j₁ j₂ j₃ ; m₁ m₂ m₃ ) = (−1)^{j₁−j₂−m₃} ⟨j₁ m₁; j₂ m₂|j₃ −m₃⟩ / √(2j₃ + 1),

and `wigner_3j` implements exactly this line. Its selection rules are now symmetric: `m₁ + m₂ + m₃ = 0`, and each `j` lies between the difference and the sum of the other two. Its symmetries are:

- an **even** (cyclic) permutation of the columns leaves it unchanged;
- an **odd** permutation (swapping two columns) multiplies it by `(−1)^{j₁+j₂+j₃}`;
- reversing all `m`, `m_i → −m_i`, also multiplies it by `(−1)^{j₁+j₂+j₃}`.

The phase and the `1/√(2j₃ + 1)` are exactly what is needed to make these rules hold. A useful corollary: if `j₁ + j₂ + j₃` is odd, a symbol with all `m = 0` equals minus itself under the `m` flip, so it vanishes. That explains the accidental zero `⟨1 0; 1 0|1 0⟩ = 0` of Exercise 3.5 (Exercise 3.16).

**Example 3.15** (Symmetries of the 3j symbol). The program evaluates every allowed symbol with all `j ≤ 2` and applies the three rules:

```text
--- Example 3.15: Symmetries of the 3j symbol
all 3j symbols with j1, j2, j3 <= 2: 303 symbols
  max change under cyclic permutations < 1e-13; odd permutations and m -> -m give (-1)^(j1+j2+j3) times the symbol: deviation < 1e-13
```

Each test calls `wigner_3j` with the columns in a different order, so it reaches into a different Clebsch–Gordan table (`j₂ ⊗ j₃` instead of `j₁ ⊗ j₂`, for example). The symmetries therefore check relations *between* tables, which the orthogonality of a single table cannot test. In particular, the odd-permutation rule contains the swap rule `⟨j₂ m₂; j₁ m₁|J M⟩ = (−1)^{j₁+j₂−J}⟨j₁ m₁; j₂ m₂|J M⟩` of Sub chapter 3.4.

#### Orthogonality of the 3j Symbols

The orthogonality of the Clebsch–Gordan matrix becomes, in 3j language,

    Σ_{m₁ m₂} ( j₁ j₂ j₃ ; m₁ m₂ m₃ )( j₁ j₂ j₃′ ; m₁ m₂ m₃′ ) = δ_{j₃j₃′} δ_{m₃m₃′} / (2j₃ + 1),
    Σ_{j₃ m₃} (2j₃ + 1) ( j₁ j₂ j₃ ; m₁ m₂ m₃ )( j₁ j₂ j₃ ; m₁′ m₂′ m₃ ) = δ_{m₁m₁′} δ_{m₂m₂′}.

The factor `1/(2j₃ + 1)` is the price of the symmetric normalization: the 3j symbols are the Clebsch–Gordan coefficients divided by `√(2j₃ + 1)`, so their squares sum to `1/(2j₃ + 1)` instead of 1.

**Example 3.16** (Orthogonality of the 3j symbols for 3/2 ⊗ 2). The program checks both relations for `j₁ = 3/2`, `j₂ = 2`, over all `j₃`, `j₃′` and all `m`:

```text
--- Example 3.16: Orthogonality of the 3j symbols for 3/2 x 2
sum over m1, m2 of (j1 j2 j3; m1 m2 m3)(j1 j2 j3'; m1 m2 m3') = delta delta/(2j3 + 1): 400 cases, max deviation < 1e-13
sum over j3, m3 of (2j3 + 1)(j1 j2 j3; m1 m2 m3)(j1 j2 j3; m1' m2' m3) = delta delta: 400 cases, max deviation < 1e-13
```

Each relation has 400 cases, because there are 20 values of `(j₃, m₃)` and 20 of `(m₁, m₂)`. They are `Cᵀ C = I` and `C Cᵀ = I` for the `20 × 20` table of `3/2 ⊗ 2`, in disguise.

#### Exercises

**Exercise 3.15.** Evaluate the 3j symbol `(1 1 1; 1 −1 0)` and check the orthogonality sum `Σ_{m₁} (1 1 1; m₁ −m₁ 0)² = 1/3`.

<details><summary>Answer</summary>

By definition `(1 1 1; 1 −1 0) = (−1)^{1−1−0} ⟨1 1; 1 −1|1 0⟩/√3`. Exercise 3.5 gave `|1 0⟩ = (|1,−1⟩ − |−1,1⟩)/√2`, so `⟨1 1; 1 −1|1 0⟩ = 1/√2`, and the symbol is `1/√6 = 0.408248`. The three terms of the sum are `(1/√6)² = 1/6`, `(1 1 1; 0 0 0)² = 0` and `(1 1 1; −1 1 0)² = 1/6`, so the sum is `1/3 = 1/(2j₃ + 1)`, the first orthogonality relation with `j₃ = j₃′ = 1`, `m₃ = m₃′ = 0`. The program finds `0.408248` from `wigner_3j` and from Racah's formula, and the sum `0.333333`.

</details>

**Exercise 3.16.** Show that `(1 1 1; 0 0 0) = 0` and compute `(1 1 2; 0 0 0)`. Why does a symbol `(l l′ L; 0 0 0)` vanish whenever `l + l′ + L` is odd, and where does that matter?

<details><summary>Answer</summary>

Reversing all `m` leaves `(l l′ L; 0 0 0)` unchanged but multiplies it by `(−1)^{l+l′+L}`; if that is `−1`, the symbol equals its own negative and vanishes. So `(1 1 1; 0 0 0) = 0`, which is `⟨1 0; 1 0|1 0⟩ = 0`. For `(1 1 2; 0 0 0)`: `⟨1 0; 1 0|2 0⟩ = 2/√6 = √(2/3)` from Exercise 3.5, and the symbol is `(−1)^0 √(2/3)/√5 = √(2/15) = 0.365148`. These symbols appear in the integral of three spherical harmonics, `∫Y_{l′m′}* Y_{1q} Y_{lm} dΩ ∝ (l′ 1 l; 0 0 0)`, so they carry the parity selection rule of Chapter 2: a dipole transition needs `l + 1 + l′` even, that is `Δl` odd. Combined with the triangle rule, `Δl = ±1`.

</details>

## 3.3 Tensor Operators and the Wigner–Eckart Theorem

So far the coefficients have described states. Their deeper use is for operators. A dipole moment, a position, a quadrupole tensor: each has components that rotate into one another in a definite way, and that fact alone fixes how their matrix elements depend on the magnetic quantum numbers. This sub chapter defines such operators, proves that their matrix elements factor into geometry times physics, and applies the result to the Landé factor.

### 3.3.1 Spherical Tensor Operators

A vector operator is three operators that rotate like the components of a vector. The useful generalization classifies operators by how they rotate, just as states are classified by `j`.

#### From Rotating States to Rotating Operators

A state of angular momentum `k` has `2k + 1` components `|k q⟩`, which a rotation mixes among themselves with the matrix `D^{(k)}` (Chapter 2). A **spherical tensor operator of rank `k`** is a set of `2k + 1` operators `T_q`, `q = k, …, −k`, that rotations mix in the same way: `U(R) T_q U(R)† = Σ_{q′} T_{q′} D^{(k)}_{q′q}(R)`. For an infinitesimal rotation this is equivalent to commutation relations with the generators, which are the ones to remember:

    [J_z, T_q] = q T_q,      [J_±, T_q] = √(k(k + 1) − q(q ± 1)) T_{q±1}.

Compare `J_z|k q⟩ = q|k q⟩` and `J_±|k q⟩ = √(k(k + 1) − q(q ± 1))|k, q ± 1⟩`: the commutator with `J` acts on a tensor operator exactly as `J` acts on a state. A **scalar** (rank 0) commutes with `J`; the Hamiltonian of an isolated system is one. A **vector** operator has rank 1.

Which `J` is meant matters. An operator can be a tensor with respect to one angular momentum and not another, and the theorem below uses the `J` that labels the states.

**Example 3.17** (J and L are vector operators; L is not one with respect to S). The program forms the spherical components (defined in the next topic) with `spherical_components` and measures the largest violation of the commutation rules:

```text
--- Example 3.17: J and L are vector operators; L is not one with respect to S
J_q of j = 3/2 with respect to J:              max residual < 1e-13
L_q on 1 x 1/2 with respect to J = L + S:      max residual < 1e-13
S_q on 1 x 1/2 with respect to J = L + S:      max residual < 1e-13
L_q on 1 x 1/2 with respect to S alone:        max residual 1.414214
```

`L` is a vector with respect to `J = L + S` because `S` commutes with `L` and adds nothing to the commutators. With respect to `S` alone, `L` is a set of three scalars: `[S_±, L_0] = 0`, where the rule demands `√2 L_{±1}`, whose largest element is `1`. That is the residual `√2`.

#### Spherical Components of a Vector

The Cartesian components `V_x, V_y, V_z` do not satisfy `[J_z, T_q] = qT_q`; the combinations that do are

    V_{+1} = −(V_x + iV_y)/√2,      V₀ = V_z,      V_{−1} = (V_x − iV_y)/√2.

This is what `spherical_components(vx, vy, vz)` returns, as a dictionary keyed by `q`. The minus sign on `V_{+1}` is the Condon–Shortley phase again: it makes `V_{±1}`, `V₀` match `Y_{1,±1}`, `Y_{10}` with their standard signs, so that the position vector is `r_q = r √(4π/3) Y_{1q}(θ, φ)`. The quantum mechanics book, §9.1.2, met the same minus sign in `Y_1^1 ∝ −(x + iy)/√2`.

**Example 3.18** (Position as a rank-1 tensor). For a unit vector at `θ = 0.7`, `φ = 1.3`, the program passes `x, y, z` as `1 × 1` matrices to `spherical_components` and compares with the explicit `Y_{1q}`:

```text
--- Example 3.18: Position as a rank-1 tensor
unit vector at theta = 0.7, phi = 1.3:
  r_+1 = -0.121854 -0.438930i   sqrt(4 pi/3) Y_1^+1 = -0.121854 -0.438930i
  r_0  = +0.764842 +0.000000i   sqrt(4 pi/3) Y_1^0  = +0.764842 +0.000000i
  r_-1 = +0.121854 -0.438930i   sqrt(4 pi/3) Y_1^-1 = +0.121854 -0.438930i
```

This identity is why the electric-dipole operator `−e r` is a rank-1 tensor, and why its matrix elements between atomic states contain the integral of three spherical harmonics of Exercise 3.16.

#### Tensors of Higher Rank

Higher ranks are built from lower ones by coupling, exactly as states are: two vectors `U` and `V` combine into `T^{(k)}_q = Σ ⟨1 q₁; 1 q₂|k q⟩ U_{q₁} V_{q₂}` with `k = 0, 1, 2`. The `k = 0` part is the scalar product, `U·V = Σ_q (−1)^q U_q V_{−q}` (Exercise 3.18); the `k = 1` part is the cross product; the `k = 2` part is a symmetric traceless tensor such as the electric quadrupole moment. A quick construction starts from the top component and lowers with the commutator rule: `T_{q−1} = [J₋, T_q]/√(k(k + 1) − q(q − 1))`.

**Example 3.19** (A rank-2 tensor built from J). Start from `T₂ = J₊²`, which satisfies `[J_z, T₂] = 2T₂` and `[J₊, T₂] = 0`, and lower four times on `j = 3/2`. Working the commutators by hand gives `T₁ = −(J_z J₊ + J₊ J_z)` and `T₀ = √(2/3)(3J_z² − J²)`:

```text
--- Example 3.19: A rank-2 tensor built from J
j = 3/2: T_2 = J+^2, T_(q-1) = [J-, T_q]/sqrt(6 - q(q-1))
  max |T_0 - sqrt(2/3)(3 J_z^2 - J^2)| < 1e-13;  max |T_-2 - J-^2| < 1e-13
  rank-2 commutation rules: max residual < 1e-12
  diagonal of T_0 (m = 3/2 ... -3/2): +2.449490, -2.449490, -2.449490, +2.449490
```

`T₀ ∝ 3J_z² − J²` is the operator of a nuclear quadrupole moment, and its diagonal `√(2/3)(3m² − 15/4) = ±√6` distinguishes `|m| = 3/2` from `|m| = ½`: a quadrupole sees the shape of the state's distribution, prolate or oblate, not which way it points.

#### Exercises

**Exercise 3.17.** Given `[J_i, V_j] = i ε_ijk V_k` (the Cartesian definition of a vector operator), show that `[J_z, V_{±1}] = ±V_{±1}` and `[J₊, V₀] = √2 V_{+1}`.

<details><summary>Answer</summary>

`[J_z, V_x ± iV_y] = iV_y ± i(−iV_x) = ±(V_x ± iV_y)`, and the factor `∓1/√2` passes through. For the second, `[J₊, V_z] = [J_x, V_z] + i[J_y, V_z] = −iV_y + i(iV_x) = −(V_x + iV_y) = √2 V_{+1}`, and `√(1·2 − 0·1) = √2` is the rule's coefficient. Without the minus sign in `V_{+1}` the last relation would come out with the wrong sign: that is why the sign is there.

</details>

**Exercise 3.18.** Show that `Σ_q (−1)^q L_q S_{−q} = L·S`, and find the eigenvalues of `L·S` on `1 ⊗ ½` from `J² = L² + S² + 2L·S`.

<details><summary>Answer</summary>

`L₀S₀ = L_z S_z` and `−L_{+1}S_{−1} − L_{−1}S_{+1} = [(L_x + iL_y)(S_x − iS_y) + (L_x − iL_y)(S_x + iS_y)]/2 = L_xS_x + L_yS_y`. The sum is `L·S`. From `L·S = [J(J + 1) − 2 − 3/4]/2` it is `½` for `J = 3/2` (four states) and `−1` for `J = ½` (two states), so the spin–orbit coupling `ζ L·S` splits a `p` level by `3ζ/2`, the `²P₃/₂` above `²P₁/₂` for `ζ > 0`. The program finds `−1` twice and `+½` four times.

</details>

### 3.3.2 The Wigner–Eckart Theorem

Here is the payoff of the machinery. For a rank-`k` tensor `T` and two multiplets `J` and `J′`, there are `(2J + 1)(2k + 1)(2J′ + 1)` matrix elements `⟨α′J′M′|T_q|αJM⟩`. The theorem says that one number determines them all.

#### Geometry Times Physics

The **Wigner–Eckart theorem** (Eckart 1930; Wigner 1959) states

    ⟨α′J′M′|T_q|αJM⟩ = ⟨J M; k q|J′ M′⟩ ⟨α′J′‖T‖αJ⟩ / √(2J′ + 1).

Here `α` and `α′` stand for all the other quantum numbers (radial, orbital, spin) that the states carry. The Clebsch–Gordan coefficient carries the whole dependence on `M`, `q` and `M′`: the *geometry*, the same for every tensor of rank `k`. The **reduced matrix element** `⟨α′J′‖T‖αJ⟩` carries the *physics*: the radial integrals, the strength of the interaction, everything that distinguishes a dipole moment from a magnetic moment. It is independent of `M`, `q` and `M′`.

An analogy: a lamp in a room casts shadows whose shapes depend only on where the lamp is relative to each object, while how bright everything looks depends only on the bulb. Changing the bulb (the operator) scales all brightnesses by one factor; moving around the room (changing `M`, `q`, `M′`) changes only the geometry, the same for every bulb.

The reason is that `T_q|αJM⟩` transforms under rotations exactly like the product state `|k q⟩|J M⟩` (the commutation relations say so). Combining these with Clebsch–Gordan coefficients produces vectors that transform like `|J′ M′⟩`. Their overlap with a genuine `|α′J′M′⟩` cannot depend on `M′`, because rotations connect all `M′` of a multiplet with the same matrices for both, so the overlap is a single number times `δ` functions. Undoing the coupling with the orthogonality of the coefficients gives the theorem.

**Example 3.20** (L on (l = 1) ⊗ (s = ½) reduces to four numbers). `L` acts on the first factor of `1 ⊗ ½`, so it is a vector with respect to `J` (Example 3.17). The program writes its spherical components in the coupled basis, `Cᵀ L_q C`, divides every non-zero element by `⟨J M; 1 q|J′ M′⟩/√(2J′ + 1)`, and collects the ratios by block:

```text
--- Example 3.20: L on (l = 1) x (s = 1/2) reduces to four numbers
Wigner-Eckart for L on (l=1) x (s=1/2): <J'||L||J> = (1.5,1.5) +2.581989, (1.5,0.5) +1.154701, (0.5,1.5) -1.154701, (0.5,0.5) +1.632993; spread of the ratios < 1e-13
  elements per block (all M, M', q): (1.5,1.5) 48, (1.5,0.5) 24, (0.5,1.5) 24, (0.5,0.5) 12; allowed by the CG coefficient: 10, 6, 6, 4
  projection theorem <3/2||L||3/2> = (2/3) sqrt(J(J+1)(2J+1)) = 2.581989
  projection theorem <1/2||L||1/2> = (4/3) sqrt(J(J+1)(2J+1)) = 1.632993
```

The 108 matrix elements of the three components of `L` collapse to four numbers, one per `(J′, J)` block, and the ratios in each block agree to rounding. In the `J = 3/2` block only 10 of the 48 elements are allowed by `M′ = M + q`; the theorem predicts all 10 from one number. The diagonal values match the projection theorem of Section 3.3.3, `(2/3)√15` and `(4/3)√(3/2)`. The two off-diagonal blocks differ only in sign, as the hermiticity of `L` requires in this normalization (Exercise 3.28).

#### Selection Rules for Free

The Clebsch–Gordan coefficient vanishes unless `M′ = M + q` and `|J − k| ≤ J′ ≤ J + k`. So does the matrix element, whatever the physics:

- a rank-`k` tensor changes `M` by `q` and `J` by at most `k`;
- a vector (`k = 1`) cannot connect `J = 0` to `J′ = 0`, since the triangle `(0, 1, 0)` fails;
- a scalar (`k = 0`) cannot change `J` or `M` at all.

For the electric-dipole operator this gives `ΔJ = 0, ±1` with `0 ↛ 0` and `ΔM = 0, ±1`, the rules of every spectroscopy laboratory. Parity, an independent symmetry, adds that the dipole must connect states of opposite parity (Chapter 2).

**Example 3.21** (Selection rules for free). The program counts the elements of `L` on `1 ⊗ ½` that the coefficients forbid, and builds two `p` electrons (`1 ⊗ 1`) with `L₁` acting on the first:

```text
--- Example 3.21: Selection rules for free
L on 1 x 1/2: 82 of 108 elements forbidden by the CG coefficient; largest of them < 1e-15
two p electrons (1 x 1), L1 acting on the first: max |<0 0|L1_q|0 0>| < 1e-14 (J = 0 -> J' = 0 forbidden)
  but <1 0|L1_0|0 0> = 0.816497 = sqrt(2/3), so <1||L1||0> = sqrt 3 x 0.816497 = 1.414214
```

All 82 forbidden elements vanish. The `J = 0` state of two `p` electrons has no matrix element of `L₁` to itself, although `L₁` acting on that state is far from zero: it leads out of the multiplet, to `J = 1`. By hand, `L₁z` applied to Exercise 3.4's `|0 0⟩` gives `(|1,−1⟩ − |−1,1⟩)/√3`, whose overlap with `|1 0⟩ = (|1,−1⟩ − |−1,1⟩)/√2` is `2/√6 = √(2/3)`. With `⟨0 0; 1 0|1 0⟩ = 1` the theorem gives `⟨1‖L₁‖0⟩ = √3 · √(2/3) = √2`.

#### Two Vectors, One Geometry

The theorem's strongest statement is that two different operators of the same rank have proportional matrices within any `(J′, J)` block. Their ratio is the ratio of reduced matrix elements, one number.

**Example 3.22** (Two vectors, one geometry). In the `J = 3/2` block of `1 ⊗ ½` the program compares `L`, `S` and `J = L + S`:

```text
--- Example 3.22: Two vectors, one geometry
J = 3/2 block of 1 x 1/2: <3/2||L||3/2> = 2.581989, <3/2||S||3/2> = 1.290994, sum 3.872983
  <3/2||J||3/2> = 3.872983 = sqrt(J(J+1)(2J+1)) = sqrt 15 = 3.872983
  max |L_q/<||L||> - S_q/<||S||>| over the block: < 1e-13
```

Divided by their reduced elements, the `J = 3/2` blocks of `L_q` and `S_q` are identical for every `q`. Reduced elements add, since the theorem is linear in the operator: `(2/3)√15 + (1/3)√15 = √15`, the value for `J` itself. In this normalization `⟨J‖J‖J⟩ = √(J(J + 1)(2J + 1))`, which follows from the theorem with `⟨J M; 1 0|J M⟩ = M/√(J(J + 1))` and `⟨J M|J_z|J M⟩ = M`.

#### Exercises

**Exercise 3.19.** Use the Wigner–Eckart theorem to predict the ratio `⟨3/2, −½|L₋₁|3/2, ½⟩ / ⟨3/2, 3/2|L₊₁|3/2, ½⟩` without computing any `L` matrix element.

<details><summary>Answer</summary>

Both elements lie in the `(3/2, 3/2)` block, so the reduced element cancels and the ratio is `⟨3/2 ½; 1 −1|3/2 −½⟩ / ⟨3/2 ½; 1 1|3/2 3/2⟩`. The same ratio holds for any vector operator in that block, in particular for `J` itself, whose elements are known: `J₋₁ = J₋/√2` and `J₊₁ = −J₊/√2` give `⟨j m−1|J₋₁|j m⟩ = √(j(j + 1) − m(m − 1))/√2` and `⟨j m+1|J₊₁|j m⟩ = −√(j(j + 1) − m(m + 1))/√2`. At `j = 3/2`, `m = ½` these are `2/√2` and `−√3/√2`, so the ratio is `−2/√3 = −1.154701`. The program gets the same number from the `L` matrices, from the coefficients and from `J`.

</details>

**Exercise 3.20.** From Example 3.20's `⟨½‖L‖3/2⟩ = −2/√3`, predict `⟨½ ½|L₀|3/2 ½⟩`, and check it directly with the states of Example 3.5.

<details><summary>Answer</summary>

The theorem gives `⟨3/2 ½; 1 0|½ ½⟩ (−2/√3)/√2`. The coefficient is `−1/√3` (from the table of `3/2 ⊗ 1`, or `clebsch_gordan(1.5, 0.5, 1, 0, 0.5, 0.5)`), so the prediction is `(−1/√3)(−2/√3)/√2 = √2/3 = 0.471405`. Directly: `L_z` is `1` on `|1,↓⟩` and `0` on `|0,↑⟩`, so `⟨½ ½|L_z|3/2 ½⟩ = √(2/3) · √(1/3) · 1 = √2/3`. The program confirms both.

</details>

**Exercise 3.21.** (a) Which `J′` can an electric-dipole transition reach from `J = 2`? (b) Show that a state with `J = ½` has no quadrupole moment, and check it with the rank-2 tensor built from `L` on `1 ⊗ ½`.

<details><summary>Answer</summary>

(a) The triangle `(2, 1, J′)` allows `J′ = 1, 2, 3`. (b) The diagonal block needs `⟨½ M; 2 q|½ M′⟩`, and `(½, 2, ½)` violates the triangle rule (`2 > ½ + ½`), so every element of a rank-2 tensor within a `J = ½` multiplet vanishes. This is why spin-½ nuclei such as the proton have no electric quadrupole moment, and why their NMR lines are not broadened by electric field gradients. The program builds `T₂ = L₊²`, lowers it as in Example 3.19, and finds the `J = ½` block zero to below `10⁻¹⁴`, while the `J = 3/2` block has elements as large as `1.154701`.

</details>

### 3.3.3 The Projection Theorem and the Landé Factor

The case `k = 1`, `J′ = J` deserves its own name, because it turns a vector operator inside one multiplet into a multiple of `J`.

#### Inside a Multiplet Every Vector Is Parallel to J

By the theorem, any two vector operators have proportional matrices within one multiplet. Take one of them to be `J`. Then `⟨J M|V|J M′⟩ = c ⟨J M|J|J M′⟩` for a constant `c`. To find `c`, use the scalar `V·J`, which, being a scalar, is constant on the multiplet: `⟨V·J⟩ = c⟨J·J⟩ = c J(J + 1)`. Hence the **projection theorem**

    ⟨J M|V|J M′⟩ = ⟨V·J⟩ / [J(J + 1)] · ⟨J M|J|J M′⟩.

The vector model of the first course (the quantum mechanics book, §9.4.1) gives the picture. `L` and `S` precess rapidly around their resultant `J`, which is fixed. Averaged over a precession period, only the component of `L` along `J` survives, and that component is `(L·J/J²) J`. The projection theorem is the exact quantum statement of this averaging. It holds for matrix elements within the multiplet; between multiplets, the perpendicular parts survive (Example 3.24 shows them).

**Example 3.23** (Inside a multiplet every vector is parallel to J). On `1 ⊗ ½`, with `L·J = (J² + L² − S²)/2` and `S·J = (J² + S² − L²)/2`, the predicted factors are `2/3` and `1/3` for `J = 3/2` and `4/3` and `−1/3` for `J = ½`. The program fits each block of `L_q` and `S_q` to `c J_q`:

```text
--- Example 3.23: Inside a multiplet every vector is parallel to J
  L in J = 3/2: L_q = (2/3) J_q, factor +0.666667, max deviation over all q < 1e-13
  L in J = 1/2: L_q = (4/3) J_q, factor +1.333333, max deviation over all q < 1e-13
  S in J = 3/2: S_q = (1/3) J_q, factor +0.333333, max deviation over all q < 1e-13
  S in J = 1/2: S_q = (-1/3) J_q, factor -0.333333, max deviation over all q < 1e-13
```

The factors add to one in each multiplet, since `L + S = J`. In `J = ½`, `S` is *antiparallel* to `J` with factor `−1/3`, and `L` overshoots with `4/3`: the orbital momentum of length `√2` points along `J` and the spin points back, so the resultant `√(3/4)` is shorter than `L`. A vector model that drew `S` along `J` would get the `²P₁/₂` magnetic moment wrong.

#### The Landé g-Factor

An electron's magnetic moment is `μ = −μ_B(L + g_s S)` (in units of `ħ`), with `μ_B = eħ/2m_e` the Bohr magneton and `g_s ≈ 2` the spin `g`-factor; the quantum mechanics book, §8.4.1, introduced it for spin alone, and Chapter 12 derives `g_s = 2` from the Dirac equation. Because `g_s ≠ 1`, `μ` is not parallel to `J`. Inside one LS-coupled level, however, the projection theorem makes `L + 2S` act as `g_J J`, with

    g_J = [⟨L·J⟩ + 2⟨S·J⟩] / [J(J + 1)] = 1 + [J(J + 1) + S(S + 1) − L(L + 1)] / [2J(J + 1)].

`lande_g_factor(J, l, s, g_s=2.0)` evaluates the general form `[J(J+1) + L(L+1) − S(S+1)]/[2J(J+1)] + g_s[J(J+1) − L(L+1) + S(S+1)]/[2J(J+1)]`, which reduces to this for `g_s = 2`. For `²P₃/₂`, `g_J = 4/3`; for `²P₁/₂`, `g_J = 2/3`; for `²S₁/₂`, `g_J = 2`.

**Example 3.24** (Landé factors by projection). The program projects `L_z + 2S_z` onto each multiplet of `1 ⊗ ½` and compares with `J_z`:

```text
--- Example 3.24: Lande factors by projection
2P_3/2: projected (L_z + 2 S_z) = g J_z with g = 1.333333; Lande formula 1.333333
2P_1/2: projected (L_z + 2 S_z) = g J_z with g = 0.666667; Lande formula 0.666667
  the block of L_z + 2 S_z between J = 3/2 and J = 1/2 is not zero: largest element 0.471405
```

The whole `4 × 4` block, not just its diagonal, is `(4/3)J_z`. The block between the two multiplets is not zero: `L_z + 2S_z = J_z + S_z` does not commute with `J²`, and `⟨½ ½|S_z|3/2 ½⟩ = −√2/3` (the `L_z` element of Exercise 3.20 with a minus sign, since `J_z` itself has no such element). That block mixes the levels only at second order, `(μ_B B)²/ΔE_fs`, and is negligible while the Zeeman energy is small against the fine-structure splitting.

#### The Weak-Field Zeeman Pattern

In a field `B ẑ` the energy `−μ·B = μ_B B(L_z + 2S_z)` shifts each state of a level by `ΔE = g_J m_J μ_B B`. With `g_J ≠ 1` the levels split into unequal patterns, historically the **anomalous Zeeman effect**, which resisted explanation until spin was discovered.

**Example 3.25** (Weak-field Zeeman slopes from exact diagonalization). As an independent check of the projection, the program diagonalizes `ζ L·S + b(L_z + 2S_z)` on `1 ⊗ ½` with `ζ = 1` and `b = 10⁻⁶` (model units), takes the slopes `(E(b) − E(0))/b`, and converts the Landé factors to shifts at `B = 1 T` with `bohr_magneton_frequency()`:

```text
--- Example 3.25: Weak-field Zeeman slopes from exact diagonalization
H = zeta L.S + b (L_z + 2 S_z) on 1 x 1/2, zeta = 1, b = 1e-6 (model units):
  level  zero-field E   slope dE/db   g_J m_J
  J = 1/2   -1.000000     -0.333333     -0.333333   (m_J = -1/2)
  J = 1/2   -1.000000     +0.333333     +0.333333   (m_J = +1/2)
  J = 3/2   +0.500000     -2.000000     -2.000000   (m_J = -3/2)
  J = 3/2   +0.500000     -0.666667     -0.666667   (m_J = -1/2)
  J = 3/2   +0.500000     +0.666667     +0.666667   (m_J = +1/2)
  J = 3/2   +0.500000     +2.000000     +2.000000   (m_J = +3/2)
weak-field shifts g_J m_J (mu_B/h) B at B = 1 T (mu_B/h = 13.996245 GHz/T):
  2S_1/2: g_J = 2.000000; shifts +13.9962, -13.9962 GHz
  2P_1/2: g_J = 0.666667; shifts +4.6654, -4.6654 GHz
  2P_3/2: g_J = 1.333333; shifts +27.9925, +9.3308, -9.3308, -27.9925 GHz
```

The zero-field levels are the `L·S` eigenvalues `−1` and `+½` of Exercise 3.18, and the slopes are `g_J m_J` to all six printed digits. The exact diagonalization knows nothing about Wigner–Eckart; it agrees because `b ≪ ζ`. When `μ_B B` grows to the size of the fine-structure splitting, the slopes bend, and in strong fields the pattern becomes `m_l + 2m_s` (the Paschen–Back regime of Chapter 9). Since `²S₁/₂` and `²P₁/₂` split by different amounts, the yellow `D₁` line of sodium (`3²P₁/₂ → 3²S₁/₂`) splits into four components and `D₂` (`3²P₃/₂ → 3²S₁/₂`) into six, the classic anomalous pattern.

#### Exercises

**Exercise 3.22.** Compute `⟨L_z⟩` and `⟨S_z⟩` in `|3/2, ½⟩` of `1 ⊗ ½` from Example 3.5, and recover `g_J`. Give `g_J` for `²P₁/₂` and `²S₁/₂`.

<details><summary>Answer</summary>

`|3/2, ½⟩ = √(1/3)|1,↓⟩ + √(2/3)|0,↑⟩`, so `⟨L_z⟩ = (1/3)(1) + (2/3)(0) = 1/3` and `⟨S_z⟩ = (1/3)(−½) + (2/3)(½) = 1/6`. Then `⟨L_z + 2S_z⟩ = 2/3 = g_J M` with `M = ½`, so `g_J = 4/3`. The formula gives `g(²P₁/₂) = 1 + (3/4 + 3/4 − 2)/(3/2) = 2/3` and `g(²S₁/₂) = 1 + (3/4 + 3/4)/(3/2) = 2`, pure spin. Note `⟨L_z⟩ = (2/3)M` and `⟨S_z⟩ = (1/3)M`, the factors of Example 3.23.

</details>

**Exercise 3.23.** Find the Zeeman shift of the `²P₃/₂`, `m_J = 3/2` level at `B = 1 T`, in GHz. How much does the true `g_s = 2.0023193` change it?

<details><summary>Answer</summary>

`ΔE/h = g_J m_J (μ_B/h) B` with `μ_B/h = 13.996245 GHz/T` (CODATA 2022, as `bohr_magneton_frequency()` returns). For `g_J m_J = (4/3)(3/2) = 2` this is `27.9925 GHz`. For general `g_s`, the `L` and `S` projections `2/3` and `1/3` give `g_J = 2/3 + g_s/3 = 1 + (g_s − 1)/3 = 1.3341064`, and the shift becomes `28.0087 GHz`, larger by `16.2 MHz`. That is `(g_s − 2)/2 · μ_B/h`, since the `m_J = 3/2` state is the pure product `|1,↑⟩` whose spin contributes `g_s · ½`. The difference is easily resolved by radio-frequency spectroscopy; comparisons of atomic `g_J` values of this kind revealed, in 1947–48, that `g_s` is not exactly 2.

</details>

**Exercise 3.24.** Compute `g_J` for `²D₅/₂`, `²D₃/₂`, `³P₁` and `³P₂`.

<details><summary>Answer</summary>

`²D₅/₂` (`L = 2`, `S = ½`, `J = 5/2`): `1 + (35/4 + 3/4 − 6)/(35/2) = 1 + 3.5/17.5 = 6/5`. `²D₃/₂`: `1 + (15/4 + 3/4 − 6)/(15/2) = 1 − 0.2 = 4/5`. `³P₁` (`L = S = J = 1`): `1 + (2 + 2 − 2)/4 = 3/2`. `³P₂`: `1 + (6 + 2 − 2)/12 = 3/2`. The program finds `1.2, 0.8, 1.5, 1.5`. For one electron, `g_J = 1 ± 1/(2l + 1)` for `j = l ± ½`.

</details>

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
