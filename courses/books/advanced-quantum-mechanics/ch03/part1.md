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

