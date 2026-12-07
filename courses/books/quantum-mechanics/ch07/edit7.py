p='/home/oskar/Projects/examples-wt/books/quantum-mechanics/book/07-two-level-systems.md'; s=open(p).read()
R=[]
def r(a,b): R.append((a,b))
r("""the sum of products with the components of the left vector conjugated. It has three properties, and everything else follows from them.""",
"""with the left vector's components conjugated. Three properties define it:""")
r("""The program computes the eigenvalues of the test matrix with `np.linalg.eigvals`, a general solver that does not know the matrix is Hermitian, so it is free to return complex numbers. It then contrasts two non-Hermitian matrices:""",
"""The program uses `np.linalg.eigvals`, a general solver free to return complex numbers, and contrasts two non-Hermitian matrices:""")
r("""Take the uniform state `|u⟩ = (1, 1, 1, 1, 1, 1)/√6` and the test Hamiltonian `H`. The sandwich gives an independent closed form here: `⟨u|H|u⟩ = (1/6) Σ_ij H_ij`, the sum of all entries over six. The program computes the probabilities `|⟨n|u⟩|²`, the mean in both forms, and then simulates 100,000 measurements by drawing eigenvalues with those probabilities (seed 2026):""",
"""For the uniform state `|u⟩ = (1, 1, 1, 1, 1, 1)/√6` the sandwich has the closed form `⟨u|H|u⟩ = (1/6) Σ_ij H_ij`. The program computes the probabilities, the mean in both forms, and simulates 100,000 measurements (seed 2026):""")
r("""The matrix `V` whose columns are the eigenvectors of the test matrix `H` is unitary. Its adjoint `S = V†` has the eigenvector bras as rows, so it is the change-of-basis matrix from the original basis to the **energy basis**, the basis of eigenvectors of `H`. In that basis `H` is diagonal:""",
"""The eigenvector matrix `V` of the test matrix is unitary. Its adjoint `S = V†` has the eigenvector bras as rows, so it changes basis to the **energy basis**, where `H` is diagonal:""")
r("""an independent algorithm that knows nothing about eigenvectors. It uses a Padé rational approximation of the exponential with scaling and squaring: it halves the matrix `s` times until it is small, approximates its exponential by a ratio of polynomials, and squares the result `s` times. It then checks""",
"""an independent algorithm: it halves the matrix `s` times until it is small, approximates its exponential by a ratio of polynomials (a Padé approximant), and squares the result `s` times. It then checks""")
r("""The program computes the eigenvalues of `U(2.5)` with a general (non-unitary-aware) solver and compares the determinant with `e^{−i Tr H t}`:""",
"""The program computes the eigenvalues and determinant of `U(2.5)`:""")
r("""The program multiplies the eigenvectors of the test matrix by the phases `e^{ik/2}`, `k = 0, …, 5`, and compares the `eigh` eigenvectors with those of `numpy.linalg.eig`, column by column, only through gauge-invariant quantities:""",
"""The program multiplies the eigenvectors of the test matrix by the phases `e^{ik/2}`, `k = 0, …, 5`, and compares `eigh` with `numpy.linalg.eig` through gauge-invariant quantities:""")
for a,b in R:
    assert s.count(a)==1, a[:70]
    s=s.replace(a,b)
open(p,'w').write(s)
