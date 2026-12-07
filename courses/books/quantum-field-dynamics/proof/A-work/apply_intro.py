import os,re
p=os.path.expanduser('~/Projects/examples-wt/books-qfd/quantum-field-dynamics/book/00-introduction.md')
s=open(p).read()
F={1:'01-path-integrals.md',2:'02-euclidean-lattice.md',3:'03-generating-functional.md',4:'04-loops-regularization.md',5:'05-phi4-renormalization.md',6:'06-renormalization-group.md',7:'07-critical-phenomena.md',8:'08-effective-potential.md',9:'09-gauge-theories.md',10:'10-asymptotic-freedom.md',11:'11-anomalies-instantons.md',12:'12-lattice-field-theory.md'}
L=lambda n:f'[{n}]({F[n]})'
def rep(old,new,count=1):
    global s
    c=s.count(old)
    assert c==count,(old,c)
    s=s.replace(old,new)
# A-1: indentation
rep("4. The string tension approaches its continuum value with the predicted\n   `O(a²)` correction. The failures: critical slowing down near the\n   continuum limit, and fermion doubling, sixteen species from one naive\n   lattice fermion in four dimensions.",
    "4. The string tension approaches its continuum value with the predicted\n`O(a²)` correction. The failures: critical slowing down near the\ncontinuum limit, and fermion doubling, sixteen species from one naive\nlattice fermion in four dimensions.")
# A-19
rep("autocorrelation time grows from 0.8 to 33.3 sweeps between `β = 1` and\n4. The string",
    "autocorrelation time grows from 0.8 sweeps at `β = 1` to about 35 at\n`β = 4` (34.9 in a 15 000-sweep run). The string")
# A-20 / B-25
rep("The anomalies of gauge currents\nmust cancel within each generation, and they do only if quarks come in\nthree colours.",
    "The anomalies of gauge currents\nmust cancel within each generation, and, with the quark charges 2/3 and\n−1/3 that are measured, they do so only if quarks come in three colours.")
rep("generation, quarks against leptons, only for three colours. In imaginary",
    "generation, quarks against leptons, only for three colours, given the\nmeasured hypercharges. In imaginary")
# A-12
rep("on, the book follows Peskin and Schroeder (1995) in writing `d = 4 − ε`,\n  so the same pole reads `2/ε` and the coupling carries `μ^ε`.",
    "on, the book follows Peskin and Schroeder (1995) in writing `d = 4 − ε`,\n  so the same pole reads `2/ε` and the coupling carries `μ^ε`, except\n  [Chapter 8](08-effective-potential.md), which keeps Chapter 4's `d = 4 − 2ε` for its one-loop\n  potentials.")
# C-21
rep("convention of the quantum field theory book; the opposite convention\n  flips the sign of the anomaly.",
    "convention of the quantum field theory book; the opposite convention\n  flips the sign with which the anomaly is written in terms of `FF̃`; the\n  `E·B` form is the same in both.")
# B-26
rep("| 1 Path integrals | (none) | 2, 3, 8, 9, (11) |","| 1 Path integrals | (none) | 2, 3, 8, 9, (11) |")
rep("| 4 Loops and regularization | 3 | 5, 6, (10), (12) |","| 4 Loops and regularization | 3 | 5, 6, 8, (10), (11), (12) |")
rep("| 6 Renormalization group | 4, 5 | 7, 10 |","| 6 Renormalization group | 4, 5 | 7, (8), 10 |")
rep("| 8 Effective potential | 1, 3, (5) | (none) |","| 8 Effective potential | 1, 3, 4, (5), (6) | (none) |")
rep("| 10 Asymptotic freedom | 6, 9, (4) | (12) |","| 10 Asymptotic freedom | 6, 9, (4) | (11), (12) |")
rep("| 11 Anomalies and instantons | 2, 9, (1), (3) | (12) |","| 11 Anomalies and instantons | 2, 9, (1), (3), (4), (10) | (12) |")
rep("it needs only the Gaussian integral and the effective action, and can\nfollow [Chapter 3](03-generating-functional.md) directly.",
    "it needs only the Gaussian integral and the effective action, and can\nfollow [Chapter 3](03-generating-functional.md) once the dimensional regularization of [§4.2.2](04-loops-regularization.md#422-dimensional-regularization) is known.")
open(p,'w').write(s)
print('ok')
