import sys, itertools
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import numpy as np, qfd
f=qfd.structure_constants(qfd.sun_generators(3))
for idx in [(3,4,7),(0,1,2),(0,3,6)]:
    fake=f.copy()
    for p in itertools.permutations(idx): fake[p]=f[p]*1.1
    print(idx, f[idx], qfd.jacobi_violation(fake))
f3=qfd.structure_constants(qfd.gell_mann_matrices()/2)
fake=f3.copy()
for p in itertools.permutations((3,4,7)): fake[p]=f3[p]*1.1
print('gm', qfd.jacobi_violation(fake))
