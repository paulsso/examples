import sys, math, itertools
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import numpy as np, qfd
G=qfd.Grassmann
def s_ghost(f,g=1.0):
    n=f.shape[0]; c=[G.generator(a) for a in range(n)]
    out=[]
    for a in range(n):
        e=G()
        for b in range(n):
            for d in range(n):
                if f[a,b,d]!=0: e=e+c[b]*c[d]*(-g/2*f[a,b,d])
        out.append(e)
    return out
def apply_s(expr, sgen):
    # odd derivation acting from the left
    out=G()
    for key,v in expr.terms.items():
        for j,i in enumerate(key):
            left=G({key[:j]:1.0}) ; right=G({key[j+1:]:1.0})
            out=out+ left*sgen[i]*right*((-1)**j*v)
    return out
def maxcoef(e): return max([abs(v) for v in e.terms.values()]+[0.0])
for n in (2,3):
    f=qfd.structure_constants(qfd.sun_generators(n))
    sc=s_ghost(f)
    print(n,[maxcoef(apply_s(sc[a],sc)) for a in range(len(sc))][:3], 'nterms sc0',len(sc[0].terms))
# fake f: perturb SU(2) f (antisymmetric) to break Jacobi
f=qfd.structure_constants(qfd.sun_generators(3))
fake=f.copy()
# rescale one totally antisymmetric triple 
for p in itertools.permutations((0,1,2)):
    pass
idx=(3,4,7)
val=f[idx]
for p in itertools.permutations(idx):
    sgn=np.linalg.det(np.eye(3)[[idx.index(q) for q in p]])
    fake[p]=f[p]*1.1
print('fake jacobi',qfd.jacobi_violation(fake))
sc=s_ghost(fake)
print('fake s^2',max(maxcoef(apply_s(sc[a],sc)) for a in range(8)))
# s^2 on constant A: s A^a = g f^{abc} A^b c^c (constant field, no derivative)
rng=np.random.default_rng(3)
for n in (2,3):
    f=qfd.structure_constants(qfd.sun_generators(n)); d=f.shape[0]
    A=rng.normal(size=d); c=[G.generator(a) for a in range(d)]; g=0.8
    sc=s_ghost(f,g)
    # s(A^b c^c) = (sA^b) c^c + A^b (s c^c)
    sA=[sum((c[cc]*(g*f[a,b,cc]*A[b]) for b in range(d) for cc in range(d) if f[a,b,cc]!=0), G()) for a in range(d)]
    s2A=[]
    for a in range(d):
        e=G()
        for b in range(d):
            for cc in range(d):
                if f[a,b,cc]!=0:
                    e=e+ sA[b]*c[cc]*(g*f[a,b,cc]) + sc[cc]*(g*f[a,b,cc]*A[b])
        s2A.append(e)
    print('s2A',n,max(maxcoef(e) for e in s2A))
