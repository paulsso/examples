import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy import linalg, special, optimize
def jzeros(l, k):
    xs = np.linspace(0.5, 40, 40000); f = special.spherical_jn(l, xs)
    out=[]
    for i in range(len(xs)-1):
        if f[i]*f[i+1] < 0: out.append(optimize.brentq(lambda x: special.spherical_jn(l,x), xs[i], xs[i+1], xtol=1e-14))
        if len(out)==k: break
    return out
lev=[]
for l in range(6):
    for k,x in enumerate(jzeros(l,3)): lev.append((x, k+1, l))
lev.sort()
names='spdfghi'
cum=0
for x,n,l in lev[:10]:
    cum += 2*(2*l+1); print(f'{n}{names[l]} x={x:.4f} E={x*x/2:.4f} g={2*l+1} cum(2 spin) {cum}')
for l in range(3):
    E,*_ = qm.radial_levels_uniform(lambda r: 0*r, l, 1.0, 2000, k=2)
    print(l, E, [x*x/2 for x in jzeros(l,2)])
# oscillator
for n in (750,1500):
    lv={}
    for l in range(3):
        E,u,r,h = qm.radial_levels_uniform(lambda r: r**2/2, l, 10.0, n, k=3); lv[l]=E
    print(n, h, lv[0][1]-lv[2][0], lv[0]-np.array([1.5,3.5,5.5]))
# Veff min
for l in (1,2,3,5,10):
    rm=(l*(l+1))**0.25; vm=math.sqrt(l*(l+1))
    res=optimize.minimize_scalar(lambda r: r*r/2+qm.centrifugal_potential(l,r), bounds=(0.1,10), method='bounded', options={'xatol':1e-12})
    print(l, rm, res.x, vm, res.fun, l+1.5-vm)
# slope near origin
for l in range(4):
    E,u,r,h = qm.radial_levels_uniform(lambda r: r**2/2, l, 10.0, 1500, k=1)
    u0=u[:,0]; s=np.log(abs(u0[2]/u0[1]))/np.log(r[2]/r[1]); s2=np.log(abs(u0[20]/u0[10]))/np.log(r[20]/r[10])
    print('slope', l, s, s2, h)
