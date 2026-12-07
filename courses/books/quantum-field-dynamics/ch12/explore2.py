import numpy as np, math, sys
from scipy import integrate, special, linalg
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import qfd
# acceptance prediction
def acc_pred(beta, step=1.5, n=512, nd=256):
    th = -np.pi + 2*np.pi*(np.arange(n)+0.5)/n
    w = np.exp(beta*(np.cos(th)-1)); w/=w.sum()
    d = -step + 2*step*(np.arange(nd)+0.5)/nd
    p1=th[:,None,None]; p2=th[None,:,None]; dd=d[None,None,:]
    ds = -beta*(np.cos(p1+dd)-np.cos(p1)+np.cos(p2-dd)-np.cos(p2))
    a = np.minimum(1,np.exp(-np.maximum(ds,0)))
    return float(np.einsum('i,j,ijk->',w,w,a)/nd)
for b in (1,2,4): print(b, acc_pred(b), acc_pred(b,n=1024,nd=512))
# strong/weak expansions
for b in (0.1,0.5,1,2,4,8,16,32):
    ex=float(qfd.u1_plaquette_exact(b)); s=b/2-b**3/16; w=1-1/(2*b)-1/(8*b*b)
    print(b, ex, s, w, ex-s, ex-w)
# finite volume
for V in (2,3,4,16,64):
    print(V, float(qfd.u1_plaquette_exact(2.0,volume=V)))
print('I1/I0(4)', special.iv(1,4)/special.iv(0,4))
num=integrate.dblquad(lambda a,b: math.cos(a)*math.exp(2*(math.cos(a)+math.cos(b)+math.cos(a+b)-3)),-math.pi,math.pi,-math.pi,math.pi,epsabs=1e-13,epsrel=1e-12)[0]
den=integrate.dblquad(lambda a,b: math.exp(2*(math.cos(a)+math.cos(b)+math.cos(a+b)-3)),-math.pi,math.pi,-math.pi,math.pi,epsabs=1e-13,epsrel=1e-12)[0]
print('V3 dblquad', num/den)
print('V2 closed', special.iv(1,4)/special.iv(0,4))
