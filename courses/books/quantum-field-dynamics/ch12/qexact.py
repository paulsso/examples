import numpy as np, math
from scipy import integrate, special
import sys
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import qfd
def F(k, b):
    return integrate.quad(lambda t: math.exp(b*(math.cos(t)-1))*math.cos(k*t), -math.pi, math.pi, limit=200)[0]
def PQ(b, V, qmax=4):
    # P(Q) ∝ ∫ dk cos(2π k Q) F(k)^V
    F0 = F(0,b)
    ks = np.linspace(0, 6, 3001)
    fk = np.array([F(k,b)/F0 for k in ks])**V
    out=[]
    for Q in range(qmax+1):
        out.append(integrate.simpson(fk*np.cos(2*np.pi*ks*Q), x=ks))
    out=np.array(out)
    return out
for b in (1.,2.,4.):
    p = PQ(b,64)
    norm = p[0]+2*p[1:].sum()
    q2 = 2*sum(Q*Q*p[Q] for Q in range(1,len(p)))/norm
    th2 = integrate.quad(lambda t: t*t*math.exp(b*(math.cos(t)-1)), -math.pi, math.pi)[0]/integrate.quad(lambda t: math.exp(b*(math.cos(t)-1)), -math.pi, math.pi)[0]
    print(b, p/norm, 'Q2', q2, 'gauss', 64*th2/(4*math.pi**2), th2)
