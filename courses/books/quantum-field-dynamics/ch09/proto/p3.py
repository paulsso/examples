import math, numpy as np
from scipy import optimize
exec(open('p2.py').read().split('for N,Phi')[0])
def brute(N,Phi,rng):
    th=np.full(N,Phi/N)
    def grad(a):
        al=np.concatenate([[0],a]); tp=th+np.roll(al,-1)-al
        s=np.sin(tp); return (-np.roll(s,1)+s)[1:]
    found=[]
    for _ in range(4000):
        a0=rng.uniform(-math.pi,math.pi,N-1)
        sol=optimize.root(grad,a0,tol=1e-13)
        if sol.success and np.max(np.abs(grad(sol.x)))<1e-10:
            a=np.mod(sol.x+math.pi,2*math.pi)-math.pi
            if not any(np.max(np.abs(np.mod(a-b+math.pi,2*math.pi)-math.pi))<1e-6 for b in found):
                found.append(a)
    return len(found)
rng=np.random.default_rng(1)
for N,Phi in [(3,0.5),(3,3.0),(4,0.5)]:
    r=analyse(N,Phi)
    print(N,Phi,sum(a[2] for a in r), brute(N,Phi,rng), 'maxima', sum(a[2] for a in r if a[4]))
