import math, itertools
import numpy as np
from scipy import optimize

def fp_matrix(w):
    N=len(w); M=np.zeros((N,N))
    for x in range(N):
        e=np.zeros(N); e[(x+1)%N]+=1; e[x]-=1
        M+=w[x]*np.outer(e,e)
    return M

def stationary(N, Phi):
    pts=[]
    for m in range(N+1):
        if N-2*m==0: continue
        for k in range(-3*N,3*N):
            beta=(Phi-m*math.pi+2*math.pi*k)/(N-2*m)
            if -math.pi/2 < beta < math.pi/2:
                pts.append((m,beta))
    # dedupe (different k may give same beta mod?) beta in open interval, distinct k give distinct beta
    return sorted(set(pts))

def analyse(N,Phi):
    res=[]
    for m,beta in stationary(N,Phi):
        w=np.array([-math.cos(beta)]*m+[math.cos(beta)]*(N-m))
        ev=np.linalg.eigvalsh(fp_matrix(w))
        ev=ev[np.argsort(np.abs(ev))][1:]  # drop the zero mode
        pdet=N*sum(np.prod(np.delete(w,x)) for x in range(N))
        res.append((m,beta,math.comb(N,m),np.sign(pdet),np.all(ev>0),pdet,np.prod(ev)))
    return res
for N,Phi in [(3,0.5),(4,0.5),(8,0.5),(16,0.5),(8,2.0),(8,3.0)]:
    r=analyse(N,Phi)
    tot=sum(c for *_ ,c,s,p,pd,pe in [(a[0],a[1],a[2],a[3],a[4],a[5],a[6]) for a in r] ) if False else sum(a[2] for a in r)
    signed=sum(a[2]*a[3] for a in r)
    maxima=sum(a[2] for a in r if a[4])
    eqmax=sum(1 for a in r if a[0]==0 and a[4])
    print(N,Phi,'crit pts',tot,'signed',signed,'local maxima',maxima,'equal-angle maxima',eqmax, 'pdet check',max(abs(a[5]-a[6])/abs(a[5]) for a in r))
