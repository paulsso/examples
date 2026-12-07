import sys, math, numpy as np
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics')
import aqm
from scipy import special, integrate, optimize, linalg
def ls_swave(g, k, N=800, rmax=25.0, nterms=8):
    r=np.linspace(0,rmax,N+1)[1:]; h=r[1]-r[0]
    w=np.full(N,h); w[-1]=h/2
    V=g*np.exp(-r)/r
    rl=np.minimum.outer(r,r); rg=np.maximum.outer(r,r)
    G=-(1/k)*np.sin(k*rl)*np.exp(1j*k*rg)
    K=G*(2*V*w)[None,:]
    u0=np.sin(k*r)
    u=linalg.solve(np.eye(N)-K,u0)
    amp=lambda uu: -(1/k)*np.sum(w*np.sin(k*r)*2*V*uu)  # f0 = e^{id} sin d /k
    fex=amp(u)
    terms=[]; un=u0.copy(); partial=0
    for n in range(nterms):
        partial+=amp(un); terms.append(partial); un=K@un
    rho=max(abs(linalg.eigvals(K)))
    return fex, terms, rho
for g,k in ((-0.1,1.0),(-1.0,1.0),(-1.0,0.1),(-1.0,3.0)):
    fex,terms,rho=ls_swave(g,k)
    d=aqm.radial_phase_shifts(lambda r: g*np.exp(-r)/np.where(r>0,r,1.0),k,0,r_max=30.0)[0]
    print(g,k,'rho',rho,'exact f0*k',fex*k,'numerov',np.exp(1j*d)*np.sin(d))
    print('  ',[abs(t-fex)/abs(fex) for t in terms])
