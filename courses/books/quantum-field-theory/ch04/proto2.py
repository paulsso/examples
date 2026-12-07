import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qft/quantum-field-theory')
import numpy as np, qft
from scipy import special, linalg, integrate
m=1.0
# massless delta
r=1.0
for eps in (0.05,0.01,0.002):
    f=lambda t: (1/(r*r-(t-1j*eps)**2) - 1/(r*r-(t+1j*eps)**2))/(4*np.pi**2)
    re=integrate.quad(lambda t: f(t).real,0,r,limit=500)[0]+integrate.quad(lambda t: f(t).real,r,np.inf,limit=500)[0]
    im=integrate.quad(lambda t: f(t).imag,0,r,limit=500,points=[r])[0]+integrate.quad(lambda t: f(t).imag,r,np.inf,limit=500)[0]
    print(eps,re,im,-1/(4*np.pi*r))
# D_F
s=np.sqrt(-3+1e-12j)
print('DF', qft.wightman_function(2-1e-10j,1,1), qft.wightman_function(2+1e-10j,1,1), special.kv(1,s)/(4*np.pi**2*s))
# Hankel
x=math.sqrt(3)
print(special.kv(1,1j*x), -np.pi/2*special.hankel2(1,x), special.kv(1,-1j*x), -np.pi/2*special.hankel1(1,x), -np.pi*special.j1(x))
# vacuum projection
xg,h=qft.grid(600,12.0)
H=qft.fd_hamiltonian(0.5*xg**2,h)
E,V=qft.eigenstates(H,k=None,h=h)
psi0=np.exp(-(xg-2)**2/2)/np.pi**0.25
for eps,T in ((0.05,20.0),(0.05,40),(0.1,20)):
    psi=qft.evolve(H,psi0.astype(complex),T*(1-1j*eps))
    psi/=np.sqrt(qft.norm_on_grid(psi,h))
    fid=abs(np.sum(V[:,0]*psi)*h)**2
    print(eps,T,fid, math.exp(-2*math.exp(-2*eps*T)))
# Euclidean
for tau in (1.0,2.0):
    v=integrate.quad(lambda k:1/(k*k+1),0,np.inf,weight='cos',wvar=tau)[0]/np.pi
    print(tau,v,math.exp(-tau)/2)
# Yukawa
v=integrate.quad(lambda p:p/(p*p+1),0,np.inf,weight='sin',wvar=1.0)[0]/(2*np.pi**2*1.0)
print('yuk',v,math.exp(-1)/(4*np.pi))
