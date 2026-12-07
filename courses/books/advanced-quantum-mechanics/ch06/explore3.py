import sys, math, numpy as np
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics')
import aqm
from scipy import special, integrate, optimize, linalg
# Gaussian Born: V = V0 exp(-r^2/b^2), f = -(m/2pi) V0 pi^{3/2} b^3 exp(-q^2 b^2/4)
V0=-0.5; b=1.0
q=np.array([0.0,1.0,2.0,4.0])
fn=aqm.born_amplitude(lambda r: V0*np.exp(-r**2/b**2), q, r_max=12.0, n_points=12000)
fc=-(1/(2*math.pi))*V0*math.pi**1.5*b**3*np.exp(-q**2*b**2/4)
print(fn, fc, fn-fc)
# square well Born: V=-V0 r<R; f_B = (2mV0/hbar^2) (sin qR - qR cos qR)/q^3
K0=1.0; R=1.0
q=np.array([0.5,1.0,2.0,3.0])
fn=aqm.born_amplitude(lambda r: np.where(r<R,-0.5*K0**2,np.where(np.abs(r-R)<1e-12,-0.25*K0**2,0.0)), q, r_max=5.0, n_points=50000)
fc=K0**2*(np.sin(q*R)-q*R*np.cos(q*R))/q**3
print(fn, fc, fn-fc)
# far field
k=1.0; rp=np.array([0.0,0.0,1.0]) # r' along z, observe at theta=90: worst?
for r in (10.,100.,1000.,10000.):
    th=math.pi/2
    rv=r*np.array([math.sin(th),0,math.cos(th)])
    d=np.linalg.norm(rv-rp)
    exact=np.exp(1j*k*d)/d
    approx=np.exp(1j*k*r)/r*np.exp(-1j*k*np.dot(rv/r,rp))
    print(r, abs(exact/approx-1), k*1**2/(2*r))
# Rayleigh expansion
k=1.0; r=5.0; th=0.7
exact=np.exp(1j*k*r*math.cos(th))
for L in (2,5,8,12,20):
    ls=np.arange(L+1)
    s=np.sum((2*ls+1)*(1j)**ls*special.spherical_jn(ls,k*r)*special.eval_legendre(ls,math.cos(th)))
    print(L, abs(s-exact))
