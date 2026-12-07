import sys, math, numpy as np
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics')
import aqm
from scipy import special, integrate, optimize, linalg
def sw(k0, R=1.0):
    def v(r):
        inside = np.where(r < R, -0.5*k0**2, 0.0)
        return np.where(np.abs(r-R) < 1e-12, -0.25*k0**2, inside)
    return v
# Numerov convergence for square well K0=1,k=1
ex=float(aqm.square_well_phase_shift(1.0,1.0))
for n in (2500,5000,10000,20000):
    d=aqm.radial_phase_shifts(sw(1.0),1.0,1,r_max=20.0,n_points=n)
    print(n, 20/n, d[0]-ex)
# Yukawa (smooth) convergence g=-1 compare n
yk=lambda r: -1.0*np.exp(-r)/np.where(r>0,r,1.0)
ref=aqm.radial_phase_shifts(yk,1.0,2,r_max=30.0,n_points=60000)
for n in (3750,7500,15000,30000):
    d=aqm.radial_phase_shifts(yk,1.0,2,r_max=30.0,n_points=n); print(n,30/n,d-ref)
# Born phase shifts Yukawa g=-0.1 k=mu=1
g=-0.1;k=1.0
def dB(l):
    f=lambda r: g*np.exp(-r)/r*(special.spherical_jn(l,k*r))**2*r*r
    return -2*k*integrate.quad(f,0,60,limit=200)[0]
dex=aqm.radial_phase_shifts(lambda r: g*np.exp(-r)/np.where(r>0,r,1.0),1.0,25,r_max=30.0)
for l in range(4):
    Ql=special.lqn(l,1+1/(2*k*k))[0][l]
    print(l,dex[l],dB(l), -g/k*Ql*1)  # guess -(m g/(hbar^2 k)) Q_l *? 
print('d0B closed', -2*g/k*0.25*math.log(1+4*k*k))
