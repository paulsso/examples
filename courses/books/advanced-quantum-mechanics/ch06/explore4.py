import sys, math, numpy as np
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics')
import aqm
from scipy import special, integrate, optimize, linalg
lmax=lambda ka:int(ka+3*ka**(1/3)+15)
for ka in (0.1,1.0):
    d=aqm.hard_sphere_phase_shifts(ka,lmax(ka))
    f=lambda th: aqm.partial_wave_amplitude(d,ka,th)
    print('ka',ka,abs(f(0.0))**2,abs(f(math.pi/2))**2,abs(f(math.pi))**2)
for ka in (30.0,100.0):
    d=aqm.hard_sphere_phase_shifts(ka,lmax(ka))
    f=lambda th: aqm.partial_wave_amplitude(d,ka,th)
    f0=f(0.0)
    print('ka',ka,'f0',f0,'|f0|^2',abs(f0)**2,'(ka)^2/4',ka**2/4, 'Im f0 *4pi/k /pi', 4*math.pi/ka*f0.imag/math.pi)
    # first minimum of |f|^2 near 3.83/ka
    th=np.linspace(0.5/ka,6/ka,20001)
    v=abs(f(th))**2
    i=np.argmin(v[: int(len(th)*0.9)]); print(' first min', th[i]*ka)
    # sigma excluding cone theta<theta_d
    x,w=special.roots_legendre(400)
    for td in (2/ka,5/ka,10/ka,20/ka):
        # integrate over theta in [td,pi]
        c=math.cos(td); xs=(x+1)/2*(c+1)-1; ws=w*(c+1)/2
        s=2*math.pi*np.sum(ws*abs(f(np.arccos(xs)))**2)
        print('  td*ka',td*ka,'sigma/pi a^2',s/math.pi)
    # half-width: |f|^2 down to half
    vv=abs(f(th))**2/abs(f0)**2
    j=np.argmax(vv<0.5); print(' half at', th[j]*ka)
    # Fraunhofer disk: |f|^2 = (k a^2)^2 [J1(ka th)/(ka th)]^2
    t=2.0/ka
    print(' fraunhofer at 2/ka', abs(f(t))**2, (ka)**2*(special.j1(ka*t)/(ka*t))**2)
# integral of Airy pattern
