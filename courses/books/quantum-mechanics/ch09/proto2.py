import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy import linalg, special, optimize
# quadrature sweeps
for nt in (3,4,5,6):
    G,_ = qm.spherical_harmonic_gram(4, n_theta=nt); print('nt', nt, np.abs(G-np.eye(25)).max())
for nphi in (8,9,10):
    G,lab = qm.spherical_harmonic_gram(4, n_phi=nphi); D=np.abs(G-np.eye(25)); i,j=np.unravel_index(D.argmax(),D.shape); print('nphi', nphi, D.max(), lab[i], lab[j], G[i,j])
for nt,nphi in ((11,21),(10,21),(11,20),(12,22)):
    G,lab = qm.spherical_harmonic_gram(10, n_theta=nt, n_phi=nphi); print(nt,nphi,np.abs(G-np.eye(len(lab))).max())
# L2 differential FD
def L2fd(f, th, ph, d=1e-4):
    ft = lambda t: f(t, ph)
    dth = (ft(th+d)-ft(th-d))/(2*d); d2th=(ft(th+d)-2*ft(th)+ft(th-d))/d**2
    d2ph = (f(th,ph+d)-2*f(th,ph)+f(th,ph-d))/d**2
    return -(d2th + np.cos(th)/np.sin(th)*dth + d2ph/np.sin(th)**2)
for l,m in ((2,1),(3,-2),(4,3)):
    f = lambda t,p: qm.spherical_harmonic(l,m,t,p)
    th=np.array([0.4,1.1,2.3]); print(l,m,(L2fd(f,th,0.8)/f(th,0.8)))
# spherical box
for l in range(4):
    E,*_ = qm.radial_levels_uniform(lambda r: 0*r, l, 1.0, 4000, k=3)
    print('box', l, E, [ (optimize.brentq(lambda x: special.spherical_jn(l,x), a, a+np.pi*0.999)) for a in []])
