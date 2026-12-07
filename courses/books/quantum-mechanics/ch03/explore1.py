import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy import integrate
# parabola state
n=399; x,h = qm.grid(n,1.0,centered=False)
E,V = qm.eigenstates(qm.fd_hamiltonian(np.zeros(n),h), h=h)
psi = math.sqrt(30)*x*(1-x)
c = V.T@psi*h
print('norm', np.sum(psi**2)*h, 'sum c2', np.sum(c**2))
for k in range(6):
    exact = 960/((k+1)**6*math.pi**6) if k%2==0 else 0
    print(k+1, c[k]**2, exact, E[k], (k+1)**2*math.pi**2/2)
print('<H> spectral', np.sum(E*c**2), ' psiHpsi', psi@qm.fd_hamiltonian(np.zeros(n),h)@psi*h)
print('<H2>', np.sum(E**2*c**2))
# box FFT error coefficient
want = math.sqrt(math.pi**2/12-0.5)
for npts in (99,199,399,799,1599):
    xb,hb = qm.grid(npts,1.0,centered=False)
    _,vb = qm.eigenstates(qm.fd_hamiltonian(np.zeros(npts),hb),k=1,h=hb)
    psi_b=vb[:,0]
    for pad in (8,32):
        pm,sp = qm.momentum_spread_fft(psi_b,xb,pad=pad)
        print(npts,pad, hb, sp**2-math.pi**2, (sp**2-math.pi**2)/hb)
    _,spfd = qm.momentum_spread_fd(psi_b,hb)
    print('  fd p2', spfd**2, 4/hb**2*math.sin(math.pi*hb/2)**2, spfd**2-math.pi**2)
