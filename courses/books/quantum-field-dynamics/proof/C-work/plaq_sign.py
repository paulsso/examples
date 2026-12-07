# Check: with U_mu(x) = exp(i a g A_mu(x)) and U_p = U_mu(x)U_nu(x+mu)U_mu^dag(x+nu)U_nu^dag(x),
# is log U_p ~ i a^2 g F with F = dA - dA - i g [A,A] (Ch 9 convention) or + i g [A,A]?
import numpy as np
from scipy.linalg import expm, logm
rng = np.random.default_rng(1)
s = [np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
T = [x/2 for x in s]
def rnd(): 
    c = rng.normal(size=3); return sum(ci*t for ci,t in zip(c,T))
A1,A2 = rnd(), rnd()   # constant fields (no derivative terms)
g=1.0
for a in [0.1,0.05]:
    U1, U2 = expm(1j*a*g*A1), expm(1j*a*g*A2)
    Up = U1@U2@U1.conj().T@U2.conj().T
    L = logm(Up)/(1j*a*a*g)
    comm = A1@A2 - A2@A1
    print(a, np.abs(L - (-1j*g*comm)).max(), np.abs(L - (1j*g*comm)).max())
