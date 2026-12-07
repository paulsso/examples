# After the fix: with U = exp(-i a g A), log(U_p)/(-i a^2 g) -> F = -ig[A1,A2] (constant fields), residual O(a);
# and U(1): A -> A + d(alpha)/g maps exp(-iagA(x)) to e^{i alpha(x)} U e^{-i alpha(x+a)}.
import numpy as np
from scipy.linalg import expm, logm
rng=np.random.default_rng(3)
s=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
T=[x/2 for x in s]
def rnd(): return sum(c*t for c,t in zip(rng.normal(size=3),T))
A1,A2=rnd(),rnd(); g=0.8
for a in [0.1,0.05,0.025]:
    U1,U2=expm(-1j*a*g*A1),expm(-1j*a*g*A2)
    Up=U1@U2@U1.conj().T@U2.conj().T
    print(a, np.abs(logm(Up)/(-1j*a*a*g) - (-1j*g*(A1@A2-A2@A1))).max())
x=0.3;a=1e-4;gg=1.3
lhs=np.exp(-1j*a*gg*(np.sin(x)+2*x/gg)); rhs=np.exp(1j*x**2)*np.exp(-1j*a*gg*np.sin(x))*np.exp(-1j*(x+a)**2)
print(abs(lhs-rhs))
