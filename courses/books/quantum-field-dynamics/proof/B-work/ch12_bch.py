# Check sign of commutator in U_p = exp(i a^2 g F) for U = exp(i a g A)
import numpy as np, scipy.linalg as sl
rng=np.random.default_rng(1)
def herm(n):
    m=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); h=(m+m.conj().T)/2; return h-np.trace(h)/n*np.eye(n)
# A_mu(x) = A0_mu + x_nu * B_{mu nu}  (linear fields)
A0=[herm(3),herm(3)]; B=[[herm(3),herm(3)],[herm(3),herm(3)]]
def A(mu,x): return A0[mu]+x[0]*B[mu][0]+x[1]*B[mu][1]
g=0.7
for a in [1e-2,5e-3]:
    U=lambda mu,x: sl.expm(1j*a*g*A(mu,x))
    x=np.zeros(2); e0=np.array([a,0]); e1=np.array([0,a])
    Up=U(0,x)@U(1,x+e0)@U(0,x+e1).conj().T@U(1,x).conj().T
    L=sl.logm(Up)/(1j*a*a*g)
    d=B[1][0]-B[0][1]  # d_0 A_1 - d_1 A_0
    comm=A(0,x)@A(1,x)-A(1,x)@A(0,x)
    print(a, 'minus ig:',np.abs(L-(d-1j*g*comm)).max(),' plus ig:',np.abs(L-(d+1j*g*comm)).max())
