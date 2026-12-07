import sys; sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qft/quantum-field-theory')
import numpy as np, qft
mu, lam = 2.0, 0.5
for s in range(8):
    v = qft.mexican_hat_minimum(2, mu, lam, seed=s); print(s, v, np.linalg.norm(v), np.degrees(np.arctan2(v[1], v[0])))
for s in range(4):
    print('N=1', s, qft.mexican_hat_minimum(1, mu, lam, seed=s))
# h scan
pot = lambda p: qft.mexican_hat_potential(p, mu, lam)
vm = qft.mexican_hat_minimum(3, mu, lam, seed=3)
for h in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:
    ev = np.linalg.eigvalsh(qft.hessian_fd(pot, vm, h))
    print(h, ev)
# double well splitting
mu, lam = 1.0, 1.0
S0 = 2*np.sqrt(2)/3*mu**3/lam
print('S0', S0)
prev=None
for Lv in [1,2,4,6,8,10,12]:
    x, h = qft.grid(3000, 8.0)
    V = Lv*(qft.mexican_hat_potential(x[:,None], mu, lam) + mu**4/(4*lam))
    H = qft.fd_hamiltonian(V, h, mass=Lv)
    w, _ = qft.eigenstates(H, k=2)
    d = w[1]-w[0]
    print(Lv, w, d, np.log(d) - 0.5*np.log(Lv))
