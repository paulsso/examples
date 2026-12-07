import sys, time; sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qft/quantum-field-theory')
import numpy as np, qft
for s in range(10):
    print('N=1', s, qft.mexican_hat_minimum(1, 2.0, 0.5, seed=s), np.random.default_rng(s).normal(size=1))
mu, lam = 1.0, 1.0
S0 = 2*np.sqrt(2)/3
for n in [800, 1200, 2000]:
    t=time.time(); out=[]
    for Lv in [4, 8, 12, 16]:
        x, h = qft.grid(n, 8.0)
        V = Lv*(qft.mexican_hat_potential(x[:,None], mu, lam) + 0.25)
        w, _ = qft.eigenstates(qft.fd_hamiltonian(V, h, mass=Lv), k=2)
        out.append(w[1]-w[0])
    out=np.array(out); Ls=np.array([4,8,12,16])
    y = np.log(out)-0.5*np.log(Ls)
    print(n, out, np.diff(y)/np.diff(Ls), time.time()-t)
