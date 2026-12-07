import sys; sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
from scipy.integrate import solve_ivp
from scipy import linalg
def full(w0, Om, T, n=801):
    # lab frame interaction picture, resonant omega = w0
    w = w0
    def f(t, c):
        cg, ce = c[0]+1j*c[1], c[2]+1j*c[3]
        k = Om*np.cos(w*t)
        dg = -1j*k*np.exp(-1j*w0*t)*ce
        de = -1j*k*np.exp(1j*w0*t)*cg
        return [dg.real, dg.imag, de.real, de.imag]
    ts = np.linspace(0, T, n)
    s = solve_ivp(f, (0, T), [1,0,0,0], method='DOP853', rtol=1e-11, atol=1e-12, t_eval=ts)
    P = s.y[2]**2 + s.y[3]**2
    return ts, P
for w0 in (10, 20, 40, 80):
    ts, P = full(w0, 1.0, 2*np.pi)
    Pr = qm.rabi_probability(ts, 1.0, 0.0)
    i = np.argmin(abs(ts-np.pi))
    print(w0, np.max(abs(P-Pr)), P[i], 1-P[i])
H = qm.random_hermitian(6, 7)
print(np.trace(H).real, np.linalg.eigvalsh(H))
w1, v1 = np.linalg.eigh(H); w2, v2 = np.linalg.eig(H); v2 = v2[:, np.argsort(w2.real)]
print(np.angle(np.sum(v1.conj()*v2, axis=0)))
w3, v3 = linalg.eigh(H); print(np.angle(np.sum(v3.conj()*v2, axis=0)))
