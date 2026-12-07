import numpy as np, math, sys
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-qfd/quantum-field-dynamics')
import qfd
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1]).astype(complex)
I2=np.eye(2)
def dw(p, r=1.0, m=0.0):
    return 1j*(sx*math.sin(p[0])+sy*math.sin(p[1])) + (m + r*sum(1-math.cos(q) for q in p))*I2
def dov(p):
    X = dw(p) - I2
    w,v = np.linalg.eigh(X.conj().T@X)
    inv_sqrt = v@np.diag(w**-0.5)@v.conj().T
    return I2 + X@inv_sqrt
rng=np.random.default_rng(1)
mx=0; circ=0
for _ in range(200):
    p=rng.uniform(-np.pi,np.pi,2); D=dov(p)
    mx=max(mx, np.abs(sz@D + D@sz - D@sz@D).max())
    lam=np.linalg.eigvals(D); circ=max(circ, np.abs(np.abs(lam-1)-1).max())
    mxw = np.abs(sz@dw(p)+dw(p)@sz).max()
print(mx, circ, mxw)
for p in [(0,0),(math.pi,0),(0,math.pi),(math.pi,math.pi),(0.01,0)]:
    print(p, np.round(np.linalg.eigvals(dov(p)),8), np.round(np.linalg.eigvals(dw(p)),8))
