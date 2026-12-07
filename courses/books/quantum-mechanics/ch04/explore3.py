import sys, math
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books/quantum-mechanics')
import numpy as np, qm
a, v0 = 1.0, 32.0
e = qm.finite_well_energies(a, v0)
z = np.sqrt(2*(e+v0)); kap=np.sqrt(-2*e)
def psi_a2(i):
    k=z[i]/a; K=kap[i]
    if i%2==0:
        inside = a + math.sin(2*k*a)/(2*k); out = math.cos(k*a)**2/K; edge=math.cos(k*a)**2
    else:
        inside = a - math.sin(2*k*a)/(2*k); out = math.sin(k*a)**2/K; edge=math.sin(k*a)**2
    return edge/(inside+out)
ref,_ = qm.finite_well_fd_energies(a, v0, 40.0, 3999, k=6)
for L in (3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
    eL,_ = qm.finite_well_fd_energies(a, v0, L, int(round(L/0.01))-1, k=7)
    d = L/2-a
    for i in (0,4,5):
        pred = 2*kap[i]*psi_a2(i)*math.exp(-2*kap[i]*d)
        print(L, i, eL[i]-ref[i], pred, (eL[i]-ref[i])/pred)
print("richardson")
def R(L, k=7):
    e1,_ = qm.finite_well_fd_energies(a, v0, L, int(round(L/0.01))-1, k=k)
    e2,_ = qm.finite_well_fd_energies(a, v0, L, int(round(L/0.005))-1, k=k)
    return (4*e2-e1)/3
ref = R(40.0)
print("ref-root", ref[:6]-e)
for L in (4.0,5.0, 6.0, 8.0, 10.0, 12.0):
    r = R(L); d=L/2-a
    for i in (4,5):
        pred = 2*kap[i]*psi_a2(i)*math.exp(-2*kap[i]*d)
        print(L, i, r[i]-ref[i], pred, (r[i]-ref[i])/pred)
