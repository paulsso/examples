import sys; sys.path.insert(0, '.')
import numpy as np, qft
g = qft.dirac_gamma_matrices(); m=1e-6
p1,p2,p3,p4 = qft.qed_cm_kinematics(10.0, m, m, np.arccos(0.5))
cur = lambda bra, ket: np.array([bra @ g[mu] @ ket for mu in range(4)])
tot=0
for a in (0,1):
  u1=qft.dirac_spinor_u(p1[1:],m,a)
  for b in (0,1):
    vb2=qft.dirac_bar(qft.dirac_spinor_v(p2[1:],m,b))
    for c in (0,1):
      ub3=qft.dirac_bar(qft.dirac_spinor_u(p3[1:],m,c))
      for d in (0,1):
        v4=qft.dirac_spinor_v(p4[1:],m,d)
        A = cur(ub3,u1)@qft.METRIC@cur(vb2,v4)
        B = cur(ub3,v4)@qft.METRIC@cur(vb2,u1)
        tot += A*np.conj(B)
s,t,u=100,-25,-75
print('sum A B* =', tot, ' -8u^2 =', -8*u**2)
