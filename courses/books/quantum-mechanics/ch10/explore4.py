import sys
sys.path.insert(0, '.')
import numpy as np, qm, math
for a in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2):
    E1,_,_,_ = qm.radial_levels_log(lambda r:-1/r, 0, k=2, r_min=a, n=8000)
    E2,_,_,_ = qm.radial_levels_log(lambda r:-1/r, 0, k=2, r_min=a, n=16000)
    Er = (4*E2-E1)/3
    d = Er[0]+0.5
    print(a, d, d/(2*a), (d-2*a)/(a*a*math.log(a)), (d-2*a+4*a*a)/(a*a*math.log(a)), (Er[1]+0.125)/(2*a/8))
