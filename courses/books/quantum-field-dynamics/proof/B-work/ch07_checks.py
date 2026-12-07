# Ch 7 independent checks: 3D Migdal-Kadanoff (Ex 7.22)
import numpy as np
from scipy.optimize import brentq
R=lambda K: 0.5*np.log(np.cosh(8*K))
Ks=brentq(lambda K:R(K)-K,0.01,1)
lam=4*np.tanh(8*Ks)
print('MK3 bond-first K*',Ks,'Tc',1/Ks,'nu',np.log(2)/np.log(lam),'other Tc',1/(4*Ks))
