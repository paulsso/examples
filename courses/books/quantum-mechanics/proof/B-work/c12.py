import numpy as np
from scipy.integrate import dblquad
p=lambda n,x: np.sqrt(2)*np.sin(n*np.pi*x)
for (a,b) in [(1,3),(1,2)]:
  for s in (0,1,-1):
    f=lambda y,x: ((p(a,x)*p(b,y)+s*p(b,x)*p(a,y))**2/(2 if s else 1)) if s else (p(a,x)*p(b,y))**2
    v=dblquad(f,0,1,lambda x:max(0,x-0.1),lambda x:min(1,x+0.1))[0]
    print(a,b,s,round(v,4))
print(1/6-17/(32*np.pi**2), 2*(32/225/np.pi**2)**2)
