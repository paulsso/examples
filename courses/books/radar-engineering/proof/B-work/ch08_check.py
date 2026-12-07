from mpmath import mp, mpf
mp.dps=40
c=mpf(299792458); f0=mpf(10)**10
for v in (30,300,7500):
    v=mpf(v); approx=2*v*f0/c; exact=f0*((c+v)/(c-v)-1)
    print(v, approx, exact, (exact-approx)/approx, (v/c)/(1-v/c))
import numpy as np
c=299792458.0;f0=1e10;v=30.0
a=2*v*f0/c; e=f0*((c+v)/(c-v)-1); print('double:',(e-a)/a)
