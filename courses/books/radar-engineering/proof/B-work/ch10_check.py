import numpy as np
N=16
for K in range(29,70):
    r=(K+2-N)/(K+1); 
    print(K, round(-10*np.log10(r),3))
