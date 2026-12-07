import numpy as np
N=128; dt=1/128.0  # T=1
f=np.linspace(-3,3,2001)
best=(0,0,0)
for m in range(0,N):
    n=N-m; u=n*dt
    D=np.abs(np.sin(np.pi*f*n*dt)/np.sin(np.pi*f*dt+1e-300))*dt
    D[np.abs(f)<1e-12]=u
    C=u*np.abs(np.sinc(f*u))
    e=np.max(np.abs(D-C)); 
    if e>best[0]: best=(e,m*dt,f[np.argmax(np.abs(D-C))])
print(best)
