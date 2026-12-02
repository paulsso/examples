import math
def acc(x): return -math.sin(x)
def E(x,v): return 0.5*v*v+1-math.cos(x)
def rk4(x,v,h):
    k1x=v; k1v=acc(x)
    k2x=v+0.5*h*k1v; k2v=acc(x+0.5*h*k1x)
    k3x=v+0.5*h*k2v; k3v=acc(x+0.5*h*k2x)
    k4x=v+h*k3v; k4v=acc(x+h*k3x)
    return x+h/6*(k1x+2*k2x+2*k3x+k4x), v+h/6*(k1v+2*k2v+2*k3v+k4v)
def verlet(x,v,h):
    v+=0.5*h*acc(x); x+=h*v; v+=0.5*h*acc(x); return x,v
for h in (0.05,0.025):
    T=1000.0; n=int(round(T/h))
    x,v=2.5,0.0; e0=E(x,v)
    for i in range(n): x,v=rk4(x,v,h)
    xr=E(x,v)/e0-1
    x,v=2.5,0.0; m=0
    for i in range(n):
        x,v=verlet(x,v,h); m=max(m,abs(E(x,v)/e0-1))
    print(h,n,"rk4 final",xr,"verlet max",m)
