import math
def E(x,v): return v*v/2+1-math.cos(x)
def a(x): return -math.sin(x)
def run(h,T):
    n=int(round(T/h)); x,v=2.5,0.0; e0=E(x,v)
    for i in range(n):
        k1x=v;k1v=a(x)
        k2x=v+h/2*k1v;k2v=a(x+h/2*k1x)
        k3x=v+h/2*k2v;k3v=a(x+h/2*k2x)
        k4x=v+h*k3v;k4v=a(x+h*k3x)
        x+=h/6*(k1x+2*k2x+2*k3x+k4x); v+=h/6*(k1v+2*k2v+2*k3v+k4v)
    rk=E(x,v)/e0-1
    x,v=2.5,0.0; m=0
    for i in range(n):
        v+=h/2*a(x); x+=h*v; v+=h/2*a(x); m=max(m,abs(E(x,v)/e0-1))
    return rk,m
r1=run(0.05,1000); r2=run(0.025,1000)
print(r1,r2, r1[0]/r2[0], r1[1]/r2[1])
