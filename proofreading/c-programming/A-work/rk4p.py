import math
def run(h,T=1000.0,x=2.5,v=0.0):
    a=lambda x:-math.sin(x); E=lambda x,v:0.5*v*v+1-math.cos(x)
    e0=E(x,v); n=int(round(T/h))
    for _ in range(n):
        k1x=v;k1v=a(x)
        k2x=v+h/2*k1v;k2v=a(x+h/2*k1x)
        k3x=v+h/2*k2v;k3v=a(x+h/2*k2x)
        k4x=v+h*k3v;k4v=a(x+h*k3x)
        x+=h/6*(k1x+2*k2x+2*k3x+k4x); v+=h/6*(k1v+2*k2v+2*k3v+k4v)
    return E(x,v)/e0-1
a=run(0.05); b=run(0.025); print(a,b,a/b)
