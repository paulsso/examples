import math
def f(x,y): return (x-x*y, x*y-y)
def V(x,y): return x-math.log(x)+y-math.log(y)
def run(h,T):
    x,y=2.0,1.0; V0=V(x,y); n=int(round(T/h))
    for i in range(n):
        k1=f(x,y); k2=f(x+h/2*k1[0],y+h/2*k1[1]); k3=f(x+h/2*k2[0],y+h/2*k2[1]); k4=f(x+h*k3[0],y+h*k3[1])
        x+=h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); y+=h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
    return V(x,y)-V0
for T in (500.,1000.):
  a=run(0.2,T); b=run(0.1,T); c=run(0.05,T)
  print(T,a,b,c,a/b,b/c)
