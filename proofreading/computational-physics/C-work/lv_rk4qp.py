import math
def f(q,p): return (math.exp(p)-1, 1-math.exp(q))
def H(q,p): return math.exp(q)-q+math.exp(p)-p
def run(h,T):
    q,p=0.0,math.log(2.0); H0=H(q,p); n=int(round(T/h))
    for i in range(n):
        k1=f(q,p); k2=f(q+h/2*k1[0],p+h/2*k1[1]); k3=f(q+h/2*k2[0],p+h/2*k2[1]); k4=f(q+h*k3[0],p+h*k3[1])
        q+=h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]); p+=h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
    return H(q,p)-H0
for T in (500.,1000.,2000.):
  a=run(0.2,T); b=run(0.1,T)
  print(T,a,b,a/b)
