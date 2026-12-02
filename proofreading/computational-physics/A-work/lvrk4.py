import math
def f(y):
    q,p=y; return (math.exp(p)-1, 1-math.exp(q))
def rk4(y,h):
    k1=f(y); k2=f((y[0]+h/2*k1[0],y[1]+h/2*k1[1])); k3=f((y[0]+h/2*k2[0],y[1]+h/2*k2[1])); k4=f((y[0]+h*k3[0],y[1]+h*k3[1]))
    return (y[0]+h/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]), y[1]+h/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1]))
H=lambda y: math.exp(y[0])-y[0]+math.exp(y[1])-y[1]
for h in (0.2,0.1):
    y=(0.0,math.log(2)); H0=H(y); n=int(round(500/h))
    for i in range(n): y=rk4(y,h)
    print(h, H(y)-H0)
