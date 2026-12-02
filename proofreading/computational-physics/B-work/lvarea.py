import math
# area enclosed by e^q - q + e^p - p = 2 + E in (q,p): A = ∫ (p_hi(q) - p_lo(q)) dq
def roots(c):  # solve e^u - u - 1 = c for u>0 and u<0
    def solve(u):
        for _ in range(100):
            f=math.exp(u)-u-1-c; d=math.exp(u)-1
            u-=f/d
        return u
    return solve(-math.sqrt(2*c)-0.0), solve(math.sqrt(2*c)+0.0)
def area(E,N=20000):
    qlo,qhi=roots(E)
    s=0
    for i in range(N):
        t=(i+0.5)/N*math.pi
        q=0.5*(qlo+qhi)+0.5*(qhi-qlo)*(-math.cos(t))
        dq=0.5*(qhi-qlo)*math.sin(t)*math.pi/N
        c=E-(math.exp(q)-q-1)
        if c<=0: continue
        a,b=roots(c); s+=(b-a)*dq
    return s
for E in [0.01,0.02,0.04]:
    A=area(E); print(E, A, (A-2*math.pi*E)/E**2, math.pi/6, math.pi/3)
