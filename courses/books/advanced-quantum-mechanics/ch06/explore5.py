import sys, math, numpy as np
sys.path.insert(0, '/home/oskar/Projects/examples-wt/books-aqm/advanced-quantum-mechanics')
import aqm
from scipy import special, integrate, optimize, linalg
# Levinson: unwrap closed-form delta0 for K0R=1.6 and 4.4934 and 1.0 from large k down
def d0_cont(K0, ks):
    # delta0 = phase of (k'cos(k'R) ... ) use continuous: delta0 = atan2 form then unwrap
    out=[]
    for k in ks:
        kp=math.sqrt(k*k+K0*K0)
        # tan(kR+d) = (k/kp) tan(kpR): kR+d = arg( kp cos(kpR) + i k sin(kpR) ) continuous in k? use unwrap
        out.append(math.atan2(k*math.sin(kp), kp*math.cos(kp)) - k)
    return np.unwrap(np.array(out))
ks=np.linspace(200,0.001,400000)
for K0 in (1.0,1.6,3.0,4.4934,5.0):
    d=d0_cont(K0,ks)
    d=d-2*math.pi*round(d[0]/(2*math.pi))  # fix delta(inf)=0
    print(K0, d[0], d[-1], d[-1]/math.pi)
# deuteron
mn=939.56542; mp=938.27209; mu=mn*mp/(mn+mp); B=2.224566; hc=aqm.HBARC_MEV_FM
kap=math.sqrt(2*mu*B)/hc
print('mu',mu,'kappa',kap,'1/kappa',1/kap, 're=1.75 -> a', 1/(kap-1.75*kap**2/2))
# Yukawa critical coupling: zero-energy u'' = 2 g e^{-r}/r u ; find g where u'(inf)=0
def uprime_end(g, rmax=60.0):
    f=lambda r,y: [y[1], 2*g*math.exp(-r)/r*y[0]]
    r0=1e-6
    sol=integrate.solve_ivp(f,(r0,rmax),[r0, 1+g*r0],rtol=1e-11,atol=1e-14)
    return sol.y[1,-1]
gc=optimize.brentq(uprime_end,-0.9,-0.8,xtol=1e-12)
print('gc',gc, 2*abs(gc))
# scattering length of yukawa g=-1 at zero energy: a = r - u/u'
g=-1
f=lambda r,y: [y[1], 2*g*math.exp(-r)/r*y[0]]
sol=integrate.solve_ivp(f,(1e-6,60),[1e-6,1-1e-6],rtol=1e-11,atol=1e-14)
u,up=sol.y[:,-1]; print('a yukawa g=-1', 60-u/up)
# also g=-0.1
for g in (-0.1,-1.0):
    f=lambda r,y: [y[1], 2*g*math.exp(-r)/r*y[0]]
    sol=integrate.solve_ivp(f,(1e-6,60),[1e-6,1e-6*(1+g*1e-6)],rtol=1e-11,atol=1e-16)
    u,up=sol.y[:,-1]; print('a',g, 60-u/up, 'Born', 2*g)
