import numpy as np, math
rng=np.random.default_rng(7)
a=1.0
def trace(d, n=200000):
    """d: unit vector from trihedral toward radar (all comps >0 roughly). Rays travel along -d.
    Sample entry points uniformly on a plane perpendicular to d, over a square covering projection."""
    d=np.asarray(d,float); d/=np.linalg.norm(d)
    # basis
    u=np.cross(d,[0,0,1.0]);
    if np.linalg.norm(u)<1e-9: u=np.cross(d,[0,1.0,0])
    u/=np.linalg.norm(u); v=np.cross(d,u)
    L=1.5*a
    s=rng.uniform(-L,L,(n,2))
    p=s[:,:1]*u+s[:,1:]*v + 5*a*d  # start far out
    dirs=np.tile(-d,(n,1))
    alive=np.ones(n,bool); bounces=np.zeros(n,int)
    for it in range(6):
        # intersections with planes x=0,y=0,z=0
        best_t=np.full(n,np.inf); best_k=np.full(n,-1)
        for k in range(3):
            with np.errstate(divide='ignore',invalid='ignore'):
                t=-p[:,k]/dirs[:,k]
            q=p+t[:,None]*dirs
            o=[j for j in range(3) if j!=k]
            inside=(t>1e-9)&(q[:,o[0]]>=0)&(q[:,o[1]]>=0)&(q[:,o[0]]+q[:,o[1]]<=a)
            upd=inside&(t<best_t)
            best_t[upd]=t[upd]; best_k[upd]=k
        hit=alive&(best_k>=0)
        idx=np.where(hit)[0]
        p[idx]=p[idx]+best_t[idx,None]*dirs[idx]
        dirs[idx,best_k[idx]]*=-1
        bounces[idx]+=1
        alive=hit
    back=(bounces==3)&np.all(np.abs(dirs-d)<1e-9,axis=1)
    return back.mean()*(2*L)**2
def overlap(d, n=400000):
    d=np.asarray(d,float); d/=np.linalg.norm(d)
    u=np.cross(d,[0,0,1.0]);
    if np.linalg.norm(u)<1e-9: u=np.cross(d,[0,1.0,0])
    u/=np.linalg.norm(u); v=np.cross(d,u)
    V=a*np.eye(3); P=np.stack([V@u,V@v],1)  # projected vertices (origin projects to 0)
    L=1.5*a; s=rng.uniform(-L,L,(n,2))
    def intri(x):
        # barycentric
        A,B,C=P
        T=np.array([B-A,C-A]).T
        lam=np.linalg.solve(T,(x-A).T).T
        return (lam[:,0]>=0)&(lam[:,1]>=0)&(lam.sum(1)<=1)
    return (intri(s)&intri(-s)).mean()*(2*L)**2
ax=np.ones(3)/math.sqrt(3)
print(trace(ax), overlap(ax), a**2/math.sqrt(3))
for deg in (10,20,30,40):
    # rotate axis in azimuth around z
    th=math.radians(deg)
    phi=math.atan2(1,1)+th; el=math.asin(1/math.sqrt(3))
    d=np.array([math.cos(el)*math.cos(phi),math.cos(el)*math.sin(phi),math.sin(el)])
    t=trace(d); o=overlap(d)
    print(deg,t,o, 20*math.log10(t/(a**2/math.sqrt(3))))
