# D26 power: thresholds from stratified permutations; injections into PERMUTED data (real neighbour pairs are never scored here)
import sys, numpy as np, d26_lib as L
r0=float(sys.argv[1]) if len(sys.argv)>1 else 5.0
names,X,P=L.load(); dc,cc=L.classes(P)
i,j,s,lag,near,sky=L.geometry(P,r0)
q=L.xyz(P); n=len(names)
Xc=L.clean(X.copy(),cc); Z,W=L.zmats(Xc)
rng=np.random.default_rng([26,2])
T=np.array([[L.stat(Z,W,p,i,j,lag,near,False)[0],L.stat(Z,W,p,i,j,lag,near,True)[0],L.stat(Z,W,p,i,j,lag,sky,False)[0]] for p in (L.strat_perm(rng,dc,cc) for _ in range(2000))])
thr=np.quantile(T,0.995,axis=0)
print("D26 POWER | r0 %.0f pc | stars %d | thresholds (99.5th pct of 2,000 stratified permutations): A as observed %.2f, B emission time %.2f, sky control %.2f | permutation mean, sd: A %.2f %.2f, B %.2f %.2f"%(r0,n,thr[0],thr[1],thr[2],T[:,0].mean(),T[:,0].std(),T[:,1].mean(),T[:,1].std()))
rng=np.random.default_rng([26,3])
T2=np.array([[L.stat(Z,W,p,i,j,lag,near,False)[0],L.stat(Z,W,p,i,j,lag,near,True)[0]] for p in (L.strat_perm(rng,dc,cc) for _ in range(2000))])
print("further 2,000 permutations above threshold: A %.4f, B %.4f (0.005 intended each)"%((T2[:,0]>thr[0]).mean(),(T2[:,1]>thr[1]).mean()))
# injection: a field shared among neighbours (Gaussian kernel, scale r0/2), fraction f of each star variance
dist=np.linalg.norm(q[:,None]-q[None],axis=2); K=np.exp(-0.5*(dist/(r0/2))**2); K/=np.sqrt((K**2).sum(1,keepdims=True))
dl=np.rint(P[:,2]*L.PC2LY).astype(int); LT=dl.max()+L.NY+5
ident=np.arange(n)
def field(rng,mode):
    u=rng.standard_normal((n,LT))
    for t in range(1,LT): u[:,t]=0.7*u[:,t-1]+np.sqrt(1-0.49)*u[:,t]      # smooth in time
    g=K@u
    if mode=="A": return g[:,:L.NY]
    return np.array([g[k,LT-L.NY-dl[k]:LT-dl[k]] for k in range(n)])       # emission time: x_k(y)=G(y-d_k)
for mode in ("A","B"):
    for f in (0.05,0.1,0.2,0.3,0.5):
        hit=[0,0];tv=[]
        for d in range(60):
            p=L.strat_perm(rng,dc,cc); Xp=X[p].copy()
            Xp=(Xp-np.nanmean(Xp,1,keepdims=True))/np.nanstd(Xp,1,keepdims=True)
            g=field(rng,mode); g=(g-g.mean(1,keepdims=True))/g.std(1,keepdims=True)
            Xi=np.sqrt(1-f)*Xp+np.sqrt(f)*g
            Zi,Wi=L.zmats(L.clean(Xi,cc))
            a=L.stat(Zi,Wi,ident,i,j,lag,near,False)[0];b=L.stat(Zi,Wi,ident,i,j,lag,near,True)[0]
            hit[0]+=a>thr[0];hit[1]+=b>thr[1];tv.append((a,b))
        tv=np.median(tv,0)
        print("inject %s (shared in step %s), fraction of variance %.2f: family A above threshold %3d%%, family B %3d%% | median A %.2f, B %.2f"%(mode,"as observed" if mode=="A" else "at emission",f,100*hit[0]/60,100*hit[1]/60,tv[0],tv[1]))
