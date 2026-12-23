# D26 library: yearly activity series of Keck/HIRES stars, pair correlations, neighbour statistic, stratified permutation null
import glob, os, csv, numpy as np
D=os.path.expanduser("~/d26")
JD0=2453237.0            # first day after the 2004-08 HIRES detector change; earlier data are not used
NY=14                    # yearly bins from JD0
MINY=8                   # a star needs this many yearly bins
MINC=6                   # a pair needs this many common years
MAXLAG=7
PC2LY=3.2616
def load():
    pos={}
    for r in csv.DictReader(open(D+"/data/positions.csv")):
        try: plx=float(r["plx"]); e=float(r["e_plx"]); bv=float(r["b_v"])
        except ValueError: continue
        if plx<=0 or plx/e<5: continue
        if r["name"] in pos: continue
        pos[r["name"]]=(float(r["ra"]),float(r["de"]),1000.0/plx,bv,r["hip"])
    names=[];X=[];P=[]
    seen=set()
    for nm in sorted(pos):
        a=np.loadtxt(D+"/data/keck/%s_KECK.vels"%nm,ndmin=2)
        jd=a[:,0];S=a[:,3];ok=(S>0)&(S<5)&(jd>=JD0)
        if ok.sum()<MINY: continue
        y=np.floor((jd[ok]-JD0)/365.25).astype(int); ls=np.log(S[ok])
        x=np.full(NY,np.nan)
        for k in range(NY):
            m=y==k
            if m.any(): x[k]=np.median(ls[m])
        if np.isfinite(x).sum()<MINY: continue
        if pos[nm][4] in seen: continue          # one series per Hipparcos entry
        seen.add(pos[nm][4])
        names.append(nm);X.append(x);P.append(pos[nm][:4])
    X=np.array(X);P=np.array(P)
    return names,X,P
def xyz(P):
    ra=np.radians(P[:,0]);de=np.radians(P[:,1]);d=P[:,2]
    return np.c_[d*np.cos(de)*np.cos(ra),d*np.cos(de)*np.sin(ra),d*np.sin(de)]
def classes(P):
    # strata: distance tercile x colour tercile; used for the common mode (colour only) and for the permutation
    dq=np.quantile(P[:,2],[1/3,2/3]);cq=np.quantile(P[:,3],[1/3,2/3])
    dc=np.digitize(P[:,2],dq);cc=np.digitize(P[:,3],cq)
    return dc,cc
def clean(X,cc):
    # per star: remove its mean; per colour class and year: remove the median over stars (instrument); standardise
    X=X-np.nanmean(X,axis=1,keepdims=True)
    for c in np.unique(cc):
        m=cc==c
        X[m]=X[m]-np.nanmedian(X[m],axis=0,keepdims=True)
    X=X-np.nanmean(X,axis=1,keepdims=True)
    return X/np.nanstd(X,axis=1,keepdims=True)
def zmats(X):
    # Z[l+MAXLAG][i,j] = Fisher z of corr(x_i(y+l), x_j(y)) times sqrt(n-3); W = sqrt(n-3) (0 if fewer than MINC common years)
    n=X.shape[0];Z=np.zeros((2*MAXLAG+1,n,n),np.float32);W=np.zeros_like(Z)
    for l in range(-MAXLAG,MAXLAG+1):
        A=np.full_like(X,np.nan)
        if l>=0: A[:,:NY-l]=X[:,l:]
        else: A[:,-l:]=X[:,:NY+l]
        fa=np.isfinite(A).astype(float);fb=np.isfinite(X).astype(float)
        a=np.nan_to_num(A);b=np.nan_to_num(X)
        nn=fa@fb.T
        sa=a@fb.T;sb=fa@b.T;sab=a@b.T;saa=(a*a)@fb.T;sbb=fa@(b*b).T
        with np.errstate(all="ignore"):
            cov=sab-sa*sb/nn;va=saa-sa*sa/nn;vb=sbb-sb*sb/nn
            r=cov/np.sqrt(va*vb)
        r=np.clip(np.nan_to_num(r),-0.999,0.999)
        w=np.sqrt(np.maximum(nn-3,0));w[nn<MINC]=0
        Z[l+MAXLAG]=np.arctanh(r)*w;W[l+MAXLAG]=w
    return Z,W
def geometry(P,r0,rmin=0.1,theta=10.0,far=20.0):
    q=xyz(P);n=len(q)
    i,j=np.triu_indices(n,1)
    s=np.linalg.norm(q[i]-q[j],axis=1)
    u=q/np.linalg.norm(q,axis=1,keepdims=True)
    ang=np.degrees(np.arccos(np.clip((u[i]*u[j]).sum(1),-1,1)))
    lag=np.rint((P[i,2]-P[j,2])*PC2LY).astype(int)
    near=(s>rmin)&(s<=r0)
    sky=(ang<theta)&(s>far)
    return i,j,s,lag,near,sky
def stat(Z,W,perm,i,j,lag,sel,uselag):
    ii=perm[i[sel]];jj=perm[j[sel]]
    if uselag:
        l=lag[sel];ok=np.abs(l)<=MAXLAG
        ii=ii[ok];jj=jj[ok];l=l[ok]+MAXLAG
    else: l=np.full(len(ii),MAXLAG)
    w=W[l,ii,jj]
    if w.sum()==0: return 0.0,0
    return float(Z[l,ii,jj].sum()/np.sqrt((w>0).sum())),int((w>0).sum())
def strat_perm(rng,dc,cc):
    perm=np.arange(len(dc))
    for a in range(3):
        for b in range(3):
            m=np.where((dc==a)&(cc==b))[0]
            perm[m]=rng.permutation(m)
    return perm
