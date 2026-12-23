# pair counts only (positions and coverage; no series is correlated here)
import numpy as np, d26_lib as L
names,X,P=L.load()
print("stars with a parallax (5 sigma), >= %d yearly bins after the detector change: %d"%(L.MINY,len(names)))
print("distance pc: median %.1f, quartiles"%np.median(P[:,2]),np.percentile(P[:,2],[25,75]).round(1),"| within 25 pc:",(P[:,2]<25).sum(),"| within 50 pc:",(P[:,2]<50).sum())
print("yearly bins per star: median",np.median(np.isfinite(X).sum(1)))
for r0 in (3,5,8,10):
    i,j,s,lag,near,sky=L.geometry(P,r0)
    fx=np.isfinite(X).astype(float);nn=(fx@fx.T)[i,j]
    print("r0 %2d pc: neighbour pairs %5d, with >= %d common years %5d, of which |lag| <= %d yr %5d | stars in at least one pair %d | pairs closer than 0.1 pc (set aside) %d"%(r0,near.sum(),L.MINC,(near&(nn>=L.MINC)).sum(),L.MAXLAG,(near&(nn>=L.MINC)&(abs(lag)<=L.MAXLAG)).sum(),len(np.unique(np.r_[i[near],j[near]])),(s<=0.1).sum()))
print("control pairs (within 10 deg on the sky, more than 20 pc apart):",sky.sum())
