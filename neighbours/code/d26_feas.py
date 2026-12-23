# D26 feasibility: order-free numbers only (no pair statistics, no positions)
import glob, os, numpy as np, re, collections
fs = sorted(glob.glob(os.path.expanduser("~/d26/data/keck/*_KECK.vels")))
n=[];span=[];ns=[];t0=[];t1=[];sd=[];bad=0;kinds=collections.Counter();pre=0;post=0
for f in fs:
    nm=os.path.basename(f)[:-10]
    kinds[re.match(r"[A-Za-z]*",nm).group(0) or "num"]+=1
    try: a=np.loadtxt(f,ndmin=2)
    except Exception: bad+=1; continue
    if a.shape[0]==0: bad+=1; continue
    jd=a[:,0]; S=a[:,3]; ok=(S>0)&(S<5)
    jd=jd[ok]; S=S[ok]
    n.append(len(jd))
    if len(jd)<2: span.append(0); ns.append(len(jd)); continue
    yr=np.floor((jd-2450000-100)/365.25)   # season index
    span.append((jd.max()-jd.min())/365.25); ns.append(len(np.unique(yr)))
    t0.append(jd.min()); t1.append(jd.max())
    pre+=np.sum(jd<2453236); post+=np.sum(jd>=2453236)
    if len(jd)>=10: sd.append(np.std(S)/np.median(S))
n=np.array(n);span=np.array(span);ns=np.array(ns)
print("files",len(fs),"unreadable",bad,"| name kinds",dict(kinds.most_common(12)))
print("observations with a usable S:",n.sum(),"| before / after the 2004-08 detector change:",pre,post)
print("first, last JD:",min(t0),max(t1),"= years",1996+(min(t0)-2450083.5)/365.25,1996+(max(t1)-2450083.5)/365.25)
print("obs per star: median",np.median(n),"quartiles",np.percentile(n,[25,75]))
for k in (5,8,10,12,15): print("stars with >= %d seasons observed: %d"%(k,np.sum(ns>=k)), "| and span >= 10 yr:",np.sum((ns>=k)&(span>=10)))
print("fractional scatter of S (stars with >=10 obs): median %.3f, quartiles"%np.median(sd),np.percentile(sd,[25,75]).round(3))
