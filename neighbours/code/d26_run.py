# D26 driver: test | gates | real.  real refuses without the seal marker, verified checksums and passed gates.
import sys, os, subprocess, datetime, numpy as np, d26_lib as L
D=os.path.expanduser("~/d26"); R0=5.0; NP=2000
mode=sys.argv[1] if len(sys.argv)>1 else ""
if mode not in ("test","gates","real"): raise SystemExit("usage: d26_run.py test|gates|real")
def verify():
    if not os.path.exists(D+"/SEALED_OK"): raise SystemExit("REFUSED: not sealed")
    for f in ("D26_PREREG.sha256","d26_code.sha256","d26_data.sha256"):
        if subprocess.run(["sha256sum","-c","--quiet",f],cwd=D,capture_output=True).returncode: raise SystemExit("REFUSED: checksum mismatch in "+f)
if mode in ("gates","real"): verify()
if mode=="real" and not os.path.exists(D+"/GATES_OK"): raise SystemExit("REFUSED: gates not passed")
out=[]
def say(s): print(s,flush=True); out.append(s)
names,X,P=L.load(); dc,cc=L.classes(P); n=len(names)
i,j,s,lag,near,sky=L.geometry(P,R0)
Z,W=L.zmats(L.clean(X.copy(),cc))
def T3(p): return [L.stat(Z,W,p,i,j,lag,near,False)[0],L.stat(Z,W,p,i,j,lag,near,True)[0],L.stat(Z,W,p,i,j,lag,sky,False)[0]]
def reduced(p,uselag):
    # check (b): T after removing the five stars (positions) that contribute most to it
    ii=i[near];jj=j[near]
    if uselag:
        l=lag[near];ok=np.abs(l)<=L.MAXLAG;ii=ii[ok];jj=jj[ok];l=l[ok]+L.MAXLAG
    else: l=np.full(len(ii),L.MAXLAG)
    z=Z[l,p[ii],p[jj]];w=W[l,p[ii],p[jj]]>0
    c=np.bincount(ii,z,n)+np.bincount(jj,z,n)
    top=np.argsort(c)[-5:]
    keep=w&~np.isin(ii,top)&~np.isin(jj,top)
    return float(z[keep].sum()/np.sqrt(max(keep.sum(),1))),[names[k] for k in top[::-1]]
rng=np.random.default_rng([26,2]); perms=[L.strat_perm(rng,dc,cc) for _ in range(NP)]
T=np.array([T3(p) for p in perms]); thr=np.quantile(T,0.995,axis=0)
head="D26 %s | %s | stars %d | neighbour pairs %d | sky-control pairs %d"%(mode.upper(),datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),n,int(near.sum()),int(sky.sum()))
say(head); say("thresholds (99.5th percentile of %d stratified permutations): A as observed %.2f, B at emission %.2f, sky control %.2f"%(NP,thr[0],thr[1],thr[2]))
def score(p,label):
    say(""); say("ARRANGEMENT: "+label)
    t=T3(p); cand=False
    for k,fam in enumerate(("A as observed","B at emission")):
        pv=(1+(T[:,k]>=t[k]).sum())/(NP+1)
        above=t[k]>thr[k]
        say("family %-14s T %.2f | threshold %.2f | p within family %.4f | %s"%(fam,t[k],thr[k],pv,"ABOVE THRESHOLD" if above else "below"))
        if above:
            a_ok=t[2]<thr[2]
            red,top=reduced(p,k==1); r95=np.quantile([reduced(q,k==1)[0] for q in perms],0.95); b_ok=red>r95
            say("   check (a) sky control T %.2f against %.2f -> %s"%(t[2],thr[2],"pass" if a_ok else "FAIL (observational)"))
            say("   check (b) without the five largest contributors (%s): T %.2f against %.2f -> %s"%(", ".join(top),red,r95,"pass" if b_ok else "FAIL (a few stars)"))
            cand|=(a_ok and b_ok)
    say("sky control (10 deg on the sky, more than 20 pc apart): T %.2f | threshold %.2f | %s"%(t[2],thr[2],"ABOVE" if t[2]>thr[2] else "below"))
    say("RESULT (%s): %s"%(label,"CANDIDATE" if cand else "no candidate")); return cand
def gates():
    rng=np.random.default_rng([26,3]); T2=np.array([T3(L.strat_perm(rng,dc,cc)) for _ in range(NP)])
    fa=(T2[:,0]>thr[0]).mean();fb=(T2[:,1]>thr[1]).mean()
    g1=(0.001<=fa<=0.012) and (0.001<=fb<=0.012)
    say("G1 null calibration, %d further permutations above threshold: A %.4f, B %.4f (0.001 to 0.012 required) -> %s"%(NP,fa,fb,"PASS" if g1 else "FAIL"))
    c=score(L.strat_perm(np.random.default_rng([26,9]),dc,cc),"REHEARSAL, a permuted arrangement in place of the real one")
    say("G4 rehearsal reports no candidate -> %s"%("PASS" if not c else "FAIL")); return g1 and not c
if mode=="test":
    ok=gates(); os.makedirs(D+"/test",exist_ok=True); open(D+"/test/TEST_GATES.txt","w").write("\n".join(out)+"\n"); say("test gates: "+("PASS" if ok else "FAIL"))
elif mode=="gates":
    ok=gates(); open(D+"/GATES.txt","w").write("\n".join(out)+"\n")
    if ok: open(D+"/GATES_OK","w").write(head+"\n"); say("GATES_OK")
else:
    score(np.arange(n),"REAL")
    open(D+"/D26_RESULT.txt","w").write("\n".join(out)+"\n")
