# D19 feasibility (clock-free / single-star comparisons only; no group statistic of periods)
import numpy as np, pyarrow.feather as pf
from scipy.spatial import cKDTree
c=np.load("../d18/census/c0_stars.npz"); p=np.load("../d18/prep/B/prep.npz")
t=pf.read_table("ext/tars_table_2.feather",columns=["dr3_source_id","ra","dec","parallax","Tmag","adopted_period","adopted_period_unc","flag_multiple_periods","flag_possible_binary","final_n_contams","flag_one_cvz_sector","flag_doubled_period","n_secs"])
class Col(np.ndarray):
    @property
    def values(self): return np.asarray(self)
    def fillna(self,v): return np.nan_to_num(np.asarray(self,float),nan=v).view(Col)
class T:
    def __init__(s,d): s.__dict__.update(d)
    def __len__(s): return len(s.ra)
    def __getitem__(s,m): return T({k:np.asarray(v)[m].view(Col) for k,v in s.__dict__.items()})
t=T({n:np.asarray(t.column(n).to_numpy(zero_copy_only=False)).view(Col) for n in t.column_names})
print("TARS rows",len(t),"| period pct",np.round(np.nanpercentile(t.adopted_period,[1,10,50,90,99]),2),"| unc/P pct",np.round(np.nanpercentile(t.adopted_period_unc/t.adopted_period,[10,50,90]),4),"| n_secs pct",np.percentile(t.n_secs,[10,50,90]),"| Tmag pct",np.round(np.nanpercentile(t.Tmag,[10,50,90]),1))
clean=(~t.flag_possible_binary.astype(bool))&(~t.flag_one_cvz_sector.astype(bool))&(t.final_n_contams.fillna(0)==0)
multi=clean&(t.n_secs>=2)
print("TARS clean (no binary/contaminant/one-CVZ-sector):",clean.sum(),"| clean and >=2 sectors:",multi.sum(),"| doubled-period flag:",t.flag_doubled_period.sum())
for nm,m in (("all",np.ones(len(t),bool)),("clean",np.asarray(clean)),("clean >=2 sectors",np.asarray(multi))):
    mm=m&(t.parallax.values>2.5); d=3261.56/t.parallax.values[mm]
    ra=np.radians(t.ra.values[mm]); de=np.radians(t.dec.values[mm])
    xyz=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]*d[:,None]
    tr=cKDTree(xyz); out=[]
    for R in (30,45):
        n=tr.query_ball_point(xyz[::20],R,return_length=True)-1; out.append("R=%d ly: median neighbours %d, isolated(<11) %.0f%%"%(R,np.median(n),100*(n<11).mean()))
    uu=(t.adopted_period_unc/t.adopted_period).values[mm]
    print("  TARS %-18s within 1305 ly: %7d stars | median unc/P %.4f | %s"%(nm,mm.sum(),np.nanmedian(uu)," ; ".join(out)))
# match to Gaia DR4 by source id
sid=c["sid"]; o=np.argsort(sid); j=np.searchsorted(sid[o],t.dr3_source_id.values); j[j>=len(sid)]=0
hit=sid[o][j]==t.dr3_source_id.values; gi=o[j[hit]]; tt=t[hit]
sep=np.hypot((c["ra"][gi]-tt.ra.values)*np.cos(np.radians(tt.dec.values)),c["dec"][gi]-tt.dec.values)*3600
print("\nTARS stars found in our DR4 download (parallax>2 mas) by source id:",hit.sum(),"| position offset arcsec pct 50/99: %.2f %.2f"%tuple(np.percentile(sep,[50,99])))
Pg=c["P"][gi]; Pt=tt.adopted_period.values; has=np.isfinite(Pg)&(Pg>0)
print("  of which have a Gaia DR4 rotation period:",has.sum())
gold=np.isin(sid[gi],p["sid"])
def comp(m,lab):
    r=np.log(Pt[m]/Pg[m]); ag=np.abs(r)<0.1; hf=np.abs(r-np.log(0.5))<0.1; db=np.abs(r-np.log(2))<0.1
    s=1.4826*np.median(np.abs(r[ag]-np.median(r[ag])))
    print("  %-34s n %6d | agree within 10%%: %.1f%% | TESS = half: %.1f%% | TESS = double: %.1f%% | scatter of agreeing pairs %.2f%% | Gaia P pct %s | TESS P pct %s"%(lab,m.sum(),100*ag.mean(),100*hf.mean(),100*db.mean(),100*s,np.round(np.percentile(Pg[m],[10,50,90]),1),np.round(np.percentile(Pt[m],[10,50,90]),1)))
comp(has,"any Gaia period")
comp(has&gold,"pass-B gold sample")
comp(has&gold&(Pg<10),"pass-B gold, Gaia P < 10 d")
comp(has&gold&(Pg>=13),"pass-B gold, Gaia P >= 13 d")
comp(has&gold&np.asarray(clean)[hit]&(tt.n_secs.values>=2),"pass-B gold, TARS clean >=2 sec")
print("  pass-B gold stars:",len(p["sid"]),"| with a TARS period:",(has&gold).sum(),"(%.1f%%)"%(100*(has&gold).sum()/len(p["sid"])))
inT=np.isin(p["sid"],tt.dr3_source_id.values)
for k in (16,64):
    mem=p["idx"][:,:k]; st=p["strat%d"%k]; n=inT[mem].sum(axis=1); e=(st==1)|(st==2)
    print("  k=%d eligible groups %d | median members with a TARS period %d | groups with >= 75%% of members: %d"%(k,e.sum(),np.median(n[e]),(n[e]>=0.75*k).sum()))
# Kepler / K2 positional match (2 arcsec, Gaia moved back to J2000)
def rd(fn,pc):
    rows=[l.rstrip("\n").split("\t") for l in open(fn) if l.strip() and not l.startswith("#")]
    h=rows[0]; rows=rows[3:]; ia,idd,ip=h.index("_RA"),h.index("_DE"),h.index(pc); A=[]
    for r in rows:
        try: A.append((float(r[ia]),float(r[idd]),float(r[ip])))
        except: pass
    return np.array(A)
dt=-17.5; cd=np.cos(np.radians(c["dec"]))
ra0=c["ra"]+np.nan_to_num(c["pmra"])*dt/3.6e6/np.maximum(cd,1e-6); de0=c["dec"]+np.nan_to_num(c["pmdec"])*dt/3.6e6
def unit(ra,de):
    ra=np.radians(ra); de=np.radians(de); return np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]
gt=cKDTree(unit(ra0,de0)); isB=np.isin(sid,p["sid"])
for nm,fn in (("Kepler McQuillan 2014","ext/mcquillan2014.tsv"),("Kepler Santos 2021","ext/santos2021.tsv"),("K2 Reinhold & Hekker 2020","ext/reinhold2020_k2.tsv")):
    A=rd(fn,"Prot"); A=A[np.isfinite(A[:,2])&(A[:,2]>0)]
    dd,ii=gt.query(unit(A[:,0],A[:,1])); ok=dd<2*np.radians(2/3600)/2
    Pg=c["P"][ii]; has=ok&np.isfinite(Pg)&(Pg>0); r=np.log(A[:,2]/np.where(has,Pg,1)); ag=np.abs(r[has])<0.1
    s=1.4826*np.median(np.abs(r[has][ag]-np.median(r[has][ag]))) if ag.sum()>10 else np.nan
    print("\n%s: %d stars with a period | in our DR4 volume: %d | also with a Gaia period: %d | in the pass-B gold sample: %d\n   agree within 10%%: %.1f%% | scatter of agreeing pairs %.2f%% | catalogue P pct %s"%(nm,len(A),ok.sum(),has.sum(),(has&isB[ii]).sum(),100*ag.mean() if has.sum() else np.nan,100*s,np.round(np.percentile(A[ok,2],[10,50,90]),1)))
    mg=has&isB[ii]
    if mg.sum()>20:
        rr=r[mg]; print("   pass-B gold only: agree %.1f%% | half %.1f%% | double %.1f%%"%(100*(np.abs(rr)<0.1).mean(),100*(np.abs(rr-np.log(.5))<0.1).mean(),100*(np.abs(rr-np.log(2))<0.1).mean()))
