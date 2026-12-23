# positions and parallaxes for the Keck stars from the Hipparcos table of the ESA Gaia archive (by HD or HIP number)
import glob, os, re, csv, io, urllib.request, urllib.parse, urllib.error, time
D=os.path.expanduser("~/d26")
names=[os.path.basename(f)[:-10] for f in sorted(glob.glob(D+"/data/keck/*_KECK.vels"))]
hd={};hip={};other=[]
for nm in names:
    m=re.fullmatch(r"HD(\d+)([A-Za-z]*)",nm)
    if m: hd.setdefault(int(m.group(1)),[]).append(nm); continue
    m=re.fullmatch(r"HIP(\d+)([A-Za-z]*)",nm)
    if m: hip.setdefault(int(m.group(1)),[]).append(nm); continue
    other.append(nm)
def q(adql):
    data=urllib.parse.urlencode({"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":adql}).encode()
    r=urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync",data=data,headers={"User-Agent":"python-urllib-catalog-fetch"})
    for k in range(6):
        try: return list(csv.DictReader(io.StringIO(urllib.request.urlopen(r,timeout=120).read().decode())))
        except urllib.error.HTTPError as e:
            print("HTTP",e.code,e.read()[:200],"retry",k,flush=True); time.sleep(20*(k+1))
    raise SystemExit("service not answering; stopped")
rows=[]
for col,keys in (("hd",sorted(hd)),("hip",sorted(hip))):
    for i in range(0,len(keys),80):
        ch=keys[i:i+80]
        rows+= [(col,r) for r in q("SELECT hip,hd,ra,de,plx,e_plx,vmag,b_v,sptype,ccdm,ncomp FROM public.hipparcos WHERE %s IN (%s)"%(col,",".join(map(str,ch))))]
        time.sleep(2)
out=open(D+"/data/positions.csv","w"); w=csv.writer(out)
w.writerow(["name","hip","hd","ra","de","plx","e_plx","vmag","b_v","sptype","ccdm","ncomp"])
done=set()
for col,r in rows:
    key=int(r[col]); lst=(hd if col=="hd" else hip).get(key,[])
    for nm in lst:
        if (nm,r["hip"]) in done: continue
        done.add((nm,r["hip"]))
        w.writerow([nm]+[r[k] for k in ["hip","hd","ra","de","plx","e_plx","vmag","b_v","sptype","ccdm","ncomp"]])
out.close()
got={d[0] for d in done}
print("stars",len(names),"| HD names",sum(map(len,hd.values())),"HIP names",sum(map(len,hip.values())),"other",len(other))
print("matched in Hipparcos:",len(got),"| rows written",len(done),"| unmatched HD/HIP names:",len([n for n in names if n not in got and n not in other]))
