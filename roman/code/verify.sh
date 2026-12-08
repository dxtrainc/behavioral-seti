set -e
cd ~/roman; rm -rf verify; mkdir -p verify/wheel verify/gh verify/unz; cd verify
V=$(../venv/bin/python -c "import romancal;print(romancal.__version__)"); echo "installed romancal $V"
../venv/bin/pip show -f romancal 2>/dev/null | grep -E "^(Name|Version|Home-page|Author|Location|Installer)" ; cat ../venv/lib/python3.13/site-packages/romancal-$V.dist-info/INSTALLER; cat ../venv/lib/python3.13/site-packages/romancal-$V.dist-info/direct_url.json 2>/dev/null || echo "(no direct_url.json: installed from an index)"
echo "--- PyPI record"
curl -s -A "python-urllib-catalog-fetch" https://pypi.org/pypi/romancal/$V/json -o pypi.json
python3 - <<PY
import json; j=json.load(open("pypi.json")); i=j["info"]
print("project urls:", i.get("project_urls")); print("author:", i.get("author"), "|", i.get("author_email"))
for u in j["urls"]: print(u["filename"], u["upload_time"], "sha256", u["digests"]["sha256"], "| yanked", u["yanked"])
PY
echo "--- wheel downloaded again from PyPI"
../venv/bin/pip download romancal==$V --no-deps -d wheel -q; sha256sum wheel/*.whl
echo "--- installed files against the wheel's own RECORD"
cd unz; unzip -q ../wheel/*.whl; cd ..
python3 - <<PY
import csv, hashlib, base64, os, glob
sp=os.path.expanduser("~/roman/venv/lib/python3.13/site-packages/"); rec=glob.glob("unz/*.dist-info/RECORD")[0]; n=bad=miss=0
for path,h,size in csv.reader(open(rec)):
    if not h or ".dist-info/" in path: continue
    n+=1; f=sp+path
    if not os.path.exists(f): miss+=1; continue
    d=base64.urlsafe_b64encode(hashlib.sha256(open(f,"rb").read()).digest()).rstrip(b"=").decode()
    if "sha256="+d!=h: bad+=1; print("  DIFFERS", path)
print("files in wheel", n, "| missing in the installation", miss, "| differing", bad)
PY
echo "--- GitHub source at the release tag"
curl -s -A "python-urllib-catalog-fetch" https://api.github.com/repos/spacetelescope/romancal/git/refs/tags/$V | python3 -c "import json,sys; j=json.load(sys.stdin); print('tag ref:', j.get('ref'), j.get('object',{}).get('sha'), j.get('message',''))"
curl -s -A "python-urllib-catalog-fetch" https://api.github.com/repos/spacetelescope/romancal/releases/tags/$V | python3 -c "import json,sys; j=json.load(sys.stdin); print('release:', j.get('name'), '| published', j.get('published_at'), '| by', (j.get('author') or {}).get('login'), j.get('message',''))"
curl -s -L -A "python-urllib-catalog-fetch" -o gh.tar.gz https://github.com/spacetelescope/romancal/archive/refs/tags/$V.tar.gz; tar xzf gh.tar.gz -C gh; G=$(ls -d gh/*/)
python3 - "$G" <<PY
import sys, os, hashlib
g=sys.argv[1]; n=same=diff=only=0; dl=[]
for root,_,fs in os.walk("unz/romancal"):
    for f in fs:
        p=os.path.join(root,f); rel=os.path.relpath(p,"unz"); q=None
        for cand in (os.path.join(g,rel), os.path.join(g,"src",rel)):
            if os.path.exists(cand): q=cand
        n+=1
        if q is None: only+=1; dl.append("only in wheel: "+rel); continue
        if hashlib.sha256(open(p,"rb").read()).digest()==hashlib.sha256(open(q,"rb").read()).digest(): same+=1
        else: diff+=1; dl.append("differs: "+rel)
print("wheel files under romancal/:", n, "| identical to GitHub tag:", same, "| differ:", diff, "| only in wheel:", only)
for x in dl[:15]: print("  ", x)
PY
for p in roman_datamodels stcal crds; do echo "$p $(../venv/bin/pip show $p 2>/dev/null | grep ^Version)"; done
