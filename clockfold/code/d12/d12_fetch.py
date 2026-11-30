import json, urllib.request, os
os.chdir(os.path.expanduser("~/d12/data")); n = 0
for f in json.load(open("../meta_VKL316.json"))["data"]["latestVersion"]["files"]:
    df = f["dataFile"]; dl = f.get("directoryLabel", ""); fn = df["filename"]; fid = df["id"]
    if "smearing" in fn or fn.endswith(".pdf"): continue
    if dl: os.makedirs(dl, exist_ok=True)
    urllib.request.urlretrieve("https://dataverse.harvard.edu/api/access/datafile/%d?format=original" % fid, os.path.join(dl, fn) if dl else fn); n += 1
for f in json.load(open("../meta_SCRUCD.json"))["data"]["latestVersion"]["files"]:
    df = f["dataFile"]; fid = df["id"]
    if df["filename"] in ("IceCube_Gold_Bronze_Tracks.tab", "a_README"):
        urllib.request.urlretrieve("https://dataverse.harvard.edu/api/access/datafile/%d?format=original" % fid, "icecat_" + df["filename"]); n += 1
print("downloaded", n)
