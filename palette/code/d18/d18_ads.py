#!/usr/bin/env python3
"""D18 prior-art search in NASA ADS (full text). Needs a personal ADS API token in ~/.ads/dev_key (chmod 600).
Fixed query list; writes ~/d18/PRIOR_ART_ADS.txt (query, hit count, top 40 by relevance). Queries name no person or project."""
import os, json, time, urllib.parse, urllib.request
TOK = open(os.path.expanduser("~/.ads/dev_key")).read().strip()
TS = "(technosignature OR technosignatures OR SETI OR \"extraterrestrial intelligence\")"
Q = [
 "full:\"rotation period\" abs:" + TS,
 "full:(\"rotation periods\" OR \"stellar rotation\") title:" + TS,
 "full:(\"gyrochronology\" OR \"rotational modulation\") abs:" + TS,
 "full:(\"spin-up\" OR \"spin-down\" OR \"angular momentum\") full:\"stellar engineering\"",
 "full:(\"star lifting\" OR starlifting OR \"stellar husbandry\") full:\"rotation\"",
 "abs:" + TS + " full:(\"group of stars\" OR \"groups of stars\" OR \"neighbouring stars\" OR \"neighboring stars\") full:\"rotation\"",
 "abs:" + TS + " full:\"Gaia\" full:\"rotation period\"",
 "abs:" + TS + " full:(beacon OR beacons) full:(\"stellar variability\" OR \"variable stars\" OR \"rotation\") year:2000-2026",
 "full:\"quantogram\" collection:astronomy",
 "full:\"cosine quantogram\"",
 "abs:(\"rotation periods\") abs:(quantized OR quantised OR commensurate OR \"integer multiples\") collection:astronomy",
 "abs:(\"rotation periods\") abs:(\"spatially correlated\" OR \"spatial correlation\" OR \"neighbouring stars\" OR \"neighboring stars\") collection:astronomy",
 "abs:(\"rotation periods\" OR \"rotation period\") abs:(\"co-moving\" OR comoving OR \"moving group\") abs:Gaia year:2018-2026",
 "abs:" + TS + " full:(\"modulate\" OR \"modulated\" OR \"modulation\") full:\"star\" full:(\"artificial\" ) full:\"rotation period\"",
 "abs:" + TS + " abs:(Cepheid OR \"RR Lyrae\" OR pulsation OR pulsating)",
 "citations(arXiv:0809.0339)",
 "citations(arXiv:1409.1265)",
 "citations(arXiv:2610.31860)",
 "citations(arXiv:2607.07781)",
 "abs:" + TS + " abs:(\"anomalous\" OR \"anomaly\" OR \"anomalies\") abs:(Gaia OR Kepler OR TESS) abs:(stars OR stellar) year:2015-2026",
]
out = ["D18 PRIOR ART - NASA ADS full-text search, " + time.strftime("%Y-%m-%d %H:%M %Z"), ""]
for q in Q:
    url = "https://api.adsabs.harvard.edu/v1/search/query?" + urllib.parse.urlencode(
        {"q": q, "fl": "bibcode,title,first_author,year,citation_count", "rows": 40, "sort": "score desc"})
    req = urllib.request.Request(url, headers={"Authorization": "Bearer " + TOK, "User-Agent": "python-urllib-catalog-fetch"})
    try:
        d = json.load(urllib.request.urlopen(req, timeout=60))["response"]
    except Exception as e:
        out += ["QUERY " + q, "   FAILED: %r" % e, ""]; continue
    out.append("QUERY %s\n   hits %d" % (q, d["numFound"]))
    for x in d["docs"]:
        out.append("   %s  %s  %-18s cit %4d  %s" % (x.get("bibcode"), x.get("year"), (x.get("first_author") or "")[:18],
                                                   x.get("citation_count") or 0, (x.get("title") or [""])[0][:150]))
    out.append(""); time.sleep(1)
open(os.path.expanduser("~/d18/PRIOR_ART_ADS.txt"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
