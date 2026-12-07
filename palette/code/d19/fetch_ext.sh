#!/bin/bash
# D19 feasibility: independent rotation-period catalogues (clock-free download; no group statistic).
cd ~/d19/ext
UA="python-urllib-catalog-fetch"
Z=https://zenodo.org/api/records/19917941/files
for f in tars_table_2.feather HOW_TO_USE.md boyle_tars_accepted.pdf; do [ -s $f ] || curl -sS -L -m 3600 -A "$UA" -o $f "$Z/$f/content"; done
V="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
get() { [ -s $1.tsv ] || curl -sS -m 1800 -A "$UA" -o $1.tsv "$V?-source=$2&-out.max=unlimited&-out.all"; }
get mcquillan2014 "J/ApJS/211/24/table1"
get santos2019 "J/ApJS/244/21/table1"
get santos2021 "J/ApJS/255/17/table1"
get reinhold2020_k2 "J/A+A/635/A43"
get gordon2021_k2 "J/ApJ/913/70"
ls -la; for f in *.tsv; do echo "$f rows $(grep -vc "^#" $f)"; grep -m3 "^#Title\|^#Table\|^#Name" $f; done
sha256sum * > SHA256SUMS; echo FETCH DONE
