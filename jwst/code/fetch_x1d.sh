#!/bin/bash
# public JWST NIRCam grism time-series spectra (x1dints) for AU Mic (programme 5311) and HD 189733 (1185, 1633)
cd ~/jwst; mkdir -p x1d
get() { f=$1; [ -s x1d/$f ] && exit 0
  for i in 1 2 3; do c=$(curl -s -L -m 1200 -A "python-urllib-catalog-fetch" -o x1d/$f.part -w "%{http_code}" "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:JWST/product/$f")
    if [ "$c" = 200 ] && head -c 6 x1d/$f.part | grep -q SIMPLE; then mv x1d/$f.part x1d/$f; exit 0; fi; sleep 5; done
  echo "$f FAILED $c"; rm -f x1d/$f.part; }
export -f get
cat aumic_x1d.txt hd189733_x1d.txt | xargs -P 6 -I{} bash -c 'get {}'
echo "FETCH DONE: $(ls x1d/*.fits | wc -l) of $(cat aumic_x1d.txt hd189733_x1d.txt | wc -l) files, $(du -sh x1d | cut -f1)"
