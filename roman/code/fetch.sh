#!/bin/bash
# Roman bulge F146 time series, one field, three detectors: calibrated level-2 images from MAST (public, anonymous)
cd ~/roman; mkdir -p cal
get() { f=$1; [ -s cal/$f ] && exit 0
  for i in 1 2 3; do curl -s -L -m 900 -A "python-urllib-catalog-fetch" -o cal/$f.part -w "$f http %{http_code} bytes %{size_download}\n" "https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product?product_name=$f" > cal/$f.log
    if grep -q "http 200" cal/$f.log && head -c 5 cal/$f.part | grep -q ASDF; then mv cal/$f.part cal/$f; cat cal/$f.log; rm cal/$f.log; exit 0; fi; sleep 5; done
  echo "$f FAILED $(cat cal/$f.log)"; rm -f cal/$f.part; }
export -f get
cut -d" " -f1 field_files.txt | xargs -P 6 -I{} bash -c 'get {}'
echo "FETCH DONE: $(ls cal/*.asdf | wc -l) of $(wc -l < field_files.txt) files, $(du -sh cal | cut -f1)"
