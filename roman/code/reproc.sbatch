#!/bin/bash
# raw (level 1) files of the sharp exposures, detectors 01 and 08 -> reprocess with jump detection off
cd ~/roman; mkdir -p uncal recal
ls cal/r01054020*_wfi0[18]_f146_cal.asdf | xargs -n1 basename | sed 's/_cal.asdf/_uncal.asdf/' > uncal_files.txt
get() { f=$1; [ -s uncal/$f ] && exit 0
  for i in 1 2 3; do curl -s -L -m 900 -A "python-urllib-catalog-fetch" -o uncal/$f.part -w "%{http_code}" "https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product?product_name=$f" > uncal/$f.log
    if grep -q 200 uncal/$f.log && head -c 5 uncal/$f.part | grep -q ASDF; then mv uncal/$f.part uncal/$f; rm uncal/$f.log; exit 0; fi; sleep 5; done
  echo "$f FAILED"; rm -f uncal/$f.part; }
export -f get
xargs -P 6 -I{} bash -c 'get {}' < uncal_files.txt
echo "FETCH: $(ls uncal/*.asdf | wc -l) of $(wc -l < uncal_files.txt)"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
ls uncal/*_uncal.asdf | xargs -P 10 -n 1 ./venv/bin/python reproc.py > logs/reproc_all.log 2>&1
echo "REPROC DONE: $(ls recal/*.asdf | wc -l) files"
