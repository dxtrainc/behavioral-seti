#!/bin/bash
cd ~/d12/data
python3 -c "
import json
for f in json.load(open('../meta_VKL316.json'))['data']['latestVersion']['files']:
    d = f['dataFile']; fn = d['filename']; dl = f.get('directoryLabel', '')
    if 'smearing' in fn or fn.endswith('.pdf'): continue
    print(d['id'], (dl + '/' if dl else '') + fn)
for f in json.load(open('../meta_SCRUCD.json'))['data']['latestVersion']['files']:
    d = f['dataFile']
    if d['filename'] in ('IceCube_Gold_Bronze_Tracks.tab', 'a_README'): print(d['id'], 'icecat_' + d['filename'])
" | while read id path; do mkdir -p "$(dirname "$path")"; curl -sL -o "$path" "https://dataverse.harvard.edu/api/access/datafile/$id"; echo "$(stat -c %s "$path") $path"; done
