#!/bin/bash
cd ~/newch; P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore"
$P reduce_newch.py euvs18 16 > reduce_euvs18.log 2>&1 && $P prep_newch.py euvs18 > prep_euvs18.log 2>&1 && ./d3b_chain.sh
