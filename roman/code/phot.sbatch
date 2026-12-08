#!/bin/bash
cd ~/roman
for d in 01 08 14; do ./venv/bin/python phot.py $d > logs/phot_$d.log 2>&1 & done
wait; tail -1 logs/phot_*.log
