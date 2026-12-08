#!/bin/bash
cd ~/roman
for a in "08 recal" "01 recal" "01 cal"; do ./venv/bin/python phot2.py $a > logs/phot2_${a// /_}.log 2>&1 & done
wait
./venv/bin/python precision2.py 08 cal 08 recal 01 cal 01 recal > PRECISION2.txt 2>&1
