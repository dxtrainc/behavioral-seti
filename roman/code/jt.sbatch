#!/bin/bash
cd ~/roman
./venv/bin/python jumptest.py 08 > JUMPTEST_08.txt 2>&1 &
./venv/bin/python jumptest.py 01 > JUMPTEST_01.txt 2>&1 &
wait
