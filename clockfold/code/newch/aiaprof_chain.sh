#!/bin/bash
# Test 22 re-reduction (Amendment 2): AIA 1700 synoptic radial profiles, 2010-2025, 3 years at a time, 4 connections each.
cd ~/newch; export OMP_NUM_THREADS=1
printf "%s\n" 2014 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024 2025 2010 2011 2012 2013 | \
  xargs -P 3 -I{} sh -c "nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore aia_profile.py {} aiaprof 4 > aiaprof/log_{}.txt 2>&1"
echo "AIAPROF_DONE $(date)" >> aiaprof/chain.log
