#!/bin/bash
# Amendment 3 (peak-frequency rule) validation on every masked test of blind rounds 1-4 (truth known).
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4; O=~/blind/amend3_validation; mkdir -p $O; P="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore"
cd ~/blind && python3 mk_peakdiag.py
cd ~/sdo
FOLD_KMAX=300 PEAKS="carr,42;carr,126;carr,294;carrS,39" $P ~/blind/peakdiag_disc.py ~/blind/round1/B3.npz > $O/r1_B3_disc.txt 2>&1 &
FOLD_KMAX=300 PEAKS="eq,19" $P ~/blind/peakdiag_disc.py ~/blind/round3/B3.npz > $O/r3_B3_disc.txt 2>&1 &
PEAKS="eqS,103;eqS,309" $P ~/blind/peakdiag_disc.py ~/blind/round3/B4.npz > $O/r3_B4_disc.txt 2>&1 &
PEAKS="carrS,465" $P ~/blind/peakdiag_disc.py ~/blind/round4/B4.npz > $O/r4_B4_disc.txt 2>&1 &
cd ~/radio
( for q in 0 1 2 3; do $P ~/blind/peakdiag_radio.py fold_radio_aud ~/blind/round4/B1.npz $q carrS 239; done > $O/r4_B1_norp.txt 2>&1 ) &
( $P ~/blind/peakdiag_radio.py fold_harps_aud ~/blind/round2/B2.npz 3 coreS 1362
  $P ~/blind/peakdiag_radio.py fold_harps_aud ~/blind/round3/B2.npz 1 eq 440; $P ~/blind/peakdiag_radio.py fold_harps_aud ~/blind/round3/B2.npz 1 eq 1320
  $P ~/blind/peakdiag_radio.py fold_harps_aud ~/blind/round4/B2.npz 0 eqS 576; $P ~/blind/peakdiag_radio.py fold_harps_aud ~/blind/round4/B2.npz 0 eqS 1728 ) > $O/r234_B2_harps.txt 2>&1 &
wait; echo AMEND3_VALIDATION_DONE > $O/DONE
