#!/bin/bash
# Test 24 (constant clocks) on the existing datasets: TEST24_CONSTCLOCK_PREREG.txt + Amendment 1. Four lanes, nice 10, 1 BLAS thread.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
O=~/newch/runs/t24; mkdir -p $O; L=$O/t24_chain.log; log() { echo "$(date '+%F %T') $*" >> $L; }
N="nice -n 10 /home/dxtra/opt/sunpyenv/bin/python -W ignore"
laneA() { cd ~/sdo
  $N fold_disc16_orb_const.py comb1700_all.npz > $O/aia1700_disc16.txt 2>&1; log "A AIA 1700 disc done"
  FOLD_KMAX=300 FOLD_EPS=1e-4,3e-4,1e-3,3e-3 $N fold_disc16_orb_const.py combhmiM_all.npz > $O/hmiM_disc16.txt 2>&1; log "A HMI |B| disc done"
  FOLD_KMAX=300 $N fold_dop_disc_const.py combhmiV_2014.npz > $O/dop_disc_2014.txt 2>&1; log "A Dopplergram disc done"; }
laneB() { cd ~/radio
  $N fold_radio_const.py rstn1min.npz 8 > $O/rstn.txt 2>&1; log "B RSTN done"
  $N fold_radio_const.py norp1min.npz 4 > $O/norp.txt 2>&1; log "B NoRP done"
  FOLD_EPS=1e-5,3e-5,1e-4,3e-4 $N fold_radio_const.py norpv1min.npz 4 > $O/norp_vi.txt 2>&1; log "B NoRP V/I done"; }
laneC() { cd ~/sdo; $N fold_golf_vel_const.py > $O/golf_vel.txt 2>&1; log "C GOLF velocity done"
  cd ~/virgo; $N colour_test_const.py > $O/colour.txt 2>&1; log "C colour done"
  cd ~/radio; $N fold_harps_const.py ~/harpsn/harpsn_series.npz 4 > $O/harps_ccf.txt 2>&1; log "C HARPS-N CCF done"
  HARPS_NAMES=S-index HARPS_EPS=1e-5,3e-5,1e-4,3e-4 $N fold_harps_const.py ~/harpsn/harpsn_smw.npz 1 > $O/harps_sindex.txt 2>&1; log "C S-index done"; }
laneD() { cd ~/eovsa; $N eovsa_scale_const.py q2_2019/red ~/radio/red R 16 > $O/eovsa_R.txt 2>&1; log "D EOVSA Part R done"; }
log "T24 chain start"; laneA & laneB & laneC & laneD & wait; log "T24_CHAIN_DONE"
