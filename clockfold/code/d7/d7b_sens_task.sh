#!/bin/bash
# D7b SENSITIVITY task (D7b_PREREG, sealed ad196a83; C7 notch in the scoring): line $SLURM_ARRAY_TASK_ID+1 of spec_$SEG.txt = "KEY CLOCK K AMP PHASE";
# re-prepare the segment with that injection in the RAW irradiance, score the injected key, write one JSON, delete the prep.
set -e
SEG=$1; I=$SLURM_ARRAY_TASK_ID; D=/home/dxtra/d7b/sens; read KEY CLK KH AMP PH <<< "$(sed -n "$((I + 1))p" $D/spec_$SEG.txt)"
if [ $SEG = A ]; then KF=/home/dxtra/d7/keys_A.npz; SG=/home/dxtra/d7/d7_segments.npz; else KF=/home/dxtra/d7/keys_B_a4.npz; SG=/home/dxtra/d7/d7_segments_a4.npz; fi
O=$D/tmp_${SEG}_$I; R=$D/${SEG}_$(printf %03d $I).json; [ -s $R ] && exit 0
cd /home/dxtra/slurm/d7; export OMP_NUM_THREADS=2; rm -rf $O
python3 -W ignore d7_prep.py $SEG $O --segments $SG --workers 20 --inject $KF,$KEY,$CLK,$KH,$AMP,$PH | grep -E "^DONE"
OMP_NUM_THREADS=16 python3 -W ignore d7_sens_score.py $O $KF $KEY $CLK $KH --c7 /home/dxtra/d7b/d7b_c7_lines.txt --c7seg $SEG | tail -1 | python3 -c "import json,sys; d=json.loads(sys.stdin.read()); d.update(segment=\"$SEG\", amp=$AMP, phase=$PH); print(json.dumps(d))" > $R.tmp && mv $R.tmp $R
rm -rf $O; cat $R
