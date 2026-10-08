# clockfold/ - searches folded on measured solar clocks

Code, pre-registrations and results for the clock-folding searches added to the paper after
2026-09-16: solar images, radio flux, line profiles and EOVSA radio data folded on the Sun's
measured rotation clocks and on the GOLF p-mode clock, with wrong-rate control clocks,
dry runs, injection sweeps and ten blind rounds. All results to date are null; each null comes
with a measured sensitivity.

## Layout

    prereg/      every pre-registration, its amendments (appended, dated) and sha256 files
    code/<area>/ the pipelines exactly as run, by working directory on the analysis server
    results/     sealed result files (top level) and the text output of every run, by area
    results/blind/roundN/  sealed analyst report + sha256, commitment hash, score

`<area>` is one of `sdo` (AIA / HMI images, Dopplergrams), `radio` (NoRP, RSTN, HARPS-N, GOLF and
p-mode tools), `virgo` (VIRGO colour, transfer function), `eovsa` (delays, wobble, total power; `kf/` key families; `d1/` the full-2019
runs), `newch` (Tests 2, 20-24: cross-hand ratios, WAVES, XRS, EUVS, limb), `blind` (blind
rounds, peak rules), `ratescan`, `sweeps` (sensitivity curves).

## As-run copies

These are the files that were run, kept byte-identical so that their sha256 values match the
ones recorded in the registrations. That has a cost: they assume the analysis server's layout
(`$HOME/sdo`, `$HOME/radio`, `$HOME/eovsa`, ... with the data beside them) and several import
each other through those paths, unlike the rest of this repository. To rerun one, recreate
that layout or edit the paths in a copy.

Five files differ from the run copies, edited only to remove credentials, private hosts and an
e-mail address:

- `code/eovsa/kf/kf_inject.sh`, `kf10_inject.sh`, `kf_registered.sh`, `kf_sweep.sh`: the GPU
  host is `$GPU_HOST` (key-based ssh assumed) instead of a password and a private address.
- `code/sdo/jsoc_export.py`: the JSOC export address is read from `$JSOC_EMAIL`.

## Audit trail

| Study | Registration (prereg/) | Pipeline (code/) | Result (results/) |
|---|---|---|---|
| Rotation clocks, AIA / HMI disc and cells; erratum reruns | `ERRATUM_CLOCKS_PREREG`, `MULTIPLICITY_PREREG` | `sdo/` | `sdo/`, `sweeps/` |
| AIA disc, flare-clipped rerun | `CLIPPED_AIA_PREREG` | `sdo/fold_disc16_clip.py` | `CLIPPED_AIA_RESULT.txt` |
| HMI Dopplergrams (Test 17) | `DOPPLER_PREREG` | `sdo/` | `sdo/`, `sweeps/dop_*` |
| p-modes in whole-Sun microwave flux | `K1_EOVSA_PREREG`, `K1_STRUCTURE_PREREG` | `radio/` | `radio/`, `fold_multi_pmode_fast_RESULT.txt` |
| NoRP circular polarization V/I | `NORP_VI_PREREG` | `radio/` | `radio/` |
| Variance (second-order) fold | `VARIANCE_FOLD_PREREG` | `sdo/`, `radio/` | `sdo/`, `radio/` |
| EOVSA delays, pilot and Q2 (Parts P, R) | `EOVSA_PILOT_PREREG`, `EOVSA_SCALEUP_PREREG` | `eovsa/eovsa_pilot.py`, `eovsa_scale*.py`, `partR_sweep.py` | `eovsa/`, `sweeps/eovsa_partR.txt` |
| EOVSA wobble matched filter, rate scan (Test 18) | `WOBBLE_SCAN_PREREG` | `eovsa/wobble*.py` | `eovsa/` |
| EOVSA total power, key families (Tests 10, 11) | `KEY_FAMILY_PREREG` | `eovsa/kf/` | `TEST10_RESULTS.txt`, `TEST11_RESULTS.txt`, `eovsa/kf/` |
| New channels and constant clocks (Tests 2, 4, 20-24); GOES-18 replication (D3); STEREO follow-up | `COMMON_20_24`, `TEST2/4/20..24_PREREG`, `D3_PREREG`, `FOLLOWUP_STEREO_*` | `newch/` | `newch/`, `sweeps/t*` |
| HARPS-N solar line profiles | `HARPSN_PREREG` | `radio/fold_radio.py`, `radio/fold_harps.py` | `harpsn/`, `sweeps/harps_ccf.txt` |
| Colour at the Wien peaks; helioseismic transfer function (VIRGO, GOLF) | `COLOUR_PREREG`, `TRANSFER_FN_PREREG` | `virgo/`, `sdo/fold_golf_vel.py` | `virgo/`, `sweeps/colour.txt`, `sweeps/golf_vel.txt` |
| Masked-candidate rule, peak-frequency rule, cell rule | `MASKED_CANDIDATE_PREREG` (Amendments 1-4) | `blind/peakrule.py`, `amend3_auto.py`, `amend34_auto.py`, `cell_*` | `blind/` |
| Sensitivity curves for every search | `SENS_CURVES_PREREG`, `SENS_CURVES_IMPL2/3` | `sweeps/`, `eovsa/partR_sweep.py` | `sweeps/SENS_CURVES_RESULT*.txt` |
| Blind rounds 1-10 | `BLIND_TEST_PREREG`, `BLIND_TEST2..10_PREREG` | `blind/make_blind*.py`, `blind_round*.sh`, `unblind.py` | `blind/roundN/` |
| Rotation-rate scan (D11) | `RATE_SCAN_PREREG` | `blind/rate_scan*.py`, `ratescan/` | `RATE_SCAN_RESULT.txt` |
| Full 2019 EOVSA record (D1) | `D1_PREREG` (Amendments 1-4, Note 1) | `eovsa/eovsa_scale_d1*.py`, `eovsa/d1/`, `eovsa/kf/kf_prep_d1.py`, `newch/prep_t2_2019.py` | `D1_RESULT.txt`, `eovsa/d1/` |

Files whose names contain `VOID`, `CRASH`, `KILLED`, `NOTCHBUG` or `WRONG` are runs that were
invalidated and are kept so the record is complete; the registration or result file says why.
Files and lines marked POST-HOC are diagnostics run after a registered result; they cannot
change it.

## Blind rounds

The principal investigator generated each round's data from real records with OS entropy,
sealed the truth with a passphrase (AES-256, PBKDF2) and published a commitment hash; the
analyst ran the frozen pipelines and sealed a report (sha256) before unblinding. The
encrypted truth files are not published; the truths are given in each `ROUNDN_SCORE.txt`.
Record over ten rounds: fail, pass, fail, fail, pass, pass, pass, pass, pass, pass.

## Not included

Data (all public; the registrations name each archive and product), intermediate arrays,
sealed truth files, and the working queue and notes.
