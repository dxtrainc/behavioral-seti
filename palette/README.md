# palette/ - group-beacon searches in stellar rotation (D18, D19, D20)

Three pre-registered searches for a local group of unrelated field stars marked through their
rotational modulation. D18 (Gaia DR4 rotation periods) and D19 (TESS periods, TARS, Boyle, Bouma &
Mann 2026) ask whether a group's periods are arranged (shared, on a comb, ordered, unusually
stable) more than position-free controls allow. D20 (Gaia DR4 epoch photometry) asks whether a
group's brightness variations are greyer than those of comparable stars. All three are null at
measured depths. The summaries are [WRITEUP.md](WRITEUP.md) (D18, D19) and
[WRITEUP_D20.md](WRITEUP_D20.md) (D20).

## Layout

    WRITEUP.md      results of D18 and D19, with limits and departures from plan
    WRITEUP_D20.md  results of D20, with its two leads, limits and departures from plan
    prereg/         sealed registrations, sealing records and sha256 files
    code/d18/       the D18 pipeline exactly as run, with its parameter files
    code/d19/       the D19 pipeline as run (generated from the D18 code by make_code.py)
    code/d20/       the D20 pipeline as run; dev/ = rehearsal and geometry generator; posthoc/ = see below
    results/d18/    passes A, B (registered primary), GS; B_S = secondary statistics; census report
    results/d19/    passes T (registered primary), T1; T_S = secondary statistics; FEASIBILITY.txt
    results/d20/    passes K (registered primary), KB; geom_K = group geometry of pass K;
                    FEASIBILITY.txt; D20_LEADS_DESC.txt (post hoc)

Each pass directory holds the preparation report, the gates, the result file and the measured
sensitivity. No catalogue data is included: D18 downloads Gaia DR4 through the archive's TAP
service (`d18_fetch.py`, `d18_fetch2.py`), D19 reads TARS table 2 from Zenodo record 19917941
(`fetch_ext.sh`), and D20 reads the Gaia DR4 epoch-photometry bulk files by HTTP range requests
(`d20_fetch_all.py`), keeping only the transits of the D18 sample stars.

## As-run copies

The files are byte-identical to the ones that were run, so their sha256 values match the sealed
lists in `prereg/`. They assume the analysis server's layout (`~/d18`, `~/d19`, `~/d20`, data
beside the code), and the registrations and sha256 lists name those paths. To rerun, recreate
that layout or edit the paths in a copy.

- `code/d19/d19_t1i_desc.py` is POST-HOC: a description of the D19 secondary lead, written after
  the result.
- `code/d20/posthoc/d20_desc.py` is POST-HOC: a description of the two D20 leads, written after
  the result. Its output is `results/d20/D20_LEADS_DESC.txt`.
- `code/d20/d20_feas.py`, `d20_feas2.py`, `d20_fetch.py`, `d20_plan.py`, `pq_probe.py` are the
  feasibility study that preceded the registration (one-star quantities only).
- The D20 sealed list also covers three files not included here: the group geometry
  (`geom/K/prep.npz`, 114 MB), the D18 pass-B preparation, and the archive's file-size listing
  (`ext/_data_file_sizes.txt`, 2.7 MB).
- `code/d18/d18_ads.py` (literature search) has not been run.

## Shelved follow-ups (D21, D22)

Two later studies were drafted and shelved before sealing because their measured power was too low;
neither scored real data. See [shelved/README.md](shelved/README.md).
