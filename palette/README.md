# palette/ - group-beacon search in stellar rotation periods (D18, D19)

Two pre-registered searches for a local group of unrelated field stars whose rotation periods
are arranged (shared, on a comb, ordered, unusually stable) more than position-free controls
allow: D18 on Gaia DR4 rotation periods, D19 on TESS periods (TARS, Boyle, Bouma & Mann 2026).
Both are null at measured depths. The summary is [WRITEUP.md](WRITEUP.md).

## Layout

    WRITEUP.md     results of both studies, with limits and departures from plan
    prereg/        sealed registrations, sealing records and sha256 files
    code/d18/      the D18 pipeline exactly as run, with its parameter files
    code/d19/      the D19 pipeline as run (generated from the D18 code by make_code.py)
    results/d18/   passes A, B (registered primary), GS; B_S = secondary statistics; census report
    results/d19/   passes T (registered primary), T1; T_S = secondary statistics; FEASIBILITY.txt

Each pass directory holds the preparation report, the gates, the result file and the measured
sensitivity. No catalogue data is included: D18 downloads Gaia DR4 through the archive's TAP
service (`d18_fetch.py`, `d18_fetch2.py`), D19 reads TARS table 2 from Zenodo record 19917941
(`fetch_ext.sh`).

## As-run copies

The files are byte-identical to the ones that were run, so their sha256 values match the sealed
lists in `prereg/`. They assume the analysis server's layout (`~/d18`, `~/d19`, data beside the
code), and the registrations and one sha256 list name those paths. To rerun, recreate that
layout or edit the paths in a copy.

- `code/d19/d19_t1i_desc.py` is POST-HOC: a description of the D19 secondary lead, written after
  the result.
- `code/d18/d18_ads.py` (literature search) has not been run.
