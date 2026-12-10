# palette/shelved/ - two follow-up studies drafted and shelved before sealing (D21, D22)

As of 2026-12-10.

Both studies were drafted after the D18 to D20 nulls, and both were shelved because their power, measured before sealing, was too low to test anything. Neither was sealed and neither scored real data: no target star's value was read in D21 and no real group was scored in D22. They are kept as a record of what was tried and why it stopped.

## D21 - two follow-ups of the D20 result (shelved 2026-12-09)

**Part A** asked whether the two D20 leads (target B, 95 stars; target C, 106 stars) also stand out in TESS amplitudes relative to Gaia scatter. **Part B** asked whether weak excesses in D18, D19 and D20 coincide in space.

| Check | Result |
| --- | --- |
| Part A power at the shift the D20 lead predicts | 5.4% (target B), 1.4% (target C) |
| Part A shift needed for 50% detection | about 0.37 (B) and 0.20 (C) in ln amplitude ratio; predicted 0.121 and 0.022 |
| Part A donor null | anti-conservative (1.7 to 2.2% below 0.005); replaced by a p-value calibrated on 4,000 matched mock sets |
| Part B rehearsal, 50 dry runs | 0 of 200 p-values below 0.0025 |
| Part B injection depth, stand-in background | 12 / 12 / 12 / 16 members, no better than D18 alone (12 at k = 16) |

- **Why shelved:** only 15 of 95 and 48 of 106 target stars have a usable TESS amplitude, so neither lead can be tested; combining the three studies adds no depth.
- **Files:** `d21/D21_PREREG_DRAFT.txt` (the draft with the measured numbers), `d21/SHELVED.txt`, `d21/TARGETS.txt` (the frozen target lists), `d21/results/`, `d21/code/`.

## D22 - do neighbouring stars brighten and fade in step? (shelved 2026-12-10)

D22 would have used the times of the Gaia DR4 epoch photometry: when two members of a compact group were measured within 0.1 or 0.5 days of each other, were both brighter or both fainter than usual more often than for control stars? The sample is D20 pass K (112,098 stars, 12.9 million G transits).

| Pre-seal check | Limit set in the draft | Result |
| --- | --- | --- |
| 8.1 correlation between unrelated stars after common-mode removal | within ±0.005 | +0.03 to +0.07 before removal; about 0.010 to 0.014 at the best setting. Not met |
| 8.2 depth-scrambled sets against the control-star null | mean z within ±0.1 | +0.55 to +1.86 without removal; +0.12 to +0.57 at the widest removal. Failed at all eight settings |
| 8.3 power at k = 16, signal as large as each star's own scatter | found with 12 of 16 members or fewer | not found with 16 of 16 (median z 7.8, threshold 8.15). Shelve rule triggered |

- **Why shelved:** the power check. The largest null values are heavy-tailed (typical catalogue maximum about z = 5, 1% threshold 7.2 to 9.1), and one group has too few coincident transits.
- **The instrument correlation:** unrelated stars vary in step in the epoch photometry out to 10 degrees on the sky and for up to about 20 days; beyond 30 degrees it is gone. Control stars drawn from a cone of 8 to 10 degrees understate it for sets as compact as real groups.
- **A flaw in the draft (section 4.2):** excluding a star's neighbours in space from its reference stars treats real groups and control stars differently and would have biased real groups upward. The pre-seal runs use references at any distance; the draft text is left as written.
- **Exploratory, not in the draft:** a null that keeps the footprint on the sky (each member replaced by a star within 1.5 or 0.75 degrees at a different depth) is centred (mean z -0.03 to +0.07). It does not change the power.
- **A limit that would have applied anyway:** members of a group are up to 240 light-years apart, so only signals timed to arrive here in step could have been seen.
- **Files:** `d22/PRESEAL_SUMMARY.txt` (start here), `d22/D22_PREREG_DRAFT.txt`, `d22/SHELVED.txt`, `d22/results/`, `d22/code/`.

## Reading the result files

- `d22/results/run_cm__*` use common-mode removal over 10 degrees and 2 days; `run_raw__*` use none; `var_<R>_<tau>__*` are the other settings (radius in degrees, time in days).
- `PRESEAL_8_1_FLOOR.txt` used reference stars more than 300 light-years from the star (the draft's rule); `PRESEAL_8_1_FLOOR_ALLREFS.txt` used references at any distance.
- `d22/results/DIAG.txt` is the log of the floor diagnostic; its last table (all magnitudes) was not written because the script stopped on an empty bin.

No catalogue data is included. The scripts assume the analysis server's layout (`~/d21`, `~/d22`, with the D18 to D20 code and data beside them); `d22_run.py real` refuses to run without seal and gate markers, which were never created.
