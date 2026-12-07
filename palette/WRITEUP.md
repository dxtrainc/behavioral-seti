# D18 and D19: group-beacon search in Gaia and TESS rotation periods

As of 2026-12-07.

Neither study found a local group of unrelated field stars whose rotation periods are arranged beyond what controls allow. D18 tested 210,737 Gaia DR4 periods and D19 tested 147,233 TESS periods; no group exceeded the 1% family-wise threshold in any pass. The searches would have found a shared period or unusual stability carried by roughly 12 to 24 members of a 16 to 64 star group; comb patterns are essentially untested.

## Question and design

The hypothesis is that an advanced civilisation could mark a local group of stars by setting their rotation periods, so that the group as a whole acts as a beacon. Both studies ask whether any compact group of unrelated field stars has periods that are shared, spaced on a comb, ordered along a line, or unusually stable, more than position-free controls allow. Both were pre-registered and sealed with checksums before any group statistic of the real periods was computed.

- **Quantity scored:** each star's rotation period relative to the median for stars of its colour and absolute magnitude (the class residual), so that the normal dependence of rotation on stellar type is removed.
- **Groups:** every star with its 16, 32 or 64 nearest neighbours in space, within 120 light-years, out to 1,305 light-years from the Sun.
- **Null:** the whole catalogue is relabelled with the values of control stars and rescored, 200 times to standardise each statistic and 1,000 more times to set thresholds.
- **Controls:** local-sky controls lie in the same part of the sky but at a different distance, so they share the instrument's systematics; scan-matched controls share only the star's class and ecliptic latitude. Only groups with local-sky controls can produce a candidate; the others produce leads.
- **Families:** period patterns (unison, period comb, frequency comb, ordered sequence, repeats) and stability, each tested at a family-wise 1% level with a balanced max-statistic threshold. Groups dominated by known clusters form a separate stratum tested for combs only.
- **Gates:** before the real catalogue is scored, further shuffled realisations must behave as the null predicts. Known clusters serve as a positive control, and patterns are injected into real groups to measure sensitivity.

## Data and samples

D18 uses Gaia DR4 rotation periods and D19 uses the TESS All-Sky Rotation Survey (Boyle, Bouma & Mann 2026, catalogue version 2). The two share Gaia astrometry, colours and cluster lists; only the periods are independent.

| Study and pass | Role | Stars | Periods (days) | Median period error |
| --- | --- | --- | --- | --- |
| D18 pass B | Registered primary: Gaia gold periods, all quality cuts | 210,737 | 1 to 45 | 3.2% |
| D18 pass A | Preliminary: gold periods before the slower quality cuts | 264,831 | 1 to 45 | |
| D18 pass GS | Leads only: gold plus silver periods | 598,999 | 1 to 45 | |
| D19 pass T | Registered primary: TESS, no contaminating neighbour, close pairs removed | 147,233 | 1 to 13 | 2.0% |
| D19 pass T1 | Leads only: one contaminating neighbour allowed | 186,573 | 1 to 13 | |

- **Gaia gold** is a reconstruction of the catalogue's best quality class (at least two sub-segments agreeing with the released period); 39% of the 2,683,401 downloaded stars with periods qualify.
- **TESS periods** stop at 13 days because a 27-day sector does not measure longer ones reliably, so most old Sun-like stars are absent from D19.
- **Agreement between instruments:** for stars in both catalogues, the Gaia gold period agrees with the TESS period within 10% for 39% of them (48% against clean multi-sector TESS periods). The D18 registration had assumed about 70%.

## Results

No group exceeded its family threshold in any of the five passes, and all gates passed before each real catalogue was scored. The table gives the family-wise p-value of the most extreme group in each family; a value below 0.01 would have been above threshold.

| Pass | Period patterns, local-sky controls | Period patterns, scan-matched | Stability, local-sky controls | Stability, scan-matched | Clusters (combs) |
| --- | --- | --- | --- | --- | --- |
| D18 B (primary) | 0.54 | 0.027 | 0.046 | 0.052 | 0.26 |
| D18 A | 0.067 | 0.21 | 0.078 | 0.13 | 0.92 |
| D18 GS | 0.12 | 0.36 | not scored | not scored | 0.78 |
| D19 T (primary) | 0.22 | 0.37 | 0.60 | 0.063 | 0.81 |
| D19 T1 | 0.16 | 0.092 | 0.022 | 0.027 | 0.61 |

- **Closest approach in D18:** a 16-star group with scan-matched controls, 690 light-years away at Galactic longitude 321.3°, latitude −70.6°, reached a unison score of z = 11.48 against a threshold of 12.22. Nine of its 16 stars lie within 0.037 dex of one another in class residual, but their actual periods run from 3.1 to 8.9 days across a wide range of colours, and the group has no cluster members. It is read as chance.
- **Stability in D19 pass T1:** both stability values are low (0.022 and 0.027) but above the 1% level, the pass could only give leads, and the primary pass gave 0.60 and 0.063 for the same family.
- **Uncalibrated statistics:** a few individual statistics failed their own null check and were excluded from yielding anything: one cluster-stratum comb statistic in each D19 pass, one period-comb statistic in D18 pass A, and stability in pass GS (silver periods carry no stability value).

## Sensitivity

Both studies would have found a shared period or unusual stability carried by 12 to 32 members of a group, and little else. The table gives the smallest number of group members that must carry an injected pattern for it to be recovered in the primary passes, for groups of 16 / 32 / 64 stars. A range covers the two control strata.

| Pattern | D18 pass B (Gaia) | D19 pass T (TESS) |
| --- | --- | --- |
| Unison (shared period for class) | 12 / 16 / 24 | 12–16 / 16 / 24 |
| Stability | 16 / 24 / 32 | 12 / 16–24 / 24 |
| Ordered sequence | not reached / 32 in one stratum, alternation only / not reached | not reached / 32 / 64 |
| Period comb | not reached / not reached / 64 in one stratum | not reached / 32 in one stratum / 64 |
| Frequency comb | not reached / not reached / 64 | not reached |

- **Meaning of a depth:** members are counted by their catalogue period. If only a fraction of written stars is measured correctly, the true number of written stars needed is larger by the inverse of that fraction. Given the 39% agreement between Gaia and TESS, the D18 depths are roughly twice as weak in true written stars as the table suggests.
- **Combs and ordered sequences:** these are recovered only when every member, or nearly every member, of a large group carries the pattern, because period errors of 2 to 3% and the natural scatter of rotation blur them. A non-detection in them is not a meaningful null.
- **Repeat and catalogue-wide comb statistics:** no depth was measured for these, so their non-detections carry no stated limit.

## Positive control

Known clusters, whose stars share an age and therefore a tight period-colour sequence, are recovered well in TESS and only partly in Gaia. The table counts 64-star patches centred on cluster members whose unison about the cluster's own sequence exceeds the scan-matched threshold.

| Cluster | D18 pass B (Gaia) | D19 pass T (TESS) |
| --- | --- | --- |
| Praesepe | 9 of 60 | 49 of 55 |
| Hyades | 0 of 8 | 13 of 26 |
| Pleiades | 0 of 3 | 2 of 25 |

The D18 positive control was therefore only partly met, which is a declared weakness of that study. The Pleiades are weak in both, probably because many stars of that young cluster have not yet settled onto a single sequence; this was not tested.

## Secondary statistics

Seven further statistics were run on each primary pass after the main families, as leads only: a period gradient along an axis or from centre to edge, alignment of such axes with the Galactic plane or centre, the shape of a group's period histogram, likeness of spatial neighbours, a stacked histogram over all groups, a stacked order statistic, and a radial pattern toward the Galactic centre. Each study produced one lead, and both read as differences between groups and their controls, not as properties of the groups.

- **D18 lead (scan-matched controls, family p 0.001):** six overlapping 64-star groups about 160 light-years away had period histograms unlike their controls, and the stacked histogram was also high. The background check for this statistic failed outright (2,987 groups beyond their null maximum against 107 expected). The excess tracks distance: 48% of such groups within 200 light-years are discrepant, against 5 to 8% beyond 400 light-years. Nearby stars are brighter than their scan-matched controls, and brighter stars have a different mix of detected periods.
- **D19 lead (local-sky controls, family p 0.002):** the stacked histogram of grouped stars differs from that of their controls, with no single group above threshold. The controls are on average 190 light-years farther and 0.37 magnitudes fainter than the group members. Members have slightly longer periods for their class (+0.010 ± 0.002 dex); the offset is about +0.02 dex where controls are much farther away and zero beyond 700 light-years, where controls sit at similar distances. This is what is expected if slow, low-amplitude rotators are harder to detect in fainter stars. The diagnosis was made after the result and is a description, not a test.
- **Other secondary statistics:** nothing above the lead threshold. The radial pattern toward the Galactic centre gave p 0.20 in D18 and p 0.32 in D19.

## Limits

These are nulls for two pattern types at stated depths, inside 1,305 light-years, and not a general exclusion of the hypothesis.

- **Patterns covered:** unison and stability only. Combs, ordered sequences, repeats and catalogue-wide combs are untested or nearly so.
- **Period measurement:** neither catalogue is ground truth. Gaia and TESS disagree for most common stars; TESS single-sector periods are 70 to 80% reliable below 10 days in the literature, and 27% of the D19 sample carries the catalogue's doubled-period flag.
- **Slow rotators:** periods above 13 days are covered only by D18, the study with the less reliable periods.
- **Group definition:** groups are compact (within 120 light-years) and concentrated inside about 700 light-years, where stars are dense enough. A sparse or much larger group would not be seen.
- **Candidates need local-sky controls:** only 12 to 18% of D18 groups had them. In D19 the rule was loosened to obtain enough controls, which is the source of the D19 secondary lead.
- **Gaia quality class:** the gold class is a reconstruction, and it does not reproduce the catalogue paper's counts (37.8% against 43.9%).
- **Shared inputs:** astrometry, colours and cluster lists are common to both studies, so an error in them would affect both.
- **Parallax errors in D19:** 42% of the sample uses a parallax error estimated from brightness; it affects only the geometry rules.
- **Prior art:** no full-text literature search has been made for earlier work on this idea.

## Departures from plan and records

Nothing in either sealed text, parameter file or scoring code was changed after the first real result. The departures below are all recorded in the sealing records.

- **Unsealed start (D18):** on 2026-12-06 the primary pass began before the seal existed, because a guard in the driver script did not stop on a failed checksum. It was cancelled after 51 seconds, during preparation that touches no periods; nothing was kept, the guard was fixed, and the incident is written into the sealing record.
- **Design changes before sealing (D18):** line-of-sight controls proved infeasible and were replaced by local-sky controls; thresholds were balanced across statistics so that unison would not dominate. Both were decided on shuffled values only.
- **Secondary statistics (D18):** the code was written after the primary result, as declared at sealing; it cannot change any primary threshold.
- **D19 control rule:** the local-sky rule was widened (12 to 15 degrees, looser colour and magnitude matching) before sealing, because the D18 values left no TESS group with enough controls.
- **Rehearsals:** each study's complete code was first run with every scored value replaced by a control star's.

| Record | Location in this directory |
| --- | --- |
| D18 sealed text and sealing record | `prereg/D18_PREREG.txt` |
| D18 results | `results/d18/{A,B,GS}/` |
| D18 secondary statistics | `results/d18/B_S/D18_RESULT_S.txt` |
| D19 sealed text | `prereg/D19_PREREG.txt` |
| D19 results | `results/d19/{T,T1}/` |
| D19 secondary statistics | `results/d19/T_S/D19_RESULT_S.txt` |
| Gaia, TESS, Kepler and K2 period comparison | `results/d19/FEASIBILITY.txt` |

D18 was sealed on 2026-12-06 and run the same day; D19 was sealed on 2026-12-06 and run that night, finishing on 2026-12-07.
