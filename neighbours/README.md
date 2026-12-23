# neighbours/ - D26: activity variations in step among neighbouring stars

As of 2026-12-22.

D26 found no sign that stars which are neighbours in space vary in activity in step with each other. Among 457 pairs of stars within 5 parsecs of one another, the shared variation was no larger than for stars paired at random, whether the pair is compared as observed from Earth (p 0.64) or with the light-travel difference removed (p 0.79). The threshold was 0.005 for each.

The search would have found a shared component of 20% of each star's variance as observed, or 30% at emission. It covers 13 years of one telescope's record, about one activity cycle, and says nothing about cycle periods or magnetic reversals.

## Question and design

A note on the solar magnetic field as a technosignature channel (2026-12-21) raised the possibility of magnetic behaviour coordinated among neighbouring stars. D26 asks the simplest version: do stars close together in space share part of their year-to-year activity variations, beyond what stars anywhere share? It is the fourth and last study drawn from the note (D23: [../pmode_shifts/README.md](../pmode_shifts/README.md); D24: [../meanfield/README.md](../meanfield/README.md); the third, on cycle-scale coding, got a power calculation only and was shelved). The registration was sealed with checksums on 2026-12-22, before the statistic of the real arrangement was computed.

- **Data:** the calcium H and K activity index (S-index) from the public Keck/HIRES release of Butler et al. 2017 with later updates: 1,700 stars, 69,476 usable values, 1996 to 2017. Only values after the detector change of August 2004 were used (53,999 values, 13.4 years).
- **Positions:** parallaxes and colours from the Hipparcos catalogue, matched by HD or HIP number.
- **Sample:** 451 stars with a parallax good to 5 sigma and at least 8 yearly values. Their median distance is 23 parsecs.
- **Series:** for each star, the median of ln S in each year. The star's mean is removed, then the median over all stars of similar colour in each year, which carries the instrument's drift.
- **Statistic:** the correlation of the two series of a pair over their common years (at least 6), summed over all neighbour pairs. Neighbours are stars between 0.1 and 5 parsecs apart: 478 pairs, of which 457 have the common years.
- **Two families:** in step as observed from Earth, and in step at emission, where one series is first shifted by the difference of the two distances in light-years (whole years, at most 7; 299 pairs).
- **Null:** the series are reassigned among stars at random within nine classes of distance and colour, positions kept. 2,000 such arrangements set a 0.5% threshold for each family, 1% for the two together.
- **Gates:** the null had to be calibrated on 2,000 further arrangements, and a rehearsal with a shuffled arrangement in place of the real one had to report nothing.
- **What could count:** a family above threshold, with the sky control below its own threshold, and the result still standing after the five stars contributing most are removed.
- **Sky control:** 458 pairs within 10 degrees on the sky but more than 20 parsecs apart. Such stars are observed on the same nights, so a signal there would be observational.

## Results

Neither family came near its threshold, so there is no candidate. The gates passed before the real arrangement was scored. The statistic is in units of roughly one standard deviation of the shuffled arrangements.

| Family | Pairs | Statistic | Threshold | p within family |
| --- | --- | --- | --- | --- |
| In step as observed | 457 | −0.11 | 3.34 | 0.64 |
| In step at emission | 299 | −0.97 | 2.75 | 0.79 |
| Sky control (close on the sky, far apart in space) | 458 | 2.00 | 2.91 | below threshold |

- **Null calibration:** 0.45% and 0.75% of 2,000 further arrangements exceeded the two thresholds (0.5% intended each).
- **Rehearsal:** a shuffled arrangement run through the complete driver reported no candidate.
- **Sky control:** it was the highest of the three values and still below its threshold. Its p-value was not computed by the driver. Stars observed on the same nights sharing a little variation is the direction an observing effect would push; it is not a result.
- **Candidate checks:** not reached, since no family was above threshold.

## Sensitivity

A shared component of 20% of each star's variance would have been found almost always in the as-observed family, and one of 30% always in either. A field shared among neighbours (Gaussian in space with a scale of 2.5 parsecs, smooth in time) replaced a fraction of each star's variance in shuffled arrangements, 60 draws per fraction. The table gives how often the matching family exceeded its threshold. This was measured before sealing.

| Shared fraction of variance | In step as observed | In step at emission |
| --- | --- | --- |
| 5% | 6% | 5% |
| 10% | 40% | 10% |
| 20% | 98% | 78% |
| 30% | 100% | 100% |
| 50% | 100% | 100% |

- **The families are distinct:** a signal in step at emission almost never raised the as-observed family (0 to 6%), and a signal in step as observed raised the at-emission family only when large (25% at a 30% share).
- **Not covered:** the candidate checks were not included in this power measurement, and only one shape of shared field was tried.

## Limits

This is a null for one pattern, shared year-to-year activity variation among stars within 5 parsecs, in one telescope's 13-year record.

- **About one cycle:** 13 years is roughly one activity cycle. Cycle periods, cycle phases and magnetic reversals were not measured, and no magnetic maps were used.
- **Sample:** 258 stars form the 457 pairs. All were chosen for planet searches, which favours quiet stars.
- **One radius:** only 5 parsecs was registered. A pattern shared over a much larger region is partly removed with the yearly median over all stars.
- **A signal common to all stars is invisible:** it is removed together with the instrument's drift.
- **Distances:** Hipparcos distances carry errors of 1 to 3 parsecs beyond 40 parsecs, which dilutes such pairs.
- **At-emission family:** lags are whole years and at most 7, so most pairs far apart along the line of sight drop out.
- **Earlier data unused:** 1996 to 2004 was dropped because the detector change puts a step in every series.
- **No second instrument:** the Mount Wilson archive (1966 to 1995) was not reachable on the day and was not used. It would have been the registered next step after a candidate.
- **Prior art:** no literature search was made for this study.

## Departures from plan and records

Nothing in the sealed text, code or data was changed after sealing. The driver verified every checksum before the gates and before the real run, and the checksums were verified again afterwards.

- **What was seen before sealing:** counts and coverage of each star's series, and the numbers of pairs from positions. Every correlation, threshold and power figure before sealing was computed on shuffled arrangements. The statistic of the real arrangement was first computed in the sealed run.
- **Decisions put to the PI before sealing:** the 5-parsec radius and the cut at the 2004 detector change (both kept).
- **Pair counts:** the sealed text gives both 478 pairs inside 5 parsecs and the 457 of them that enter the statistic.
- **Shuffled arrangements are not centred on zero:** their mean for the as-observed family is 0.28, so a small positive correlation among all stars remains after cleaning. The thresholds come from the same arrangements and account for it.
- **One day:** the study was drafted, sealed (17:06 EST) and run (17:23 EST) on 2026-12-22.

| Record | Location in this directory |
| --- | --- |
| Sealed text and checksum lists | `prereg/D26_PREREG.txt`, `prereg/*.sha256`, `prereg/SEALED_OK` |
| Result and gate report | `results/D26_RESULT.txt`, `results/GATES.txt`, `results/D26_RESULT.sha256` |
| Pre-seal counts, power and tests | `results/FEASIBILITY_1.txt`, `results/GEOMETRY_1.txt`, `results/POWER_1.txt`, `results/CHECKTEST_1.txt`, `results/TEST_GATES.txt` |
| Code | `code/` |
| First draft | `prereg/D26_PREREG_DRAFT.txt` |

## Files

No data is included. The activity series are `keck_vels.tar` from the HIRES/Keck data page of the Earthbound Planet Search site (`ebps.carnegiescience.edu/data/hireskeck-data`) as fetched on 2026-12-22; positions come from the table `public.hipparcos` of the ESA Gaia archive. Checksums of both, and of every star file, are in `prereg/d26_data.sha256`.

    code/d26_feas.py       counts and coverage, one star at a time            -> results/FEASIBILITY_1.txt
    code/d26_pos.py        positions and parallaxes by HD or HIP number
    code/d26_lib.py        yearly series, cleaning, pair values, neighbour statistic, stratified shuffles
    code/d26_geom.py       pair counts from positions and coverage            -> results/GEOMETRY_1.txt
    code/d26_power.py      thresholds and injections on shuffled arrangements -> results/POWER_1.txt
    code/d26_checktest.py  candidate checks exercised with lowered thresholds -> results/CHECKTEST_1.txt
    code/d26_run.py        driver: test | gates | real                        -> results/TEST_GATES.txt, GATES.txt, D26_RESULT.txt

The scripts assume the analysis server's layout (`~/d26`). `d26_run.py real` refuses to run without the seal marker, verified checksums and passed gates.
