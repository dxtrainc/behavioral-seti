# meanfield/ - D24: a periodic line in the Sun's mean magnetic field

As of 2026-12-22.

D24 found no line in the Sun's daily mean magnetic field that keeps its period and phase over the 48.8-year Wilcox record, at any period from 2.1 to 120 days outside the rotation bands. The highest peak in the candidate family had a family-wise p of 0.88 against a threshold of 0.01. The search would have found a line of 2 to 6 microtesla amplitude, against natural swings of 35.

One family did exceed its threshold: periods of 2.0 to 2.1 days, at the sampling limit. That result is an error in the statistic at the end of the spectrum, found after the run, and the family is void. It does not affect the candidate family.

## Question and design

The Sun's mean magnetic field is the line-of-sight field averaged over the visible disc. It swings between about −100 and +100 microtesla as magnetic sectors rotate past, with a period near 27 days. These natural variations are quasi-periodic: patterns last months, at most a few years, and the rotation period itself wanders. D24 asks whether the record also holds a line with a clock steadier than the Sun's own, one that keeps its phase for the whole record at a period unrelated to rotation or the calendar. It is the second study drawn from a note on the solar magnetic field as a technosignature channel (2026-12-21); the first was D23 ([../pmode_shifts/README.md](../pmode_shifts/README.md)). The registration was sealed with checksums on 2026-12-22, before any spectrum of the real record existed.

- **Data:** the Wilcox Solar Observatory daily mean field, 1975-05-16 to 2024-03-19: 14,564 daily values over 17,841 days (81.6%), one per day near 20 h UT.
- **Earlier use:** the record was one of thirty channels in the programme's pair and triple sweeps, which tested relations between channels. Its own spectrum had not been searched for lines.
- **Statistic:** the power spectrum of the series (365-day running mean removed), each frequency divided by the local level, a running median over ±200 frequency steps. For noise this has mean 1 and an exponential distribution.
- **Period families:** the candidate family is every period from 2.1 to 120 days outside three kinds of window set aside as leads: rotation and its second and third harmonics (24–31, 12–15.5 and 8–10.3 days), whole numbers of cycles per year or per week, and the sampling limit (2.0–2.1 days).
- **Null:** the record is cut into blocks of 240 to 480 days and each block is given a random sign. Sector patterns, gaps and noise shorter than a block survive; a line that holds its phase across blocks is destroyed. 1,000 such surrogates set family-wise 1% thresholds.
- **Gates:** the null had to be calibrated on 1,000 further surrogates, the background of the real spectrum had to match the surrogates', and a rehearsal with a surrogate in place of the real record had to report nothing.
- **What could count:** a candidate-family peak above threshold that is present in both halves of the record and is not a product of the pattern of observed and missing days.
- **Second instrument:** none. A candidate would have been read first as instrumental, with a second record as the registered next step.

## Results

The candidate family is null and there is no candidate. The gates on surrogates passed before the real record was scored, and the background check on the real spectrum passed. The table gives the highest peak of each family and its family-wise p-value; a value below 0.01 is above threshold.

| Period family | Can yield | Highest peak | Threshold | Family-wise p |
| --- | --- | --- | --- | --- |
| 2.1–120 d outside the windows below | Candidate | 8.81 at 4.533 d | 14.79 | 0.88 |
| Rotation and its 2nd, 3rd harmonics | Lead | 18.07 at 26.869 d | 18.83 | 0.018 |
| Whole cycles per year or per week | Lead | 8.23 at 21.495 d | 12.00 | 0.30 |
| Sampling limit, 2.0–2.1 d | Lead | 604.5 at 2.0003 d | 112.8 | 0.001, void (see below) |

- **Candidate family:** 27,531 frequencies. The five highest peaks are 8.1 to 8.8, at 4.53, 6.88, 4.16, 21.05 and 23.25 days; the median of the surrogates' maxima is 9.9. Nothing stands out.
- **Null calibration:** 1.2% of 1,000 further surrogates exceeded the candidate threshold (1% intended).
- **Background:** 0.64% of candidate frequencies had a statistic above 5 in the real spectrum; the surrogates give 0.42 to 0.85%.
- **Rotation band:** the highest peak, at 26.87 days, came close to its threshold without reaching it. Scored alone, the two halves of the record peak at 26.91 and 27.18 days (described after the result). This is the Sun's rotation, with sector patterns that outlast a block of the surrogates; it is why the band was set aside.
- **Calendar periods:** nothing.

## The sampling-limit result is an error in the statistic

The one result above threshold, 604 at 2.0003 days, is produced by the way the local level is computed at the end of the spectrum. It is not a signal, and the family is void. This was established after the run and changes no registered number.

- **Cause:** the running median pads the end of the spectrum with its last value. That value, at exactly 0.5 cycles per day, happens to be very small (540 against a level of 1.9 million). Within 200 frequency steps of the end, periods of 2.0000 to 2.0113 days, the local level is therefore underestimated by up to 90 times and the statistic is inflated.
- **The raw power is ordinary:** at 2.0003 days it is about 9 times the true local level, in the units of the statistic. That is typical of the highest point among 1,700 frequencies.
- **No alternation in the data:** the component of the series that changes sign every day averages +0.00 ± 0.29 microtesla over the record, and is within about one standard error of zero in each of ten five-year spans.
- **A wrong statement in the sealed text:** before sealing, surrogate maxima piled up at 2.00 days and the window was set aside as a lead. The sealed text inferred from this that the real record has a day-to-day alternation. That inference was wrong; the pile-up was the same artefact.
- **The candidate family is unaffected:** its shortest period, 2.1 days, is 1,700 frequency steps from the end of the spectrum, well beyond the 200 steps the padding reaches. The low-frequency end is likewise more than 200 steps from the longest scored period.

## Sensitivity

A line of 2 microtesla would have been found at periods below 8 days, and one of 4 to 6 microtesla at longer periods. A sinusoid of fixed period and phase was added to surrogates on the observed days, 100 draws per amplitude; the table gives how often it was recovered. This was measured before sealing.

| Amplitude (µT) | Periods 2.1–8 d | Periods 10.3–24 d | Periods 31–120 d |
| --- | --- | --- | --- |
| 1.0 | 50% | 2% | 0% |
| 1.5 | 88% | 16% | 5% |
| 2.0 | 100% | 52% | 24% |
| 3.0 | 100% | 92% | 85% |
| 4.0 | 100% | 100% | 93% |
| 6.0 | 100% | 100% | 100% |

- **Scale:** the record's standard deviation is 35 microtesla, so the depths are 6 to 17% of the natural swings. In gauss they are 0.02 to 0.06.
- **The both-halves check costs nothing at these depths:** injected lines of 3, 4 and 6 microtesla passed it in every one of 30 draws each.
- **Not covered:** a line present for part of the record, or one whose period drifts, needs a larger amplitude. That was not measured.

## Limits

This is a null for one pattern, a line of fixed period and phase between 2.1 and 120 days, in one observatory's record of one star.

- **The rotation bands are excluded:** nothing at 24–31, 12–15.5 or 8–10.3 days could be a candidate, and that is where an imposed pattern would be hardest to tell from the Sun's own.
- **Fixed phase only:** a pattern that is not strictly periodic, or a periodic one that slips in phase within about a year, survives in the surrogates as well and so cannot stand out against them.
- **Surrogate assumptions:** the null assumes the natural field is statistically unchanged by a change of sign, and that nothing natural outside the rotation bands keeps its phase much longer than a year. The background check tests this only coarsely.
- **One observatory, no second instrument.**
- **One value per day:** periods shorter than 2.1 days were not scored, and a faster line would appear at a false, aliased period.
- **Slower than 120 days:** not scored. The 365-day running mean removes such variations.
- **Instrument history:** changes of sensitivity or zero level over 49 years are not modelled.
- **The sampling-limit family is void,** as described above.
- **Prior art:** no literature search was made for this study.

## Departures from plan and records

Nothing in the sealed text, code or data was changed after sealing, and the driver verified every checksum before the gates and before the real run. The points below are recorded for completeness.

- **Error in the statistic:** the edge padding of the running median, described above. It was present in the sealed code, went unrecognised before sealing, and makes the sampling-limit family void. The sealed text also carries the wrong inference about a day-to-day alternation.
- **What was seen before sealing:** from the real record, only its coverage and spread. Thresholds, power and the rehearsal used surrogates. Because a surrogate is the real record with signs changed, the pile-up of surrogate maxima at 2.00 days was indirect information about the real spectrum; it turned out to be the artefact.
- **Decisions put to the PI before sealing:** higher rotation harmonics stay in the candidate family (decided); block length of 240 to 480 days and sealing without a second instrument (put forward, not changed).
- **Description after the result:** `code/d24_posthoc.py` and its output were written on 2026-12-22, after the result. They change no threshold or p-value.
- **One day:** the study was drafted, sealed (13:18 EST) and run (13:27 EST) on 2026-12-22.

| Record | Location in this directory |
| --- | --- |
| Sealed text and checksum lists | `prereg/D24_PREREG.txt`, `prereg/*.sha256`, `prereg/SEALED_OK` |
| Result and gate report | `results/D24_RESULT.txt`, `results/GATES.txt`, `results/D24_RESULT.sha256` |
| Description of the leads and diagnosis of the error (post hoc) | `results/D24_POSTHOC.txt` |
| Pre-seal power and tests | `results/FEASIBILITY_1.txt`, `results/FEASIBILITY_2.txt`, `results/CHECKTEST_1.txt`, `results/TEST_GATES.txt` |
| Code | `code/` |
| First draft | `prereg/D24_PREREG_DRAFT.txt` |

## Files

No data is included. The record is `http://wso.stanford.edu/meanfld/MF_timeseries.txt` as fetched on 2026-12-22; its checksum is in `prereg/d24_data.sha256`.

    code/d24_lib.py        detrending, statistic, families, surrogates
    code/d24_feas.py       thresholds and injections on surrogates        -> results/FEASIBILITY_1.txt, FEASIBILITY_2.txt
    code/d24_diag.py       where the surrogate maxima fall (before sealing)
    code/d24_checktest.py  candidate checks exercised on surrogates       -> results/CHECKTEST_1.txt
    code/d24_run.py        driver: test | gates | real                    -> results/TEST_GATES.txt, GATES.txt, D24_RESULT.txt
    code/d24_posthoc.py    description of the leads, written after the result -> results/D24_POSTHOC.txt (section 3 added by hand)

The scripts assume the analysis server's layout (`~/d24`). `d24_run.py real` refuses to run without the seal marker, verified checksums and passed gates.
