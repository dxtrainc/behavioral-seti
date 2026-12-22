# pmode_shifts/ - D23: periodic structure in solar p-mode frequency shifts

As of 2026-12-22.

D23 found no periodic component in the Sun's p-mode frequency shifts beyond what surface activity predicts. In the registered candidate periods (197 to 336 and 394 to 440 days) the highest peak in 25.8 years of GOLF data had a family-wise p of 0.34 against a threshold of 0.01. Nothing exceeded its threshold at any other period scored, in GOLF, in VIRGO or in the difference between them.

The search would have found a strictly periodic component of 0.05 µHz amplitude lasting the whole record, about 9% of the change over a solar cycle.

## Question and design

The Sun's acoustic (p-mode) frequencies rise by about 0.5 µHz from activity minimum to maximum, in step with surface magnetism. If something modulated the magnetic layer just below the surface in a regular way that surface indices do not show, the frequencies would carry a periodic component those indices do not predict. D23 asks whether they do. The idea comes from a note on the solar magnetic field as a technosignature channel (2026-12-21), which singled out p-mode frequency shifts as the one magnetically sensitive observable with enough cadence, precision and data. The registration was sealed with checksums on 2026-12-22, before any periodogram of a real series existed.

- **Quantity scored:** the mean frequency shift of the low-degree modes in each 36-day segment, after removing what the 10.7 cm radio flux predicts.
- **Statistic:** the periodogram of that residual at periods from 80 days to 4 years, 446 frequencies.
- **Period families:** only two windows can yield a candidate, 197 to 336 days and 394 to 440 days. Every period where something natural or instrumental is known was set aside in advance as a lead: 80 to 197 days (rotation alias, Rieger-type periods, half year), 336 to 394 days (annual), 440 to 548 days (a reported 1.3-year period) and 548 days to 4 years (the published quasi-biennial signal).
- **Null:** each segment's shift is measured twice, from alternate radial orders. Half the difference of the two is measurement noise with no solar signal. Giving it a random sign per segment makes a null series; 200 standardise the statistic and 1,000 set family-wise 1% thresholds.
- **Gates:** the null had to be calibrated on 1,000 further realisations, the estimator had to return known displacements, the real residual's background had to match the null's, and a rehearsal with control series in place of the real ones had to report nothing.
- **What could count:** a candidate-family peak above threshold that appears in both halves of the modes, is absent from the radio flux and the sunspot number, appears in a second instrument (VIRGO) and is absent from the difference between the instruments.
- **Positive control:** none for a periodic signal. The solar-cycle shift itself is recovered (see below), and sensitivity rests on injected signals.

## Data and measurement

Both instruments are on the SOHO spacecraft and both recover the solar-cycle shift with the same precision. GOLF measures the Sun's velocity and is the primary instrument; VIRGO measures its brightness and serves as the second.

| Series | Data | Segments used | Correlation of shift with radio flux | Shift per 100 flux units (µHz) | Noise per segment (µHz) |
| --- | --- | --- | --- | --- | --- |
| GOLF (primary) | Mean velocity, 20 s, 1996-04-11 to 2022-02-28 | 257 of 262 | +0.83 | 0.335 | 0.084 |
| VIRGO green | Sun photometer, 60 s, same segments | 257 | +0.83 | 0.321 | 0.082 |

- **Shift of a segment:** each 36-day power spectrum is cross-correlated with the mission-mean spectrum over the mode windows of radial orders 17 to 25 (about 2.45 to 3.65 mHz). The displacement of the correlation peak is the shift.
- **Estimator check:** spectra moved by 0.05 to 0.4 µHz were recovered with a ratio of 0.99 to 1.00.
- **Activity model:** a constant, the radio flux and its square, a linear trend, and two steps for GOLF's changes of observing mode (1998-06-25 and 2002-11-18). The radio flux ranged from 67 to 225 units, so the fitted shift spans 0.53 µHz.
- **Longer segments:** with 144-day segments the correlation rises to +0.94; 36 days was registered to reach shorter periods.
- **The two instruments share their noise:** they see the same modes, excited by the same turbulence. The correlation of their noise series is +0.85. VIRGO therefore guards against instrumental artefacts, not against chance.
- **Other VIRGO channels:** the blue channel and the mean of the three channels were noisier (0.134 and 0.136 µHz) and lost segments, so green was registered. This choice was made before sealing on numbers that do not depend on time order.

## Results

No family exceeded its threshold in any of the three series, so there is no candidate and no lead. The gates on control series passed before the real series was scored, and the background check on the real series passed. The table gives the highest peak of each family (statistic, period) and its family-wise p-value; a value below 0.01 would have been above threshold.

| Period family | Can yield | GOLF | VIRGO | GOLF minus VIRGO |
| --- | --- | --- | --- | --- |
| 197–336 d and 394–440 d | Candidate (GOLF only) | 4.73 at 269.5 d, p 0.34 | 3.94 at 202.8 d, p 0.62 | 2.58 at 215.6 d, p 0.95 |
| 80–197 d | Lead | 4.14 at 106.9 d, p 0.92 | 4.20 at 81.5 d, p 0.90 | 7.15 at 143.5 d, p 0.11 |
| 336–394 d (annual) | Lead | 2.39 at 359.3 d, p 0.52 | 1.46 at 355.9 d, p 0.89 | 2.87 at 385.0 d, p 0.38 |
| 440–548 d (1.3 yr) | Lead | 2.56 at 539.0 d, p 0.49 | 1.69 at 539.0 d, p 0.81 | 1.45 at 531.4 d, p 0.87 |
| 548 d – 4 yr (quasi-biennial) | Lead | 4.97 at 1,019.7 d, p 0.13 | 3.70 at 1,347.4 d, p 0.43 | 1.95 at 739.8 d, p 0.92 |

- **Thresholds:** 8.48 for the GOLF candidate family; 6.9 to 10.2 for the others. The statistic is in units of its mean under the null.
- **Candidate family:** the highest GOLF peak, at 269.5 days, is a little over half the threshold. The candidate checks were not reached.
- **Null calibration:** 0.8% of 1,000 further null realisations exceeded the GOLF candidate threshold (1% intended).
- **Background:** the median of the statistic over the candidate family was 0.90 on the real series, against a limit of 1.14. The real residual has no continuum that the noise-only null lacks.
- **Quasi-biennial band:** the published two-year signal did not reach threshold here. The highest peaks are at about 2.8 and 3.6 years in GOLF, with p 0.13 for the family.
- **Instrumental differences:** GOLF minus VIRGO shows no line. Its highest peak, at 143.5 days, has p 0.11.

## Sensitivity

A periodic component of 0.05 µHz amplitude would have been found almost always, and one of 0.04 µHz most of the time. Sinusoids of random period inside the candidate windows and random phase were added to noise-only control series of both instruments, 300 draws per amplitude. This was measured before sealing.

| Amplitude (µHz) | Share of the 0.53 µHz solar-cycle range | Above threshold | Passes every check |
| --- | --- | --- | --- |
| 0.03 | 6% | 53% | 45% |
| 0.04 | 8% | 92% | 85% |
| 0.05 | 9% | 100% | 98% |
| 0.06 | 11% | 100% | 100% |

- **Meaning of "passes every check":** above threshold at the injected period, present in both halves of the modes, present in VIRGO, absent from the instrument difference. The check against the activity indices was not exercised.
- **Instrumental signals are rejected:** of sinusoids added to GOLF alone, 54 to 100% exceeded the threshold and none passed the checks.
- **Not covered:** a component present for only part of the record, or one whose period drifts, needs a larger amplitude. That was not measured.

## Limits

This is a null for one pattern, a strictly periodic component at periods of about 0.5 to 1.2 years, in one star. It is not a general exclusion of the idea in the note.

- **One reading of the note:** reversal timing, dipole tilt, hemispheric asymmetry and odd/even cycle coding were not tested. Nor was any non-periodic code.
- **Candidate windows are what was left over:** every period with a known natural or instrumental cause was set aside. A signal placed at such a period could only have been a lead, and none appeared there either.
- **A natural line would look the same:** a narrow natural periodicity inside the candidate windows could not have been told from an artificial one by this study.
- **The second instrument is not independent:** GOLF and VIRGO share 85% of their noise, so their agreement adds no protection against chance.
- **Noise-only null:** the null contains measurement noise and no solar variability. The background check shows this was adequate here.
- **Low-degree modes only:** degrees 0 to 3 sense the whole near-surface layer and carry no information on latitude.
- **Estimator:** cross-correlation is noisier than fitting each mode. A better estimator would reach smaller amplitudes and would be a new registration.
- **Periods longer than 4 years** were not scored; they cannot be separated from the activity model and the trend.
- **Prior art:** no literature search was made for this study.

## Departures from plan and records

Nothing in the sealed text, code or data was changed after sealing, and the driver verified every checksum before the gates and before the real run. The points below are recorded for completeness.

- **What was seen before sealing:** from the real series, only numbers that do not depend on the time order of the segments: correlations with the radio flux, scatters, noise levels and correlations between instruments. No residual was listed against date and no periodogram of a real series was computed. Thresholds, power and the rehearsal used control series only.
- **Changes between draft and seal:** the sunspot number was added to the activity-index check, VIRGO was made a built-in second instrument with two checks and two secondary passes, and the limit of the activity-index check was set to 9.0 after calibrating it on white noise. An error in the draft code, which read the radio flux where the sunspot number was meant, was corrected before sealing.
- **One day:** the study was drafted, sealed (11:54 EST) and run (12:06 EST) on 2026-12-22.
- **Published work on these data:** a quasi-biennial signal in GOLF frequency shifts is in the literature, so that band was registered as a lead.
- **GOLF mode dates:** the two dates in the activity model were confirmed against the GOLF operations pages and García et al. (2005) before sealing.

| Record | Location in this directory |
| --- | --- |
| Sealed text and checksum lists | `prereg/D23_PREREG.txt`, `prereg/*.sha256`, `prereg/SEALED_OK` |
| Result and gate report | `results/D23_RESULT.txt`, `results/GATES.txt`, `results/D23_RESULT.sha256` |
| Pre-seal measurements | `results/FEASIBILITY_1.txt`, `results/VIRGO_1.txt`, `results/LINEARITY_1.txt` |
| Pre-seal power and rehearsal | `results/POWER_1.txt`, `results/POWER_2.txt`, `results/POWER_RULE_1.txt`, `results/TEST_GATES.txt` |
| Code | `code/` |
| First draft | `prereg/D23_PREREG_DRAFT.txt` |

## Files

No data is included. GOLF and VIRGO come from the SOHO mission bundles (`soho.nascom.nasa.gov/data/EntireMissionBundles/`: `GOLF_26y_MEAN.fits`, `VIRGO-SPM-GREEN-L2-MISSIONLONG.fits`), the radio flux from Penticton and the sunspot number from the GFZ Kp/SN/F10.7 table; their checksums are in `prereg/d23_data.sha256`.

    code/d23_feas.py     shifts from GOLF in 36-, 72- and 144-day segments   -> results/FEASIBILITY_1.txt
    code/d23_virgo.py    the same measurement on VIRGO SPM                    -> results/VIRGO_1.txt
    code/d23_lin.py      estimator check with displaced spectra               -> results/LINEARITY_1.txt
    code/d23_lib.py      activity model, periodogram, families, null realisations
    code/d23_power.py    thresholds and injections, GOLF control series       -> results/POWER_1.txt, POWER_2.txt
    code/d23_power2.py   power of the complete candidate rule                 -> results/POWER_RULE_1.txt
    code/d23_run.py      driver: test | gates | real                          -> results/TEST_GATES.txt, GATES.txt, D23_RESULT.txt

The scripts assume the analysis server's layout (`~/d23`, with the FITS files in `~/virgo`). `d23_run.py real` refuses to run without the seal marker, verified checksums and passed gates.
