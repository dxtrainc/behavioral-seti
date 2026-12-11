# D20: group-beacon search in the colour of stellar variability

As of 2026-12-08.

D20 found no local group of unrelated field stars whose brightness variations are greyer than those of comparable stars. In the registered primary pass (112,098 stars brighter than G = 15) the most extreme group had a family-wise p of 0.30 with local-sky controls and 0.56 with scan-matched controls, against a threshold of 0.01. The search would have found a group in which 12 of 16, 16 of 32 or 24 of 64 members vary with no colour change at all.

Two patterns outside the candidate family did exceed their thresholds and are recorded as leads: young stars of the Orion region vary greyer than field stars of the same type, and one patch of sky has stars whose colour changes more than their controls'. Both have ordinary readings.

Two follow-up studies, D21 and D22, were drafted afterwards and shelved before sealing because their measured power was too low. Neither scored real data, so the leads remain untested ([Follow-up studies](#follow-up-studies-shelved)).

## Question and design

Starspots make a star redder when it is fainter. A modulation imposed by other means, such as an occulting structure, need not: it could dim all colours alike. D20 asks whether any compact group of unrelated field stars varies more grey than comparable stars, beyond what position-free controls allow. It is a third reading of the group-beacon hypothesis tested in D18 and D19 ([WRITEUP.md](WRITEUP.md)), on a quantity those studies did not use. The registration was sealed with checksums on 2026-12-07, before any group statistic existed.

- **Quantity scored:** the chromatic index c, the slope of a star's colour (BP − RP) against its brightness (G) over all its Gaia transits. Spots give c > 0 (the median here is about 0.35 to 0.45); a grey modulation gives c = 0.
- **Comparison:** each star is ranked among stars of the same colour, apparent magnitude and variability amplitude. Ranks are used because the index has heavy tails and an uncertain scale.
- **Group statistic:** a weighted sum of the members' ranks, where a star's weight is the shift expected if it were grey, divided by its noise. Positive means greyer than comparable stars.
- **Groups, null, thresholds and gates:** as in D18. Every star with its 16, 32 or 64 nearest neighbours within 120 light-years; the catalogue relabelled with control stars' values 200 times to standardise and 1,000 times to set family-wise 1% thresholds; 50 further realisations to check the null before the real values are scored.
- **What could count:** only a group with local-sky controls, on the grey side, in the primary pass could become a candidate, and only if it passed three checks (not a cluster, present in both halves of its members, not resting on its two heaviest members). Scan-matched groups, cluster-dominated groups, the opposite (more chromatic) side and the second pass give leads only.
- **Positive control:** none. No known group of stars has grey variability, so sensitivity rests on injected patterns alone. This was declared at sealing.

## Data and samples

The data are the Gaia DR4 epoch photometry: for every transit of a star, its flux in G, BP and RP. All 33,470 bulk files were read in 4.6 hours with no failed file, keeping 31,054,919 transits of the 264,831 stars of the D18 samples. Sample, astrometry, periods and cluster lists are those of D18, unchanged.

| Pass | Role | Stars | Scored stars | Median noise of one star's index |
| --- | --- | --- | --- | --- |
| K | Registered primary: D18 gold-period stars brighter than G = 15, groups rebuilt on that sample | 112,098 | 109,219 | 0.19 |
| KB | Leads only: all D18 gold-period stars with the D18 groups | 210,737 | 205,868 | 0.38 |

- **Scored stars** have at least 30 clean transits and sit in a comparison cell of at least 150 stars. The median star in pass K has 89 clean transits.
- **Noise:** the typical index is about 0.35, so one star's value is known to roughly half its size in pass K and is mostly noise in the fainter stars of pass KB. That is why the primary pass stops at G = 15.
- **Groups in pass K:** 14,879 / 12,821 / 11,409 groups of 16 / 32 / 64 stars with local-sky controls, and about 43,000 of each size with scan-matched controls. Groups with local-sky controls exist only beyond about 400 light-years.

## Results

No grey group exceeded its threshold in either pass, so there is no candidate. The gates passed for both grey-side families in both passes before the real values were scored. The table gives the family-wise p-value of the most extreme group; a value below 0.01 is above threshold.

| Family | Can yield | Pass K (primary) | Pass KB |
| --- | --- | --- | --- |
| Grey, local-sky controls | Candidate (pass K only) | 0.30 | 0.99 |
| Grey, scan-matched controls | Lead | 0.56 | 0.11 |
| Grey, cluster-dominated groups | Lead | 0.009 | 0.002 |
| More chromatic, local-sky controls | Lead | 0.13 | 0.001, not calibrated |
| More chromatic, scan-matched controls | Lead | 0.002 | 0.086 |

- **Highest grey group with local-sky controls (pass K):** z = 4.19 against a threshold of 5.14, a 64-star group. Nothing approached the threshold.
- **Not calibrated:** in pass KB the more-chromatic family with local-sky controls failed its null check (4 of 50 shuffled realisations above threshold, 3 allowed), so its p-value carries no weight. In pass K one cluster statistic (64-star groups) failed its own check; the cluster lead in that pass comes from a 16-star group on a statistic that passed.
- **Background check:** with local-sky and scan-matched controls, the number of groups beyond their own null maximum was as expected (for example 22 against 15 expected, 46 against 43). In cluster-dominated groups it was 14 to 20 against 1 expected in pass K. The registered rule did not flag this because it applies only where at least 30 are expected.

## Leads

Two patterns exceeded a threshold outside the candidate family. Neither can be a candidate under the registration, and the descriptions below were made after the result; they are not tests.

### Young stars toward Orion vary greyer than field stars

Cluster-dominated groups about 1,220 to 1,260 light-years away at Galactic longitude 200° to 206°, latitude −12° to −18° are greyer than their controls: one 16-star group in pass K (z = 4.46, threshold 4.43) and four groups in pass KB (z up to 5.02, threshold 4.49).

- **Membership:** 15 to 26 of the 64 members of the pass-KB groups belong to one catalogued stellar group, Theia 13 (Kounkel et al. 2020), in the direction and at the distance of the Orion star-forming region. These stars are related and young, which is why such groups were set aside as leads.
- **The signal is well measured:** the heaviest members have indices of 0.20 to 0.29 with errors of 0.02 to 0.04, against 0.34 for comparable stars. They are less chromatic, not grey.
- **It is general to young groups:** over all 6,874 catalogued cluster members in pass KB the combined statistic is +9.0, where an unremarkable set of stars gives about 0 ± 1. Theia 55 gives +6.0 on its own, Theia 73 +3.5.
- **Reading:** the colour response of variability depends on age or activity level, which the comparison cells do not contain. This was a declared limit. It may be of astrophysical interest; it says nothing about the hypothesis.

### One patch of sky has stars more chromatic than their controls

Four overlapping groups with scan-matched controls, 820 to 870 light-years away at longitude 319° to 330°, latitude −64° to −67°, lie on the opposite side: z = −5.40 to −6.14 against thresholds of 5.28 and 5.42 (pass K, family p 0.002). They share 95 distinct stars, none in a catalogued cluster.

- **Size of the shift:** the members' median index is 0.54 against 0.35 for comparable stars, and 69% of them lie above their class median. The shift is spread over many noisy members and is present in both random halves of the two groups the report lists in full.
- **The members are measured differently:** they have a median of 150 transits against 111 for the whole sample, smaller brightness scatter (3.4 against 5.0 thousandths of a magnitude) and noisier indices (0.26 against 0.17).
- **Local-sky controls do not show it:** the 32 groups with local-sky controls centred within 150 light-years of the lead are unremarkable (median z −0.4 and +0.6). Stars within 6° of the same direction lean the same way at every distance, nearer and farther.
- **Reading:** an effect tied to sky position, most likely in how this region is measured, which controls matched only on ecliptic latitude do not absorb. The patch lies at ecliptic latitude −42° to −46°, where Gaia's scanning pattern gives the most transits. Absorbing such effects is the purpose of the local-sky stratum. This reading is not proven.
- **Coincidence noted:** the closest approach in D18 was also a scan-matched group in this part of the sky. Its centre is 162 light-years from this lead and the two share no members.

## Sensitivity

The primary pass would have found a group in which half to three quarters of the members are fully grey. The table gives the smallest number of members that must carry an injected pattern for it to be recovered, for groups of 16 / 32 / 64 stars.

| Pattern | Pass K, local-sky controls | Pass K, scan-matched | Pass KB, local-sky controls | Pass KB, scan-matched |
| --- | --- | --- | --- | --- |
| Grey (index lowered to zero for the star's type) | 12 / 16 / 24 | 12 / 24 / 24 | 16 / 24 / 32 | 16 / 24 / 48 |
| Half grey (index lowered by half) | 16 / 24 / 48 | not reached / 32 / 48 | not reached / 32 / 48 | not reached / not reached / 48 |

- **Meaning of a depth:** patterns were written into 20 real groups free of cluster members, five times each; a depth is the smallest count from which every larger count was recovered in all five draws.
- **Better than rehearsed:** the synthetic rehearsal had predicted 16 / 24 / 32 for grey groups with local-sky controls. The real indices of bright stars are less noisy than the rehearsal assumed.
- **Not covered:** a group in which only a few members are grey, or in which members are slightly less chromatic, would not be seen. The Orion lead shows the scale: its stars are lower by about a quarter of the typical index, and it surfaced only because they are bright, numerous and compared within the smaller cluster stratum.

## Limits

This is a null for one pattern, fully grey variability in most members of a compact group, inside 1,305 light-years. It is not a general exclusion of the hypothesis.

- **No positive control:** nothing natural tests the chain end to end, so the stated depths rest on injected patterns alone.
- **One reading of the hypothesis:** a written modulation need not be grey. A civilisation could equally imitate spots, and D20 would see nothing.
- **Noise:** one star's index is known to about half its size at best. Only groups in which many members are grey are detectable.
- **Bright stars only:** stars fainter than G = 15 carry no weight in the primary pass, and candidates could arise only beyond about 400 light-years, where local-sky controls exist.
- **Age is not controlled:** the Orion lead shows that the index depends on age or activity. A group of unusually young or old field stars could shift in either direction for ordinary reasons.
- **Sky-dependent effects:** the chromatic lead shows that scan-matched controls do not absorb everything tied to sky position. Only the local-sky stratum is protected.
- **Ordinary causes of grey variation:** unresolved eclipsing or ellipsoidal binaries, contaminating neighbours and scan-angle effects would all have had to be excluded for any candidate.
- **Scale of the index:** the red-band response is lower than spot models predict and the catalogue's colour errors are too small by a factor of 2.0 to 2.4. Ranks remove the scale, but the physical meaning of a given index value is uncertain.
- **Time span:** the index mixes rotation with slower changes such as activity cycles over 5.5 years.
- **Shared inputs:** the sample, astrometry and cluster lists are those of D18 and D19.
- **Prior art:** no full-text literature search has been made for earlier work on this idea.

## Follow-up studies (shelved)

Added 2026-12-10. Two studies were drafted after this result, and both were shelved before sealing because their power, measured in advance, was too low to test anything. Neither was sealed and neither scored real data: no target star's value was read in D21 and no real group was scored in D22. They add no result, and nothing above changes.

| Study | Question | Power measured before sealing | Shelved |
| --- | --- | --- | --- |
| D21 part A | Do the stars of the two leads also stand out in TESS amplitudes relative to Gaia scatter? | 5.4% for the chromatic patch and 1.4% for the Orion lead, at the shift each lead predicts | 2026-12-09 |
| D21 part B | Do weak excesses in D18, D19 and D20 coincide in space? | Recovered from 12 / 12 / 12 / 16 members for the four combinations of studies, no better than D18 alone (12 of 16) | 2026-12-09 |
| D22 | Do members of a compact group brighten and fade in step when Gaia measured them within 0.1 or 0.5 days of each other? | Not recovered even with all 16 of 16 members carrying a signal as large as each star's own scatter (median z 7.8, threshold 8.15) | 2026-12-10 |

- **D21 part A:** only 15 of the 95 stars of the chromatic patch and 48 of the 106 stars of the Orion lead have a usable TESS amplitude. The shift needed for an even chance of detection is about 0.37 and 0.20 in log amplitude ratio, against 0.121 and 0.022 predicted. Neither lead can be tested this way.
- **D21 part B:** the combined-map depths come from a stand-in background (a shuffled map of each study), since the real maps were never paired.
- **D22, why the power is low:** the largest values under the null are heavy-tailed (a typical catalogue maximum is about z = 5, the 1% thresholds are 7.2 to 9.1), and one group has too few coincident transits.
- **D22, an instrument effect found on the way:** unrelated stars vary in step in the Gaia epoch photometry, with a correlation of +0.03 to +0.07 out to 10 degrees on the sky and about 20 days, and none beyond 30 degrees. Removing a common mode left about 0.010 to 0.014 at best, against a limit of 0.005 set in the draft. Control stars drawn from a wide cone understate this for sets as compact as real groups, so the planned null also failed its check at all eight settings tried: for depth-scrambled sets the mean z was up to +1.86 against a limit of 0.1, or too many sets lay above z = 3.
- **D22, a flaw in the draft:** leaving a star's neighbours in space out of its reference stars would have treated real groups and control stars differently and biased real groups upward. The pre-seal runs used references at any distance; the draft is kept as written.
- **Records:** both drafts, the shelving notes, the code and the power and pre-seal outputs are in [shelved/](shelved/README.md).

## Departures from plan and records

Nothing in the sealed text, parameter files, geometry or code was changed after sealing, and the driver verified every checksum before each pass. The points below are recorded for completeness.

- **Download and sealing:** the download began at 19:12 on 2026-12-07 and the seal was made at 19:27, as the registration states. The table of one-star values was built only after the download finished at 23:50.
- **Design changes before sealing:** the first design used all gold-period stars with the D18 groups. A synthetic rehearsal showed that about half the members were then too faint to carry weight, so the primary pass was limited to G < 15 with groups rebuilt. The first design was kept as pass KB.
- **Background check on clusters:** the registered rule flags a statistic only where at least 30 groups are expected beyond their null maximum, so the excess in cluster-dominated groups was not flagged and its groups were examined. They are leads in any case.
- **Checks printed for opposite-side groups:** the report applies the three candidate checks with the grey-side sign to every listed group, so it prints "FAILS" for the more-chromatic groups. Those lines carry no meaning for that side.
- **Description after the result:** `code/d20/posthoc/d20_desc.py` and its output were written on 2026-12-08, after the result. They change no threshold or p-value.

| Record | Location in this directory |
| --- | --- |
| Sealed text and checksum lists | `prereg/D20_PREREG.txt`, `prereg/D20_PREREG.sha256`, `prereg/d20_code.sha256`, `prereg/d20_star_table.sha256` |
| Pass K results (registered primary) | `results/d20/K/` |
| Pass KB results (leads only) | `results/d20/KB/` |
| Geometry of pass K | `results/d20/geom_K/PREP_REPORT.txt` |
| Description of the leads (post hoc) | `results/d20/D20_LEADS_DESC.txt` |
| Feasibility study | `results/d20/FEASIBILITY.txt` |

D20 was sealed on 2026-12-07 at 19:27 EST and run from 23:50 to 00:00 that night.
