# roman/ - first look at Roman bulge commissioning data: photometric precision

As of 2026-12-08.

Roman's wide-filter bulge images reach about 0.4 to 0.6% photometric scatter per 66-second exposure for bright isolated stars and about 1% at AB magnitude 21 to 21.5, close to the noise the images themselves predict. The archive's calibrated images do not reach this: they are three to five times noisier, because the pipeline flags false cosmic-ray jumps on most bright star pixels. The trigger for those flags is small pointing drift during each exposure. Reprocessing the raw images with jump detection switched off removes the problem.

This is a first look at commissioning data, on one field and two detectors. It is not a search and involves no group statistic.

## Data

The Roman archive at MAST opened for anonymous download on 2026-12-08, the day after the first-images release. It listed about 659,000 public observations taken from 12 September to 2 December 2026, all commissioning and calibration; the surveys proper had not started appearing.

- **Bulge time series:** the commissioning programme cycled six bulge fields in the wide F146 filter, with 66-second exposures 1.4 minutes apart. The archive listed 270 such exposures on 15, 29 and 30 September.
- **Field used:** one field near RA 268.0°, Dec −29.4°. The archive listed 37 of its roughly 45 exposures.
- **Downloaded:** 99 calibrated (level 2) images for detectors 1, 8 and 14 (21 GB), and later the 59 raw (level 1) images of the sharp exposures on detectors 1 and 8 (12 GB).
- **Sharp exposures:** 30 on detector 1 and 29 on detector 8, all from 29 and 30 September, in blocks of about 3.2 and 1.4 hours. The exposures of 15 September are trailed into streaks; their headers record that the telescope was not guiding.
- **Dither pattern:** on 29 September successive exposures are offset by about half a pixel; on 30 September three pairs of exposures share the same pointing to within 0.06 pixels. Those pairs give the repeatability at fixed pointing.

## Precision

Reprocessed images give scatter within 10 to 30% of the expected noise for faint stars and about twice the expected noise for the brightest. The table gives the robust scatter of single-exposure fluxes for isolated, unsaturated stars (about 3,000 per detector) in a 0.22-arcsecond aperture; ranges cover detectors 1 and 8.

| Brightness (AB mag) | Archive images | Reprocessed | Expected from the image noise | Reprocessed, identical pointing |
| --- | --- | --- | --- | --- |
| 18.0–18.5 | 1.2–1.3% | 0.41–0.44% | 0.19–0.20% | 0.24–0.26% |
| 19.0–19.5 | 1.2–1.3% | 0.50–0.58% | 0.32% | 0.37–0.38% |
| 20.0–20.5 | 1.3–1.5% | 0.70–0.78% | 0.53–0.54% | 0.56–0.58% |
| 21.0–21.5 | 1.7–2.0% | 0.98–1.17% | 0.88–0.91% | 0.86–0.92% |
| 22.0–22.5 | 2.1–2.4% | 1.4–1.6% | 1.2–1.3% | 1.2–1.4% |

- **Method:** stars are found on one sharp exposure and kept if neighbours within 9 pixels add less than 3% of their flux. Fluxes are aperture sums at each star's measured position. The background under a star is taken as fixed, with only a global level changing between exposures; each exposure is scaled by the median of the bright stars.
- **Residual for bright stars:** about 0.35% remains across half-pixel dithers and disappears at identical pointing. A bright star reads a few tenths of a percent high when centred on a pixel and low near a pixel corner, because the star images are only about one pixel wide.
- **Averaging:** five-exposure means of bright stars scatter about as uncorrelated noise predicts. Longer averages could not be tested.
- **Bright limit:** scatter rises for stars brighter than about AB 17.5 to 18, consistent with saturation.
- **First pass, for the record:** with a 0.33-arcsecond aperture and a background re-estimated in every exposure, the archive images gave 1.2 to 1.4% at AB 18 to 19.5 and 4 to 5% at AB 21 to 21.5.

## Why the archive images are noisy

The archive's calibrated images carry a cosmic-ray "jump" flag on 72 to 96% of bright star pixels, and the flagged pixels are the noisy ones. Roman's detectors are read several times during an exposure, so each pixel gives a ramp of accumulating charge; when the pipeline sees a step in a ramp it assumes a cosmic ray and fits the pieces separately, which costs precision.

- **Not crowding or method:** two exposures at identical pointing disagree by 2.5 to 4 times the expected noise in the archive images, even for raw aperture sums with no background subtracted.
- **Dose and response:** at AB 20 to 20.5, stars with no flagged pixel in their central 3 × 3 pixels scatter at 1.3 to 1.6 times the expected noise, stars with one to six flagged pixels at 2.0 times, and stars with seven or more at 2.7 times.
- **The remedy works:** rerunning the Roman calibration pipeline on the raw images with jump detection in the ramp fit switched off leaves no flags on star cores and gives the reprocessed column of the table above. Pixels that carry no flag in the archive image have exactly the same values in the reprocessed one.
- **Cost of the remedy:** real cosmic rays are no longer removed. Their effect on the star sample was not measured; the scatter statistic used here is robust to rare outliers.

## What triggers the flags

Small pointing drift during the exposure triggers the flags; no commanded event is involved. Because a star image is about one pixel wide, a shift of a few hundredths of a pixel changes how fast an individual pixel collects light, and its ramp bends.

- **Stars move inside each exposure:** star positions measured from the raw read-by-read data drift by 0.011 to 0.087 pixels (rms) within a 66-second exposure, and by up to 0.23 pixels in the first read interval.
- **The motion is common to the telescope:** detectors 1 and 8 show the same track in the same exposure, for example (+0.227, +0.054) and (+0.230, +0.075) pixels.
- **More drift, more flags:** the fraction of flagged star-core pixels runs from 7% to 78% between exposures and follows the measured drift with a rank correlation of 0.94 on detector 8 and 0.95 on detector 1.
- **The flags land where the motion is:** the read at which jumps are flagged differs from exposure to exposure and matches the interval with the largest shift.
- **Steep parts of the image are hit hardest:** at 200 to 400 counts per second, a pixel on the steep side of a star is flagged 64 to 70% of the time, against 41 to 42% for the peak pixel of a centred star.
- **The threshold contributes:** even the steadiest exposures have 7 to 14% of core pixels flagged, and peak pixels are flagged more often as they get brighter.
- **Header jitter values:** the jitter numbers recorded in each file show no correlation with the flags or the measured drift, and are mostly zero on detector 1. What they measure was not established.

The largest shifts are usually in the first interval, which would fit pointing still settling after each dither step. That was not checked against the commanding.

## PSF fitting

A simple PSF fit did not improve on the small aperture. One empirical PSF per detector was built at four times the pixel sampling from the bright stars, and each star's flux and position were fitted in a 7 × 7 pixel box.

- **Result on reprocessed images:** 1.1 to 1.3% scatter for stars brighter than AB 19.5 across dithers, against 0.4 to 0.6% for the aperture. At identical pointing the two agree (0.30 to 0.36% against 0.24 to 0.26% at AB 18 to 18.5).
- **Why:** a single PSF per detector fits these very sharp images poorly, so the fitted flux depends on where the star falls on the pixel grid.
- **Little to gain for isolated stars:** the fit's theoretical noise equals that of the 0.22-arcsecond aperture. Its value would be for blended stars, which were not tested.
- **Difference imaging** was not attempted. With images one pixel wide and half-pixel dithers it needs the same accurate, position-dependent PSF model that the fit lacks.

## Software check

The reprocessing used the same software version and the same reference files as the archive, so the only difference in pixel values is the jump handling.

- **Package:** `romancal` 1.2.0 installed from PyPI. All 285 installed files are byte-identical to the PyPI wheel (sha256 `5c9b2bcf60866877b8f8e7b70e5c8625464c6e01cf3db5ea8e60320a8cc4b050`) and to the source at tag `1.2.0` of `spacetelescope/romancal` on GitHub.
- **Versions:** the archive images record calibration software 1.2.0 and reference-data context `roman_0104.pmap`; the reprocessed images record the same.
- **Reference files:** identical in all 59 images for every step that was run (dark, flat, gain, linearity, mask, read noise, saturation, photometry and others).
- **Steps skipped:** source catalogue and position refinement, which do not change pixel values. Star positions were taken from the archive images, which share the pixel grid.
- **Not verified:** the package's dependencies were not checked in the same way.

## What this means for the group-beacon programme

Nothing here can be used for a group test yet (see [../palette/](../palette/README.md)), but the data quality supports one later.

- **Too short now:** about four and a half hours of sharp data on two nights cannot give rotation periods or a colour-variability index.
- **Precision is sufficient in principle:** rotation signals are of order 1%. At 0.4 to 0.6% per exposure for bright stars, daily means from survey cadence would be far below that, provided the noise keeps averaging down beyond the five-exposure bins tested.
- **Colour of variability:** Roman's filters span about 0.9 to 2.1 microns, a longer baseline than Gaia's two optical bands for separating grey dimming from spots or dust. The bulge survey observes almost entirely in the one wide filter, so colour information per star will be sparse in time.
- **Groups:** stars at the bulge's distance have no usable parallaxes, so the compact three-dimensional groups of D18 to D20 do not carry over. Groups would have to be defined on the sky or by shared motion.
- **Working rule for now:** reprocess from raw with jump detection off, and compute the drift inside each exposure as a quality number.

## Limits

These numbers describe one field, one filter and two detectors of commissioning data, with simple photometry of isolated stars.

- **Sample:** 59 sharp exposures on two nights; detector 14 was measured only on the archive images.
- **Isolated stars only:** about 3,000 of more than 200,000 detected peaks per detector pass the isolation rule. Precision for the blended majority was not measured.
- **Expected noise** is the images' own error estimate, taken at face value.
- **Magnitudes** are aperture magnitudes from the header calibration without aperture correction; treat them as approximate.
- **Alternatives not tried:** a higher jump threshold instead of switching detection off; a position-dependent PSF; difference imaging.
- **Cause of the drift:** measured, not explained.
- **Archive state:** the calibrated images were processed on 2026-12-04; later reprocessing by the archive may change the picture.

## Files

No image data is included. File names to fetch are in `results/field_files.txt` (calibrated) and `results/uncal_files.txt` (raw); both download anonymously from MAST.

    code/fetch.sh            download of the calibrated images (retrieve_product endpoint, follows the redirect)
    code/phot.py             star selection and first-pass aperture photometry on the archive images
    code/precision.py        first-pass scatter by magnitude        -> results/PRECISION.txt
    code/diag1.py ... diag5.py   diagnostics: dither shifts, same-pointing pairs, pixel noise, background, jump flags
    code/reproc.py           raw -> calibrated with romancal, ramp-fit jump detection off
    code/reproc.sbatch       download of the raw images and parallel reprocessing
    code/phot2.py            aperture (static background) and empirical-PSF photometry, archive or reprocessed
    code/precision2.py       second-pass scatter by magnitude       -> results/PRECISION2.txt
    code/jumptest.py         drift inside the exposure vs jump flags -> results/JUMPTEST_01.txt, JUMPTEST_08.txt
    code/verify.sh           installed package against PyPI and the GitHub tag -> results/VERIFY.txt
    code/cmpmeta.py          versions, steps and reference files, archive vs reprocessed -> results/CMPMETA.txt
    code/roman_monitor.py    monthly check of MAST for new Roman data (added 2026-12-12; see below)

The scripts assume the analysis server's layout (`~/roman` with `cal/`, `uncal/`, `recal/` and a Python environment in `venv/` holding `romancal`, `roman_datamodels` and `photutils`).

## Monthly archive check

`code/roman_monitor.py` (added 2026-12-12) compares the public Roman listing in MAST with what it saw on its previous run and writes a short report. It is anonymous and read-only and downloads no data. It flags:

- observations taken after the newest one seen so far, and older observations with a new release date;
- new level 3 and 4 products, and any product that is not an image or spectrum (time series, catalogues);
- a change in the files, sizes or pipeline version of three exposures measured here, as a sign that the archive has reprocessed them;
- a change in the text of the archive's Roman page.

It watches MAST and that one page only. State is kept in `state.json` beside the script; the first run records a baseline. On 2026-12-12 the listing ended at observations of 2026-12-02, with pipeline version 1.2.0 and no time-series or catalogue products. E-mail is sent only if `ROMAN_MONITOR_MAILTO` is set in the environment.
