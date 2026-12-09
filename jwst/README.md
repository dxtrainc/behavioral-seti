# jwst/ - Webb time-series spot check of the colour-variability index (AU Mic, HD 189733)

As of 2026-12-08.

For AU Mic, Webb spectra at 2.4 to 4.0 microns and Gaia optical photometry agree that the star's brightness changes are larger at shorter wavelengths, as starspots produce, and are not grey. HD 189733 changed too little within a Webb visit to say anything. This is a description of one star, made after the D20 result; it is not a test and it does not calibrate the D20 index.

## Why

D20 (see [../palette/](../palette/README.md)) scored each star by a colour-variability index from Gaia's two optical bands: how much the star's colour changes when its brightness changes. The index separates grey dimming from spot-like variation, but nothing outside Gaia had been used to check that it reflects a real colour dependence. Webb's time-series observations of exoplanet host stars give hours of very precise spectra of a few of the same stars.

## Overlap between Webb time series and the samples

Very few sample stars have Webb time-series data. The MAST archive listed 2,842 Webb time-series exposures of 367 targets in 226 programmes, about 4,100 hours.

| Sample | Stars | Webb time-series targets among them (within 5 arcsec) |
| --- | --- | --- |
| D18 pass B (primary) | 210,737 | 9 |
| D18 pass A | 264,831 | 12 |
| D18 pass GS | 598,999 | 26 |
| D19 pass T (primary) | 147,233 | 10 |
| D19 pass T1 | 186,573 | 11 |
| D20 pass K (primary) | 112,098 | 9 |
| All Gaia DR4 stars with a period in the D18 download | 2,683,401 | 56 |

The matched stars are listed in `results/XMATCH.txt`. Nearly all are exoplanet hosts observed for a few hours around a transit or eclipse, so Webb cannot serve as a sample-wide check.

## Data used

Two bright, active stars with public NIRCam grism time series were chosen: AU Mic (in the D19 samples) and HD 189733 (in the D18 and D20 samples).

- **Webb:** 198 extracted-spectrum files (36 GB), one spectrum per integration, downloaded anonymously from MAST. File names are in `results/aumic_x1d.txt` and `results/hd189733_x1d.txt`.
- **AU Mic:** programme 5311, four visits of 10 hours in May and June 2025; two with the F322W2 filter (2.42 to 4.00 microns used) and two with F444W (3.88 to 4.94 microns).
- **HD 189733:** programmes 1185 and 1633, three visits of 5.6 to 6.0 hours in August and September 2022; one F322W2 and two F444W.
- **Gaia:** DR4 epoch photometry for each star, read from the bulk files by source identifier, with the D20 index computed by the D20 code.

## Method

Each visit's spectra are summed into a white light curve and three equal wavelength bands, binned to two minutes. Linear trends are fitted outside the planet's transit and eclipse windows, with flare-flagged bins removed.

- **Colour response:** the slope of ln(blue band / red band) against ln(white). Zero means grey; positive means the short-wavelength band changes more.
- **Transit and eclipse windows:** predicted from ephemerides recalled from the literature, with a margin of more than an hour on each window. They were not checked against a current source.
- **Between visits:** absolute flux levels are not compared, because the two filters cover different wavelengths.

## AU Mic

The two visits at 2.4 to 4.0 microns show the star changing more at shorter wavelengths, in the same sense whether it was fading or brightening. The two visits at 3.9 to 4.9 microns show almost no change.

| Visit start | Wavelengths (microns) | Change of white flux over the visit | Trend of shortest band relative to longest | Colour response |
| --- | --- | --- | --- | --- |
| 2025-05-14 | 2.42–4.00 | +0.50% | 1.58 times | +0.406 ± 0.041 |
| 2025-06-08 | 2.42–4.00 | −1.62% | 1.81 times | +0.553 ± 0.003 |
| 2025-05-22 | 3.88–4.94 | +0.11% | 0.65 times | −0.169 ± 0.107 |
| 2025-05-31 | 3.88–4.94 | +0.08% | 0.42 times | −0.221 ± 0.166 |

- **Gaia:** index 0.533 ± 0.056 from 66 clean transits of 78. The blue band varies 1.33 ± 0.05 times as much as the G band and the red band 0.80 ± 0.03 times; the star's G scatter is 2.3%.
- **Agreement:** from 0.5 to 4 microns the variation shrinks toward longer wavelengths. Same sense for a rise and a fall argues against a simple instrument drift in the 2.4 to 4.0 micron visits.
- **Flares:** on 2025-06-08, 61 of 301 bins were flare-flagged, against 9 on 2025-05-14. Part of the −1.62% decline may be flare decay, and flares are also bluer.
- **3.9 to 4.9 micron visits:** the star changed by about 0.1%, and the small colour trend has the opposite sign. It is probably instrumental and is treated as uninformative.
- **Errors** are formal fit errors and understate the real uncertainty.

## HD 189733

The star changed by 0.06 to 0.12% over the usable part of each visit, which is too small to separate from the planet's own thermal phase variation and instrument trends.

| Visit start | Wavelengths (microns) | Change of white flux | Colour response |
| --- | --- | --- | --- |
| 2022-08-29 | 2.42–4.00 | −0.12% | +0.615 ± 0.139 |
| 2022-08-25 | 3.88–4.94 | −0.06% | −0.262 ± 0.084 |
| 2022-09-28 | 3.88–4.94 | −0.10% | −0.016 ± 0.080 |

- **Gaia:** index 0.376 ± 0.119 from 111 clean transits of 152; G scatter 0.67%. This reproduces the value in the D20 star table. The star was not scored in D20 because its comparison cell was too sparse.
- **Reading:** the one 2.4 to 4.0 micron visit has the same sign as AU Mic, but on a 0.12% change it carries no weight.

## Limits

- **One star, two informative visits.** Nothing here measures how often the Gaia index is right, or its scale.
- **Not simultaneous:** Gaia and Webb data are years apart, so only the sense of the colour dependence is compared, not amplitudes.
- **Hours, not rotations:** each visit covers a small part of a rotation (AU Mic rotates in about 4.9 days), so the trends are short arcs of the rotational signal mixed with flares.
- **Archive spectra as delivered:** no custom extraction, and no model of instrument systematics beyond the linear fit.
- **Not used:** the short-wavelength images taken alongside the spectra (about 2 microns, roughly 400 GB), and the MIRI, NIRISS and NIRSpec time series of other overlapping stars.
- **Ephemerides** were not verified.

## Files

No Webb or Gaia data is included.

    code/xmatch.py       Webb time-series listing against the D18, D19 and D20 samples -> results/XMATCH.txt
    code/fetch_x1d.sh    download of the extracted spectra from MAST
    code/bands.py        white and per-wavelength light curves for each visit
    code/analyse.py      band trends, masks and colour response                -> results/SPOTCHECK.txt
    code/gaia_one.py     Gaia DR4 epoch photometry of one star and its D20 index -> results/GAIA_INDEX.txt

The scripts assume the analysis server's layout (`~/jwst`, with the D20 code in `~/d20`).
