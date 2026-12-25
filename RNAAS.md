# Repeatability and off-axis image asymmetry in a search for single-exposure sources on four Hamburg Schmidt plates

*Research Note draft · Local working copy · 24 December 2026 · No submission or author attribution*

## Abstract

We searched two pairs of 1956 Hamburg Schmidt plates from APPLAUSE DR4 in both temporal directions. Among 418 single-exposure detections passing local profile and environment cuts, 319 lacked a Gaia DR3 or Pan-STARRS1 DR2 association within 4″ at the adopted catalog limits. Of these, 117 disappeared in a perpendicular digitization of the same plate despite adequate expected sensitivity. Another 140 repeated and remained isolated across the four exposures and the repeat scan of the companion. In the outer field, only 49.6%–54.8% of held-out stellar images shared the predicted sign of radial asymmetry. This fails our criterion for using coma as an individual discriminator. Four repeatable signals had especially typical profiles. Two showed unusual scan-to-scan flux changes. None is established as an astronomical transient.

## Observations and search

Busko (2026a) investigated short-lived sources on Hamburg Schmidt plates using repeated scans and local profile comparisons. Busko (2026b) exploited off-axis coma in images from the Hamburg 0.6 m Doppel-Reflektor. Applying that idea to a Schmidt system requires measuring how reliably reference stars exhibit the signature.

We selected two same-night pairs in APPLAUSE DR4 (Enke et al. 2024), all recorded with RG1 and Agfa H-Alpha emulsion. Plates 9307 and 9311 were exposed for 3,600 s each on October 31, with midpoints 4 h 52 min apart. Plates 9285 and 9286 were exposed for 1,800 s each on November 9, 52 min 42 s apart. The WCS intersections were 33.193 and 33.277 deg². After edge, mask, aperture and scanner-support restrictions they were 30.627 and 30.774 deg², covering 31.684 deg² of distinct sky. Requiring sufficient local calibration stars reduced coverage to 22.02–24.32 deg² per search direction.

We extracted sources with SEP on inverted scans and interpolated the published scanner corrections only between non-extrapolated nodes. Median offsets from 40 nearby training stars reduced the median separation of held-out pairs from 0.947″ to 0.493″ and from 0.854″ to 0.481″. The initial 4″ pairing radius conditions these estimates. A single-plate detection required no extracted companion within 4″, a locally weighted flux with empirical signal-to-noise ratio ≥10, and a maximum below 3.5 over nine forced positions in the other exposure. At the local tenth percentile of the response ratio the expected companion signal-to-noise ratio had to reach 10. Blank positions yielded noise scale factors of 4.15–4.71 relative to the nominal errors.

Of 935 preliminary detections, 418 passed a stellar-profile cut at the 95th percentile of recurrent controls and tests for linear traces and crowding. Among 4,548 artificial sources with flux equal to 20 times the median blank-position flux uncertainty, 1,999 (44.0%) passed through this stage. Injections used empirical profiles on digital backgrounds. They omit photographic exposure physics and subsequent catalog and repeatability cuts.

We propagated Gaia DR3 proper motions to the exposure midpoints. We also propagated Pan-STARRS1 DR2 mean positions with secure Gaia motion associations, retaining unpropagated positions as flags otherwise. Our limits were G ≤20.5 or PS1 mean PSF r ≤20.5 with at least three PS1 detections. APPLAUSE used Gaia EDR3 astrometry, which Gaia DR3 retains. PS1 positions also incorporate Gaia corrections (White et al. 2022). These comparisons share an astrometric reference. We observed 99 associations within 4″ versus a mean of 93.5 at 48 displaced positions per source, with a 5th–95th percentile range of 82.4–102.0 matches per displacement.

## Testing the optical signature

For signed sky-subtracted intensities with a circular Gaussian taper of width 4 pixels and cutoff radius 9 pixels, we measured the central moment vector ⟨(x,y)ρ²⟩ / ⟨ρ²⟩³ᐟ², where ρ² = x²+y². We rotated this vector and the two ellipticity components into the local radial frame about the WCS reference pixel. The expected radial sign was learned separately in each plate and radial bin. We required ≥60% sign agreement among held-out stars and coherent median signs in ≥75% of at least eight azimuthal sectors before using the sign for individual classification.

**Table 1. Stellar controls at detector radius ≥2.75°**

| Plate | Test stars | Radial sign agreement | 95% sector interval | Shared area lost to scanner limits |
|---|---:|---:|---:|---:|
| 9307 | 8,813 | 51.5% | 48.9–55.4% | 12.0% |
| 9311 | 9,188 | 49.6% | 43.4–54.1% | 11.8% |
| 9285 | 8,846 | 54.8% | 50.7–59.0% | 11.3% |
| 9286 | 9,027 | 52.8% | 50.4–55.5% | 11.4% |

Intervals resample 12 azimuth sectors 5,000 times. Area loss uses each plate's radial coordinate and the pair's common footprint after fixed masks and margins.

No radial bin met the criterion, including trials with the axis shifted by 500 pixels in four directions. A separate local shape comparison used recurrent controls within 2,500 pixels, 1,000 pixels in radius and 0.15 dex in instrumental flux. We ranked the four-component standardized distance against held-out controls. At a nominal 5% threshold, 76 of 319 were unusual. None met a 0.05/319 family-wise threshold. Omitting the local scanner transformation changed four shape labels.

## Repeatability and interpretation

Of 319 catalog-unassociated detections, 155 repeated in the perpendicular scan, 117 were absent, 23 were ambiguous and 24 lacked adequate coverage or calibration. Among those repeating, 140 passed the companion re-scan and other-night isolation tests. Similar fractions of repeated and absent signals had unusual shapes (35/155 and 26/117). A stricter median stellar-profile threshold retained four repeatable, isolated, unassociated signals, all from November 9. Their widths relative to stars within 6′ and 0.1 instrumental peak magnitude were 0.948, 1.118, 0.956 and 0.997. An exploratory comparison found locally normalized repeat-scan flux ratios of 1.005, 0.845, 1.002 and 0.818, respectively. The second and fourth were unusual relative to neighboring stars.

The weak radial signature limits this particular test on Schmidt images. A repeated mark can reside in the emulsion, and varying scan response further complicates classification. Independent contemporaneous imaging or examination of the glass would help resolve the remaining cases. The data do not support a transient rate or a duration estimate.

## References

- Busko, I. 2026a, [arXiv:2603.20407v3](https://arxiv.org/abs/2603.20407v3).
- Busko, I. 2026b, [The Open Journal of Astrophysics, 9](https://doi.org/10.33232/001c.172381), [arXiv:2606.08319v4](https://arxiv.org/abs/2606.08319v4).
- Enke, H., Tuvikene, T., Groote, D., Edelmann, H., & Heber, U. 2024, [APPLAUSE DR4](https://doi.org/10.1051/0004-6361/202348793).
- Gaia Collaboration, 2023, [Gaia Data Release 3](https://doi.org/10.1051/0004-6361/202243940).
- White, R. L., Lubow, S. H., & Shiao, B. 2022, [AJ, 164, 73](https://doi.org/10.3847/1538-3881/ac7ab6).
