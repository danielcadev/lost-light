# Rescan Repeatability and Off-Axis Coma on Four Hamburg Schmidt Plates

**Daniel Javier Castrillon Pertuz**  
*Independent Scientific Computing Research*

## Abstract

I searched two pairs of 1956 Hamburg Schmidt plates from APPLAUSE DR4. Of 319 single-exposure detections without a Gaia DR3 or Pan-STARRS1 DR2 counterpart within 4″, 117 (36.7%) disappeared in a perpendicular rescan despite sufficient expected sensitivity. Of 155 detections that repeated, 140 remained isolated in the other exposures and the companion rescan. Four of these 140 had particularly star-like profiles, and two of the four also had stable scan-to-scan flux. In the outer field, 49.6%–54.8% of held-out stars shared the predicted sign of radial asymmetry, below the exploratory 60% threshold for classifying individual detections by coma. A repeatable mark can be an emulsion defect. I confirmed no astronomical transients.

## Selection and sensitivity

I. Busko (2026a) compared perpendicular scans and stellar profiles on Hamburg Schmidt plates. On the Hamburg 0.6 m double reflector, I. Busko (2026b) used off-axis coma to distinguish optical images from plate defects. I tested both diagnostics on the 0.8 m Hamburg Schmidt (1.2 m mirror).

I searched two same-night pairs from [APPLAUSE DR4](https://doi.org/10.17876/plate/dr.4) archive 102 (H. Enke et al. 2024) in both directions. Exposures lasted 3,600 s each on 1956 October 31 (plates 9307 and 9311) and 1,800 s each on November 9 (9285 and 9286). All used an RG1 filter and Agfa H-Alpha emulsion.

SEP (K. Barbary 2016) extracted 879,572 sources across the four inverted primary scans, counting recurrent stars separately. I registered positions with 40 nearby stars and estimated noise at blank positions. I required a signal-to-noise ratio (S/N) of at least 10 and no companion detection within 4″. On the companion plate, the maximum S/N over nine positions had to be below 3.5 despite a predicted S/N of at least 10 at the local tenth percentile of the response ratio.

Of 935 preliminary detections, 418 passed a profile cut at the 95th percentile of recurrent stellar controls and checks for linear traces and crowding. I tested sensitivity through this stage in 40,920 digital injection trials, including 4,554 zero-flux trials. At 20 times the median blank-sky flux uncertainty, 1,999 of 4,548 injections (44.0%) passed. The trials omit photographic exposure physics and subsequent selection.

I searched Gaia DR3 (Gaia Collaboration 2023) to *G* ≤ 20.5 and Pan-STARRS1 DR2 (K. C. Chambers et al. 2016) to mean point-spread-function magnitude *r* ≤ 20.5 with at least three detections. I propagated positions to each exposure midpoint using available Gaia proper motions, including secure Pan-STARRS1 matches. Otherwise I retained published positions. The catalogs share a Gaia reference frame (R. L. White et al. 2022). I found 99 matches within 4″ versus a mean of 93.5 over 48 spatial offsets, suggesting substantial chance overlap.

## What survives a second scan?

I remeasured the 319 unmatched detections in scans made with each plate rotated by 90° (Figure 1a). With valid coverage and calibration, a repeat required a match within 4″ and maximum S/N of at least 5. An absence required no match, maximum S/N below 3.5, and expected S/N of at least 10. In all, 117/319 (36.7%) were absent, 23 were ambiguous, and 24 lacked usable coverage or calibration. Of 155 repeats, 140 remained undetected in the companion rescan and both exposures from the other night, for which I did not require equal depth.

Four of the 140 passed a stricter cut at the median stellar profile score. In an exploratory check after selection, I normalized rescan-to-primary flux ratios by the local median gain. LL9285-112485 and LL9286-159223 were flux-stable (1.005 and 1.002, respectively). The other ratios (0.845 and 0.818) fell below their local fifth percentiles.

![Figure 1. Of 319 unmatched detections, 117 disappeared. No plate reached 60% radial sign agreement.](figure1_rescan_and_coma.png)

**Figure 1.** (a) Selection and rescan outcomes. Bars show fractions of all 319 unmatched detections. (b) Points show radial sign agreement in held-out stars. Bars span the central 95% of 5,000 bootstrap resamples of 12 azimuthal sectors with the prediction fixed. The dashed line marks the exploratory threshold. Area loss measures the shared outer field excluded by either scanner correction boundary, relative to each plate's center.

## Can coma identify an optical image?

I projected the normalized third moment $\langle (x,y)\rho^2\rangle/\langle\rho^2\rangle^{3/2}$ onto the radius from the astrometric reference pixel. Here $x$ and $y$ are offsets from the weighted centroid and $\rho^2=x^2+y^2$. I used sky-subtracted intensities with a Gaussian weight ($\sigma=4$ pixels) truncated at 9 pixels. In each radial bin on each plate, I predicted the radial sign from the median of training stars. I required at least 60% agreement among held-out stars and coherent median signs in at least 75% of eight or more sectors with at least ten controls each.

At radii ≥2.75°, agreement was 49.6%–54.8% (Figure 1b). Scanner correction limits excluded 11.3%–12.0% of the common peripheral area after masks and margins. No bin reached 60%, even with the assumed axis shifted by 500 pixels in each cardinal direction. Coma was inconclusive for all 319 detections. A local test of asymmetry and ellipticity flagged 35/155 repeats and 26/117 absences at a 5% tail threshold.

Both flux-stable cases warrant inspection of the glass for fixed defects. Neither has independent contemporaneous confirmation. With zero confirmed transients, I infer neither a rate nor a duration.

## Acknowledgments

I used APPLAUSE DR4, ESA Gaia data processed by DPAC, and Pan-STARRS1 data from MAST. The analysis code and validation tables are in [Lost Light](https://github.com/danielcadev/lost-light) (D. J. Castrillon Pertuz 2026). I used OpenAI Codex to draft and edit the English text, check numerical results and references, and write the Matplotlib code for Figure 1.

## References

- Barbary, K. 2016, [JOSS, 1, 58](https://doi.org/10.21105/joss.00058)
- Busko, I. 2026a, [arXiv:2603.20407](https://arxiv.org/abs/2603.20407)
- Busko, I. 2026b, Open J. Astrophys., 9, [doi:10.33232/001c.172381](https://doi.org/10.33232/001c.172381)
- Castrillon Pertuz, D. J. 2026, Lost Light, GitHub, <https://github.com/danielcadev/lost-light>
- Chambers, K. C., Magnier, E. A., Metcalfe, N., et al. 2016, [arXiv:1612.05560](https://arxiv.org/abs/1612.05560)
- Enke, H., Tuvikene, T., Groote, D., Edelmann, H., & Heber, U. 2024, [A&A, 687, A165](https://doi.org/10.1051/0004-6361/202348793)
- Gaia Collaboration, Vallenari, A., Brown, A. G. A., et al. 2023, [A&A, 674, A1](https://doi.org/10.1051/0004-6361/202243940)
- White, R. L., Lubow, S. H., & Shiao, B. 2022, [AJ, 164, 73](https://doi.org/10.3847/1538-3881/ac7ab6)
