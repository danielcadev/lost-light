# Lost Light

**What survives a second scan of a photographic plate?** This study compares four Hamburg Schmidt exposures from 1956 with perpendicular rescans of the same glass. Of 319 detections without a modern catalog match within 4 arcseconds, 117 disappeared despite adequate sensitivity. A repeatable mark can still be an emulsion defect. **No astronomical transients were confirmed.**

Read the [research note](rnaas-submission/manuscript.md) or [two-page PDF](rnaas-submission/manuscript.pdf). Open the [plate explorer](phase1/results/validation/viewer.html) locally with JavaScript enabled to inspect all 935 preliminary detections. Its cutouts are embedded and work offline.

![Selection from 879,572 extracted sources to 319 unmatched detections, with rescan outcomes and off-axis coma controls for each plate.](rnaas-submission/figure1_rescan_and_coma.png)

## Reading the evidence

| Rescan outcome | Detections | Share of 319 |
| --- | ---: | ---: |
| Repeated | 155 | 48.6% |
| Absent at adequate sensitivity | 117 | 36.7% |
| Ambiguous | 23 | 7.2% |
| Unusable coverage or calibration | 24 | 7.5% |

Of the 155 repeats, 140 remained isolated across the other exposures and the companion rescan. Four passed the median stellar profile cut. Two of those four also showed stable flux. Neither has independent confirmation. The outer-field coma test fell short of the exploratory 60% agreement threshold on every plate.

- [Detection ledger](phase1/results/validation/audit.csv) tracks the initial selection, catalog distances, profile cuts and rescan measurements.
- [Decisions](phase1/results/validation/decisions.csv) lists the 319 unmatched detections. [Four selected cases](phase1/results/validation/focus.csv) and their [radial profiles](phase1/results/validation/radial-profiles.csv) support closer inspection.
- [Injection recovery](phase1/results/validation/recovery.csv), [chance matches](phase1/results/validation/chance.csv) and [alternative cuts](phase1/results/validation/thresholds.csv) document sensitivity to selection.
- [Validation records](phase1/results/validation/checks.json) summarize the original full-data audit. The English tables retain the original measurements and identifiers. Categorical labels were translated consistently with the analysis code.

Coordinates are in degrees. Treat Gaia and Pan-STARRS1 identifiers as text when importing CSV files into a spreadsheet. The field `repeat_state` describes the source plate and `repeat_other_state` describes its same-night companion. A missing numerical measurement is recorded as `nan`.

## Verify the release and rebuild Figure 1

From the repository root, check the entire release and the independent submission manifest.

```bash
sha256sum --check SHA256SUMS
(cd rnaas-submission && sha256sum --check SHA256SUMS)
```

Figure 1 uses only the included validation tables and Matplotlib. The original build used Python 3.14.10 and Matplotlib 3.11.2. The script checks the selection counts, rescan outcomes, optical controls and area losses before plotting.

```bash
work=$(mktemp -d)
MPLCONFIGDIR="$work/cache" python3 -B rnaas-submission/make_figure1.py --output "$work"
cmp rnaas-submission/figure1_rescan_and_coma.pdf "$work/figure1_rescan_and_coma.pdf"
cmp rnaas-submission/figure1_rescan_and_coma.png "$work/figure1_rescan_and_coma.png"
```

Library or font changes can affect the rendered bytes. The [submission checklist](rnaas-submission/SUBMISSION_CHECKLIST.md) covers the [AASTeX source](rnaas-submission/manuscript.tex), figure files and author review. The manuscript is a draft.

## Full analysis

The [Phase 1 scripts](phase1) use [APPLAUSE DR4](https://doi.org/10.17876/plate/dr.4), Gaia DR3 and Pan-STARRS1 DR2. The [feasibility snapshot](applause-dr4-feasibility) and its original ZIP preserve the selection metadata. Raw FITS scans, catalog downloads, intermediate image cubes and Python environments are excluded.

A full rerun requires network access for acquisition, curl, the [pinned dependencies](phase1/requirements.txt) and approximately 10 GB of working space plus temporary files. Use a separate working copy because the pipeline writes results in place. Remote catalogs may change. Leave Python assertions enabled.

```bash
cd phase1
export OPENBLAS_NUM_THREADS=1
set -e
for source in metadata images applause references; do
    python3 fetch.py "$source"
done
python3 scan_inputs.py
python3 field_catalogs.py
python3 analyze.py
python3 science_extract.py --workers 2
python3 science.py --workers 2
for stage in profiles sensitivity environment coverage corroborate optics references \
             repeat synthesis followup cutouts rescan_stamps figures contrast atlas verify; do
    python3 "$stage.py"
done
```

The final Phase 1 verifier needs the full inputs and intermediate products. For the compact release, use the checksum and Figure 1 checks above.
