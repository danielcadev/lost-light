# Lost Light — Pre-1957 Photographic Plate Transient Audit (APPLAUSE DR4)

Independent, reproducible scientific audit of short-lived optical transient candidates on pre-Sputnik (1956) glass photographic plates from the Hamburg 0.8 m Schmidt archive in **APPLAUSE DR4** (`plate-archive.org`), directly testing scanner re-scan stability and the off-axis optical coma criterion of Busko (2026) (`arXiv:2603.20407`, `doi:10.33232/001c.172381`).

## Key Verified Results

| Stage | Count |
|---|---:|
| Extracted sources (4 exposures, 8 perpendicular `_x`/`_y` scans) | **879,572** |
| Preliminary one-way detections (`9307↔9311`, `9285↔9286`, `RG1` / `Agfa H-Alpha`) | 935 |
| Passing profile & local environment filters | 418 |
| No Gaia DR3 / Pan-STARRS counterpart within 4″ | 319 |
| Repeatable on perpendicular 90° plate re-scan & isolated | 140 |
| Star-like PSF profile (P50 control matched) | **4** |
| Flux-stable across perpendicular scans (`LL9285-112485`, `LL9286-159223`) | **2** |
| Confirmed astrophysical transients | **0** *(both remain compatible with emulsion defects)* |

### Methodological Findings
1. **37% scanner-induced star-like false positives:** Out of 243 unmatched detections with star-like profiles, **91 disappeared** upon re-scanning the exact same glass plate rotated by 90°.
2. **Optical coma limit on the 0.8 m Hamburg Schmidt:** Peripheral control stars achieved `49.6%–54.8%` radial alignment (below the 60% exploratory threshold), making the coma test inconclusive for individual candidate classification on this instrument.
3. **APPLAUSE scanner-correction boundary:** The scanner correction table excludes `11.3%–12.0%` of the common peripheral sky area beyond `2.75°` from plate center.
4. **Sensitivity calibration:** Verified across **40,920** synthetic injection trials (`~40–50%` recovery even for bright sources under these plate conditions).

## Interactive Reports & Manuscripts (Offline)
- **[`LECTURA.html`](LECTURA.html)** — Self-contained visual report with embedded figures (Spanish/English).
- **[`RNAAS.md`](RNAAS.md)** — Draft *Research Note of the AAS* (English, `<1,500` words).
- **[`INFORME.md`](INFORME.md)** — Full technical report (Spanish).
- **[`results/validation/visor.html`](results/validation/visor.html)** — Offline interactive inspector for all 935 preliminary detections.

## Reproduction
Raw FITS plate scans (`~8.2 GB`) are excluded from this repository and can be re-fetched directly from APPLAUSE DR4 using `fetch.py` and verified with `verify.py`.

```bash
pip install -r requirements.txt
python fetch.py
python verify.py
```

## Author
Daniel Javier Castrillón Pertuz — Independent Scientific Computing Research (`github.com/danielcadev`).
