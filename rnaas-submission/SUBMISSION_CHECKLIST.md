# Research Notes of the AAS submission checklist

**Hold for reopening.** On December 18, 2026, AAS [paused new Research Notes](https://journals.aas.org/news/rnaas-to-pause-new-submissions-until-january-2027/). As of December 25, the journal plans to reopen in January 2027 and has announced no specific day. This package is local. Nothing has been submitted or published.

## Before opening a submission

- [ ] Check the [RNAAS home page](https://rnaas.aas.org/) for the reopening announcement. Wait until the journal confirms that new submissions are open. Recheck the [Research Note guidelines](https://journals.aas.org/research-note-preparation-guidelines/) and [AAS submission instructions](https://journals.aas.org/submission/) for changes.
- [ ] Verify eligibility under the current limit of 20 Notes per first author in any 12 months. Check originality, rights, and any overlap with earlier work, including the public [Lost Light repository](https://github.com/danielcadev/lost-light).
- [ ] Confirm the sole corresponding author **Daniel Javier Castrillon Pertuz**. Use **Daniel Javier** as given names and **Castrillon Pertuz** as the family name. Confirm **Independent Scientific Computing Research** from the repository and the email in `manuscript.tex` from the [public contact profile](https://github.com/danielcadev). The [required email](https://journals.aas.org/author-emails) is in the source and does not appear on the local PDF. Check publication visibility in the portal. Authenticate an ORCID if applicable.
- [ ] Read both pages, check the measurements and citations, and approve the scientific interpretation. Verify the acknowledgments and [AI disclosure](https://journals.aas.org/author-llm-guidelines), including any additional tools used before this package was prepared. The author remains responsible for the text, data, figure, code, and references.
- [ ] Check the license terms in effect at reopening. The December guidelines specify CC BY 4.0 and no author publication charge for Research Notes.

## Local verification

Run these commands from `rnaas-submission/` before making edits. Record completed tasks in a separate copy of this checklist to preserve the original checksums.

```sh
sha256sum --check SHA256SUMS
pdftotext -layout manuscript.pdf - | wc -w
wc -w < manuscript.md
sed -n '/^## Abstract$/,/^## Selection and sensitivity$/p' manuscript.md | sed '1d;$d' | wc -w
```

- [x] The two-page PDF contains **1,101 whitespace-delimited words** including running heads, title, byline, headings, abstract, caption, figure text, acknowledgments, and references. Markdown counts **1,021** including markup and alternative text. The **110-word abstract** fits the 150-word allowance. Even reserving the full 150 words gives 1,141 using the PDF count, below 1,500. The editorial office determines the official count.
- [x] The single-author text uses first person singular. There are no line numbers or manuscript tables. Both panels and their caption fit on page 2. The PDF figure embeds vector text. The corresponding PNG is 2,160 × 960 pixels at 300 dpi.
- [x] The primary scans contain 879,572 extracted sources. Of 935 preliminary detections, 418 passed profile and environment cuts and 319 lacked a catalog match within 4 arcsec. The 90° rescan outcomes total 319, with 155 repeats, 117 absences despite sufficient expected sensitivity (36.7% of all 319), 23 ambiguous cases, and 24 unusable measurements.
- [x] At radii of at least 2.75°, radial sign agreement was 49.6%–54.8% against the 60% exploratory threshold. Scanner correction limits excluded 11.3%–12.0% of the shared peripheral area. The 0.8 m dimension is the [Hamburg Schmidt aperture](https://www.plate-archive.org/applause/info/hs-history/hs-telescopes-and-plate-archives/).
- [x] The 40,920 sensitivity trials include 4,554 zero-flux trials. At 20 times the median blank-sky uncertainty, 1,999 of 4,548 passed both profile and environment cuts. Among 140 isolated repeats, four passed the median profile cut. The two flux-stable exploratory cases are LL9285-112485 and LL9286-159223. **Zero transients were confirmed.**

### Rebuild if needed

The figure script reads `checks.json`, `audit.csv`, `decisions.csv`, four source-rescan CSVs, `sector-bootstrap.csv`, `optical-rings.csv`, and `scanner-coverage.csv` under `../phase1/results/validation/`. For a separate repository checkout, pass `--data /path/to/lost-light/results/validation`. The local build used Python 3.14.10 and Matplotlib 3.11.2. The following check writes only to a temporary directory.

```sh
work=$(mktemp -d)
MPLCONFIGDIR="$work/cache" ../phase1/.venv/bin/python -B make_figure1.py --output "$work"
cmp figure1_rescan_and_coma.pdf "$work/figure1_rescan_and_coma.pdf"
cmp figure1_rescan_and_coma.png "$work/figure1_rescan_and_coma.png"
```

Both comparisons passed with the original environment. Different font or library versions may alter bytes. To regenerate the local figure files after an intentional change, omit `--output "$work"`.

Use the official [AASTeX 7.0.2 distribution](https://journals.aas.org/aastex-package-for-manuscript-preparation/) and Tectonic 0.17.0 or a compatible LaTeX installation. Put `aastex702.cls` on the TeX search path or alongside the source in a temporary build directory. Copy `manuscript.tex` and `figure1_rescan_and_coma.pdf` into that directory, then run `tectonic --keep-logs manuscript.tex`. The references are inline. No BibTeX step is needed.

After edits, synchronize Markdown, inspect the rebuilt PDF for broken references and layout changes, and repeat both word counts. Replace the local PDF only after review. Refresh the manifest from the package directory only after intentional changes.

```sh
sha256sum SUBMISSION_CHECKLIST.md figure1_rescan_and_coma.pdf figure1_rescan_and_coma.png make_figure1.py manuscript.md manuscript.pdf manuscript.tex > SHA256SUMS
sha256sum --check SHA256SUMS
```

## Author actions after reopening

1. Sign in at the [AAS submission portal](https://aas.msubmit.net/). Register if necessary, then select **Submit Manuscript** as described in the [portal instructions](https://aas.msubmit.net/cgi-bin/main.plex?form_type=display_auth_instructions). Choose **Research Notes of the AAS** and the Research Note article type if prompted. If the option is unavailable, wait for reopening.
2. Upload **manuscript.tex** as the main source and **figure1_rescan_and_coma.pdf** as Figure 1 at the same directory level. Preserve both filenames. Supply **manuscript.pdf** only if a separate author PDF is requested. Keep the PNG, Markdown copy, script, checklist, and checksums local. The PNG duplicates the same figure.
3. Check the imported title, abstract, author, affiliation, and email against the source. If manual entry is needed, copy the title and abstract from the Markdown version without heading markers. Verify the 4 arcsec symbol and percentages in the preview. Select relevant [Unified Astronomy Thesaurus](https://astrothesaurus.org/) concepts for time-domain astronomy, photographic observations, and image analysis from the options offered.
4. Complete the portal declarations accurately. Include the manuscript’s AI disclosure and confirm the data and code link. If a figure description is requested, use “Of 319 unmatched detections, 117 disappeared on rescanning. All four plates fell below 60% radial sign agreement. Scanner correction limits excluded 11.3% to 12.0% of the shared outer field.”
5. Generate and inspect the portal proof against the local PDF. Check for both panels, one caption, all eight references, readable symbols, both case identifiers, correct author metadata, and no line numbers. Correct conversion errors and regenerate the proof before approval.
6. Only after personal approval, complete the required declarations and select the final submission control once. Save the confirmation and manuscript identifier. Track the Note under **Live Manuscripts** and **View Manuscript**. Respond to editorial requests and complete the publication license when requested.
