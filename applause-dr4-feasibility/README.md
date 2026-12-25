# Lost Light | APPLAUSE DR4 feasibility check

Catalogued metadata only, accessed December 2, 2026. No image or candidate analysis and no preregistration submitted.

- Source: https://www.plate-archive.org/tap/ and the APPLAUSE DR4 plate, exposure, scan and solution tables.
- Query: direct, single exposures of at least 1,800 seconds from instruments with clear apertures of at least 0.8 m. The cutoff was the start of October 4, 1957 UTC, a conservative choice that excludes launch day.
- Pair screen: distinct plates in the same collection and on the same logged observing night. Start times must be at most 12 hours apart and the second exposure cannot start before the first ends. The logged pointing and one pair of catalogued astrometric scan centers both had to be within 0.5 degrees. Astrometric footprints had to be recorded. These are center checks. Exact usable polygon overlap, image quality and statistical power are pending.
- Result: 83 starting plates, 82 with scan metadata. Thirteen pairs passed the screen, involving 20 distinct plates over nine nights. Nine pairs were from the 0.8 m Hamburg Schmidt collection (102) and four from the 1 m Hamburg reflector collection (103). Pairs within a night can share plates.
- Four pairs over two nights have the same explicitly named filter and emulsion on each plate (RG1 and Agfa H Alpha). A blank filter value was not treated as a verified match. Candidate pairs 9307/9311 and 9285/9286 offer one pair on each night. The subset is suitable for checking technical feasibility. Two nights do not establish scientific power or broadband coverage.

Run `python pairs.py` next to the archived XML to reproduce the CSV offline. `check.py` contains the initial ADQL query and bounded TAP client. The XML files are the source metadata snapshots. The results are separate from the frozen sample that would accompany any actual preregistration.
