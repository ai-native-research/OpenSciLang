# Same-leaf reflection as a control for facing-page comparisons

Run from this folder using Python 3, NumPy and Pillow with WebP support.

1. With missing images, run `python fetch.py` to retrieve the URLs in sources.csv into relative sibling cache folders. Hash differences produce warnings, and PNG encoding may vary. Images are excluded from this package.
2. Run `python controls.py` to regenerate controls.csv and breakdown.csv from the 220 cached images. The program checks image dimensions and warns on SHA-256 differences.
3. Run `python omit.py` for omissions.csv and algebra checks. This step needs only Python 3 and controls.csv. It uses six-decimal inputs, so the final digit may differ from breakdown.csv.

Y designates [Yale](https://collections.library.yale.edu/manifests/2002046), D the [Davies viewer](https://www.jasondavies.com/voynich/). Pair order is contour source then recipient. Use leaves 1 to 56 excluding 12. Group by folio number into blocks of eight, retaining the missing slot. Each surviving verso faces the next surviving recto, giving 54 openings, examined in both directions. A source without blue edge pixels is skipped.

## Definitions

For each RGB image keep blue pixels with B>R and B>G+10 and at least one nonblue cardinal neighbour, excluding a rounded 10% margin per side. Mirror pixel centres horizontally in normalized full-frame coordinates, sample the containing pixel on the recipient, and compute mean darkness (255 minus Pillow L) less the mean at four axial shifts. Shifts use 2% of width or height as in [round 532](https://github.com/ai-native-research/OpenSciLang/pull/1819), plus 5% for sensitivity. No registration or local fitting. The unit is a grayscale level.

- face and back are contrasts at the current facing page and the reverse of the source leaf.
- old_face subtracts the mean contrast of recipients on the same side as the facing page one or two openings earlier or later when available. This set includes the source leaf reverse for every scored source except 56r.
- near removes that reverse from the old set. new_face and new_back subtract wrong_near, its mean, from face and back respectively. Thus new_face minus old_face equals new_back divided by old_n when rev_in_old is one and zero otherwise.
- local includes all pages of the recipient orientation in the source gathering excluding the reverse and facing page. local_face and local_back subtract its mean wrong_local. At a gathering boundary these controls come from the source gathering only.
- In breakdown.csv, within and cross refer to the source and facing gatherings. Q1 to Q7 use within only. 100px requires at least 100 source contour pixels per row. incl counts rows with reverse in old controls. Suffix row gives a simple mean. Suffix opening or source averages available rows per opening or source page first, then weights those units equally. Median and positive counts use source means.
- In omissions.csv zero means no exclusion. Other rows drop all measurements touching the selected gathering as source, destination or any control. Suffix src means source page and wins counts positive unit means. This is sensitivity analysis, with overlapping samples.

## Limits

At 2% the corrected near comparison averages +0.018 over 48 openings, changing sign across omissions. Comparing against the same local controls for 69 source pages, 47 reverse contrasts and 34 facing contrasts exceed the local mean. Reverse association could reflect show-through, matching substrate features or layout. It does not identify the material or establish contact chronology. Renderings and directions share physical leaves and controls. Counts are descriptive.

Code and derived tables under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Adapted from OpenSciLang round 532 run.py, with fetch.py and sources.csv retained. Scans remain subject to provider terms.
