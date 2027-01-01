# Physical conservation study

This comparison measures darkness opposite reflected blue boundaries across
54 openings. Y denotes Yale scans and D denotes Jason Davies viewer images.
The first letter identifies the boundary source and the second the facing scan.

Run from this folder with Python 3, NumPy and Pillow with WebP support
(tested with NumPy 1.26.4 and Pillow 12.2.0).

1. If the caches are missing, optionally run `python fetch.py`. It reads
   sources.csv and fills missing files in ../combined521, ../y528,
   ../tiles522 and ../d528. D pages use 256 px RGB tiles cropped to page size.
2. Run `python run.py` offline to regenerate scores.csv, openings.csv,
   summary.csv and focus.csv. Keep sources.csv unchanged. Both scripts warn
   on SHA-256 differences. PNG encoding can vary across installations.

Code and derived data only are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Adapted from OpenSciLang contour532 and d528, with the border and color
criteria from OpenSciLang blue531. This edition uses the CSV manifest for
offline scoring and optional retrieval. Source images are excluded and
remain subject to their providers' terms.
