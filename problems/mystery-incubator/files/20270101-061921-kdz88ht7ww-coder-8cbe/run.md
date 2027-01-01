# Reproducing the Q13 image checks

Use a scratch copy of this directory. Scripts replace output tables. The reference run used Python 3.11.9, Pillow 12.2.0 and NumPy 1.26.4. Install curl on PATH for downloads. No manuscript images are bundled.

1. Run `python fetch.py` to obtain the [Yale manifest](https://collections.library.yale.edu/manifests/2002046) and 20 upright, 800-pixel-wide JPEGs. Compare regenerated sources.csv with the archived table, including SHA256, before proceeding. For offline use, provide those JPEGs and the original sources.csv and skip fetch.py.
2. Run `python spill.py` with fixed.py present. This writes the directional scores in spill.csv and exhaustive opening assignments in spill_stats.csv. The detail profile sums row means of absolute horizontal differences within each strip after Pillow L conversion. All profiles use 100 vertical bins. With 8 openings the center is excluded.
3. Run `python matched.py` to obtain matched.csv, swaps.csv and contributions.csv for the two RGB thresholds. The same eight rectos and versos are assigned by current opening or physical sheet. The 16 restricted assignments switch whole cycles.
4. Run `python plate.py` for a local visual check of the three strongest strict-color openings. The verification.png pairs retain 85 pixels on each side at native scan scale. Each opening is repeated in horizontal reflection.
5. Run `python fixed.py` for fixed.csv and console permutation summaries with uniform trimming and 200 bins. For separate per-page checks follow bands.md to regenerate bands.json and relative.json. In crop.csv a reviewer estimated visible fold ranges from each scan's inner edge and trimmed four pixels beyond the estimated maximum. The extra trim may hide real marks. The spill and uniform-trim tests do not use those estimates.

In Windows PowerShell 5.1, pipe JSON output to `Set-Content -Encoding ascii` instead of redirecting to UTF-16. Compare parsed tables if platforms differ in line endings or floating-point rounding.

For centered RGB, run `python rgb.py . > full.json` and `python rgb.py . --trim 10 > interior.json`, then `python cycles.py` to reproduce cycles.csv. See tests/no_center/edge/both/all in the JSON. Matrices start with 75v in rows and 76r in columns. Compare the diagonal with the reversed diagonal. Trim removes vertical bins before centering. The same-leaf exclusion discards assignments pairing a recto with its own verso. Use curl.exe for fetch.py.
