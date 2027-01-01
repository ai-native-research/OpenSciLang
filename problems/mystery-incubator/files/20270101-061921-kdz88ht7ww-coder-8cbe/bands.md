# Q13 reproducibility notes

Run the following with Python, NumPy and Pillow (tested with NumPy 1.26.4 and Pillow 12.2.0). Replace the dot by the directory containing the 20 Yale JPEGs named 75r.jpg through 84v.jpg, sources.csv and crop.csv if stored elsewhere.

```
python bands.py . > bands.json
python bands.py . --relative > relative.json
```

Source checks include all page names once, file hashes, 800-pixel image width and trim set four pixels beyond the estimated maximum crease position. Absolute distances start at each trimmed gutter. The 0-5, 5-10, 10-20 strips cover offsets [0,40), [40,80), [80,160) pixels using percentages of the original 800-pixel frame. Recto runs inward from left, verso from right.

Primary mask selects 8-bit RGB pixels with max(G,B) minus R at least 20. After seeing sparse primary data, we added an exploratory comparison to whole-image medians. Require R+G+B at least 150 and either R-G at least 20 below its median or R-B at least 30 below its median. Neither mask identifies a chemical pigment. Counts, height, offset and medians are under checks.

Group row y into floor(200*y/height), starting at y=0, and use the selected fraction of all strip pixels in each bin. Compare profiles at zero displacement by cosine, with zero for a missing norm. w1 uses raw profiles and w11 averages 11 bins centered at each bin, padded with zero outside the scan. Broad smoothing checks sensitivity to vertical displacement. There is no shift search.

For early leaf i and late leaf j, inner is iv/jr and outer jv/ir. Sum cosines across pairs and faces. Primary comparison is both faces, all leaves, 0-5_w1, absolute mask. Permute late partners once per assignment with the same permutation on both faces. Genuine partners satisfy i+j=159. Upper counts include ties within 1e-12. Remove 79/80 for no_center and also 76/83 and 78/81 for no_center_or_published. Each removal excludes both leaves from reallocation. The three assignment sets have 120, 24 and 2 elements. Facing pairs are descriptive, with a mean across eight current openings excluding 79v/80r. Compare that mean with a per-opening mean, not a sum. All diagnostics share data.

The absolute mask misses 78v/81r even under smoothing, so this test cannot exclude actual continuity. Relative 5-10_w1 detects overlap on that pair alone among genuine inner pairs. Scan illumination, faint paint, dark outlines, edge curvature and occlusion all limit interpretation. A match can come from unrelated decoration at the same height. A score of zero can mean missing signal.
