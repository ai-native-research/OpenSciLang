# Right-leaf permutation tests

Run `python perm.py ZL3b-n.txt` to regenerate both files. The SHA-256 check,
strict eligibility and boundary-marked within-token character bigrams follow face.py.
Each side needs at least 20 tokens and matching block tags. Nonadjacent removes
genuine pairs adjacent in surviving quire order before requiring at least two
sheets per quire. The sheet lists in perm.json apply to all three metrics.

Each quire independently permutes intact right leaves across fixed left leaves.
Letters read left then right. Same = (rv + vr)/2, opposite = (rr + vv)/2,
delta = same minus opposite. Each sheet has equal weight. Scores are rounded
to units of 1e-12 before summation. The upper tail counts assignments with
delta at least the genuine delta, including identity and ties. Excess subtracts
the mean over all assignments from the genuine value. Only delta is tested.
Pooled omissions remove one entire quire. Tests overlap and p values are unadjusted.

char2 uses cosine on all tokens. Length uses -abs(log(n_left/n_right)) for
side token counts. char2_20 takes token indices floor((k+0.5)*n/20) for
k = 0 through 19 on each side before forming bigrams. This controls token
count but leaves character counts and token composition free to vary.

## all

|Metric|Group|Sheets|Genuine delta|Mean delta|Excess|Upper hits / total|p|
|---|---|---:|---:|---:|---:|---:|---:|
|char2|HA1|20|0.0135006|0.0056170|0.0078836|7391 / 124416|0.0594055|
|char2|BB2|4|0.0006848|-0.0027726|0.0034574|6 / 24|0.25|
|char2|SB3|4|0.0073329|-0.0065076|0.0138405|3 / 24|0.125|
|char2|pooled|28|0.0107887|0.0026864|0.0081023|1179239 / 71663616|0.0164552|
|length|HA1|20|0.0013506|0.0084881|-0.0071376|81060 / 124416|0.651524|
|length|BB2|4|-0.0139651|-0.0111779|-0.0027871|17 / 24|0.708333|
|length|SB3|4|0.0189542|0.0097252|0.0092289|5 / 24|0.208333|
|length|pooled|28|0.0016774|0.0058554|-0.0041780|45279614 / 71663616|0.631835|
|char2_20|HA1|20|0.0091982|-0.0002416|0.0094398|23838 / 124416|0.191599|
|char2_20|BB2|4|-0.0268685|-0.0278011|0.0009327|11 / 24|0.458333|
|char2_20|SB3|4|0.0659960|0.0213216|0.0446744|3 / 24|0.125|
|char2_20|pooled|28|0.0121598|-0.0010982|0.0132580|3766009 / 71663616|0.0525512|

|Pooled excess|Same|Opposite|rv|vr|Omission p range|
|---|---:|---:|---:|---:|---:|
|char2|0.0312191|0.0231169|0.0286456|0.0337926|0.00434871 to 0.0710117|
|length|0.0231738|0.0273518|0.0222754|0.0240722|0.0980868 to 0.820621|
|char2_20|0.0279081|0.0146501|0.0298102|0.0260061|0.0341694 to 0.189712|

## nonadjacent

|Metric|Group|Sheets|Genuine delta|Mean delta|Excess|Upper hits / total|p|
|---|---|---:|---:|---:|---:|---:|---:|
|char2|HA1|12|0.0132156|0.0013748|0.0118408|1 / 288|0.00347222|
|char2|BB2|3|0.0015044|-0.0011261|0.0026305|2 / 6|0.333333|
|char2|SB3|3|0.0104941|-0.0029237|0.0134178|1 / 6|0.166667|
|char2|pooled|18|0.0108101|0.0002416|0.0105686|11 / 10368|0.00106096|
|length|HA1|12|0.0050307|0.0242649|-0.0192342|208 / 288|0.722222|
|length|BB2|3|-0.0124715|-0.0060565|-0.0064149|5 / 6|0.833333|
|length|SB3|3|0.0171417|0.0087582|0.0083835|1 / 6|0.166667|
|length|pooled|18|0.0041322|0.0166269|-0.0124947|7366 / 10368|0.710455|
|char2_20|HA1|12|-0.0038193|-0.0138801|0.0100608|63 / 288|0.21875|
|char2_20|BB2|3|-0.0246776|-0.0193425|-0.0053351|4 / 6|0.666667|
|char2_20|SB3|3|0.0794055|0.0290370|0.0503685|1 / 6|0.166667|
|char2_20|pooled|18|0.0065751|-0.0076377|0.0142128|992 / 10368|0.095679|

|Pooled excess|Same|Opposite|rv|vr|Omission p range|
|---|---:|---:|---:|---:|---:|
|char2|0.0313750|0.0208064|0.0311798|0.0315701|0.000578704 to 0.00636574|
|length|0.0063869|0.0188816|0.0028385|0.0099353|0.422454 to 0.866127|
|char2_20|0.0254773|0.0112645|0.0294037|0.0215509|0.0715664 to 0.265625|
