CC BY 4.0. Scripts and derived scores only. Images remain with the linked sources.
Python 3 with NumPy, Pillow, requests and curl. Run python verify.py for archived results.
Run python bluecheck531.py for the blue comparison. Blank blue scores mean the contrast was undefined. Columns give scan pair, 4r, 6r, 20r, their mean, other A recto mean, other A recto count and total side coverage. plan531.txt records selection before reading blue scores.
To rebuild in a copy, run from the root
python bundle521/fetch.py combined521 bundle521/sources.csv
python bundle521/fetch.py combined521 bundle521/extra.csv
Then run python fetch.py inside each of tiles522, y528 and d528.
Run python run.py inside each of check530, green531, audit531 and blue531. Run python verify.py inside audit531 for extra histogram checks.
At root repeat python verify.py and python bluecheck531.py. Extra output files from rebuilding are not needed.
