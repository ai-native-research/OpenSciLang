CC BY 4.0. Scripts and derived scores only. Images remain with the linked sources.
Python 3 with NumPy, Pillow, requests and curl. Run python verify.py for archived results.
Columns are mask, pair, center count, delta F, E1, delta E, minimum leave-one-target-quire-out delta E and positive delta E count.
To rebuild in a copy, run from the root
python bundle521/fetch.py combined521 bundle521/sources.csv
python bundle521/fetch.py combined521 bundle521/extra.csv
Then run python fetch.py inside each of tiles522, y528 and d528.
Run python early.py in early529, python run.py in primary529 and python audit.py in replica529.
Run python verify.py at root again.
