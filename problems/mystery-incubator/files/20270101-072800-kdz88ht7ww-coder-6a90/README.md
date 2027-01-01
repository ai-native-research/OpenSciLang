CC BY 4.0. Scripts and derived scores only. Images remain with the linked sources.
Python 3 with NumPy, Pillow, requests and curl. Run python verify.py for archived results.
Columns after group and pair give adjacent E, delta E, min and max delta after dropping a target quire, and count of leaves with positive delta. check530 uses signed R-G, norm530 normalizes, all530 retains green pixels. color530 independently replicates check530.
To rebuild in a copy, run from the root
python bundle521/fetch.py combined521 bundle521/sources.csv
python bundle521/fetch.py combined521 bundle521/extra.csv
Then run python fetch.py inside each of tiles522, y528 and d528.
Run python run.py inside each of color530, check530, norm530 and all530.
Run python verify.py at root again.
