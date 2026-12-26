"""Run the high-acceleration calibration. See README.md for inputs and units.

python -B run.py DIRECTORY_WITH_TWO_ARCHIVES OUTPUT_DIRECTORY
All computation is local. dainuofei, with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import platform
from pathlib import Path

import astropy
import matplotlib
import numpy
import scipy

import catalog
import controls
import depth
import error_bound
import figure
import inject
import observed
import photometry
import projection
import recount
import scale


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    versions = {pkg.__name__: pkg.__version__ for pkg in (numpy, scipy, astropy, matplotlib)}
    catalog.dump(out, "versions", dict(python=platform.python_version(), **versions))
    print("Reading both catalogues...", flush=True)
    main_table, shift = catalog.census(args.data, out)
    p, obs = observed.analysis(main_table, shift, out)
    print("Measurement and bootstrap done. Calculating reference distributions...", flush=True)
    predictions = projection.predictions(obs, out)
    for r in predictions:
        if r["model"] == "thermal":
            print(
                r["bin_au"],
                "tests",
                r["tests"],
                "median",
                r["median_result"],
                "tail",
                r["f12_result"],
                flush=True,
            )
    print("Injecting and selecting synthetic pairs...", flush=True)
    _, simulated = inject.inject(p, out)
    scale.invert(p, predictions, out)
    depth.depth(p, predictions, out)
    error_bound.run(p, out)
    photometry.diagnostic(p, simulated, out)
    print("Checking controls and making figure...", flush=True)
    controls.controls(p, predictions, out)
    figure.plot(out)
    print("Re-reading the two files independently...", flush=True)
    recount.run(args.data, out)
    print("Done.", flush=True)


if __name__ == "__main__":
    main()
