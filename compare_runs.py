"""Compare the final fields and time series of two runs, e.g. CPU and GPU.

Usage: python3 compare_runs.py RUN_DIR_1 RUN_DIR_2
"""
import sys
from pathlib import Path

import numpy as np


def relative_difference(a, b):
    """Root-mean-square difference of a and b, relative to a."""
    return np.linalg.norm(a - b) / np.linalg.norm(a)


run1, run2 = Path(sys.argv[1]), Path(sys.argv[2])

# final photon and exciton fields
for name in ("psiC.bin", "psiX.bin"):
    field1 = np.fromfile(run1 / "final" / name, dtype=np.complex128)
    field2 = np.fromfile(run2 / "final" / name, dtype=np.complex128)
    print(f"final/{name}: relative difference {relative_difference(field1, field2):.2e}")

# particle numbers and central densities over time
series1 = np.loadtxt(run1 / "dyn" / "timeseries.txt")
series2 = np.loadtxt(run2 / "dyn" / "timeseries.txt")
for column, name in enumerate(("N_C", "N_X", "|psiC(0)|^2", "|psiX(0)|^2"), start=1):
    difference = relative_difference(series1[:, column], series2[:, column])
    print(f"timeseries {name}: relative difference {difference:.2e}")
