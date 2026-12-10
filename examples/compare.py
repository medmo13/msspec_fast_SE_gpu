"""Compare two scans written by run_example.py. Usage: python compare.py a.csv b.csv
Prints the largest pointwise difference divided by the peak of b,
and the relative L2 difference of peak-normalised scans."""
import sys
import csv
import numpy as np

def load_scan(path):
    with open(path) as f:
        rows = list(csv.reader(f))[1:]
    return np.array([[float(x) for x in row] for row in rows])

a, b = load_scan(sys.argv[1]), load_scan(sys.argv[2])
assert np.allclose(a[:, 0], b[:, 0]), 'different theta grids'
pk = np.abs(b[:, 1]).max()
print(f'max|a-b|/peak(b) = {np.abs(a[:, 1] - b[:, 1]).max() / pk:.3e}')
pa, pb = a[:, 1] / a[:, 1].max(), b[:, 1] / b[:, 1].max()
print(f'relative L2 of peak-normalised scans = {np.linalg.norm(pa - pb) / np.linalg.norm(pb):.3e}')
