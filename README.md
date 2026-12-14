# Quantum backflow: a certified universal upper bound

For a free particle on the line with nonnegative momentum, the leftward probability gain over one interval is at most **3.8588519%**. The unmodified version 2 checker certified $U=0.038588519$ using 40 hyperbolic regions and parity. This improves the frozen comparator $0.0725$ by $0.033911481$.

| Measure | Result |
|---|---:|
| Milestone | L3 |
| Raw checker score | 66.947924 |
| Judge points after the L3 cap | 50 |
| Distance above the L4 threshold | $0.000088519$ |
| Gap to the numerical estimate $0.0384506$ | $0.000137919$ |

## Reproduction

From the package root, run `python3 -B verify.py` with Python 3.11 or newer. This standard-library audit checks the manifest, normalized coefficient digest, evidence hashes, grading and coverage. It recomputes the determinant, interpolation and tail inequalities with rational arithmetic from the archived interval entries and band maxima. `shasum -a 256 -c SHA256SUMS` checks the file inventory.

For a fresh integral reconstruction, set `TASK` to the official task directory and use a Python environment containing `python-flint==0.9.0`:

```sh
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
python3 -IB "$TASK/tests/check.py" "$PWD/submission"
```

The fresh run regenerates the quadrature and band data. Timings vary. `check_output.txt` and `trace/checker_verdict.json` contain the same single line from the submission run. The sole judged file is `submission/certificate.json`.

`Proof.md` gives the operator argument and the verification inequalities. `log.md` records the numerical search. To repeat the search separately, create `scratch/` and run `python3 -B search.py` with NumPy, SciPy, CVXPY and Clarabel. Its output is a candidate in `scratch/`; the frozen coefficients are the reproducible input for certification.
