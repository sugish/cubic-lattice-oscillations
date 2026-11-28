# Reproducing the finite checks

Run these commands in the root of the clone. The Python commands use assertions, so run them with optimization disabled. The infinite oscillation statements have [analytic proofs](factorial-oscillation-rate.md).

## Exact lattice computations

```sh
python -B verify.py
```

This uses the Python standard library. For each field the program compares an integer-matrix calculation of the lattice index with its predicted prime exponents at every cutoff from 1 to 256 and at 4096 and 8192. Each of the 17 weight choices gives one comparison per cutoff, for **8,772 exact comparisons** in all. Only the decimal values printed for two sample cutoffs use floating point. The assertions compare exponents as integers or rational numbers. [Finite-check code](weight_replay.py)

## Interval computations

With `uv`, run the extended check with a pinned Python and Arb binding.

```sh
uv run --no-project --python 3.13.15 --with python-flint==0.9.0 python -B verify.py --extended
```

For an existing Python environment, install `python-flint==0.9.0` there and run `python -B verify.py --extended`. The extended run includes the exact checks above and the following calculations.

| Calculation | Expected result |
|---|---|
| Factorial linear coefficient by a folded Mellin integral and an Epstein-zeta series | For each field, the independently evaluated intervals for the linear coefficient and its two components overlap. Both enclosures for the coefficient are within $10^{-17}$ of $-1.91042113365394271$ for discriminant $-23$ and $-1.78302610561450235$ for $-31$. |
| First negative centered factorial value for discriminant $-23$ | The normalized error is positive through 584 and negative at 585. |
| Central values of the depleted weight-one $L$-functions | Approximately $0.1377472442414$ for $-23$ and $0.1786405137011$ for $-31$. |
| Small-shift variance contribution from a conjugate pair of simple zeros | Greater than $1.1037713778$ for $-23$ and $1.4076882124$ for $-31$. |
| Finite mixed moment for $-23$ | At heights 400, 1,000 and 2,000 the numbers of positive ordinates are 602, 1,794 and 4,030. At 2,000 the real and imaginary interval midpoints round to 4,340.229 and $-3.442$, each with interval radius below 0.0015. |

The mixed moment uses the bundled zero table after checking its SHA-256; it then evaluates the Riemann zeta function over the enclosed ordinates through height 2,000. The certificate, checks of its provenance and the full partial-variance calculation are described in the [zero-table notes](index-partial-variance.md).

## Additional checks

- To rebuild the three Lean lemmas, install the Lean toolchain specified in [lean-toolchain](lean-toolchain). Run `lake exe cache get Mathlib.Analysis.Real.Sqrt Mathlib.Topology.Algebra.Monoid` followed by `lake build`. The mathematical input to the formal result is the arbitrarily large square-root excursions hypothesis in [WeightObstruction.lean](WeightObstruction.lean).
- To recompute the partial variance using all 255,148 zero intervals through height 80,000, run `uv run --no-project --python 3.13.15 --with python-flint==0.9.0 python -B index_partial_variance.py --height 80000`. This optional calculation tests $0.81345209<V(80000)<0.81345233$.
- The original scaled-embedding and finite-group experiments use Node.js. Run `python -B check_pilot.py` and `node finite/check.cjs` with `node` on the executable path. The published finite-group relations and their meaning are in the [finite-group notes](finite/README.md).
- Further checks, including the 602-zero count reconstructed from the theta series, are listed in the [factorial-lattice replay guide](index-reproduction.md). For scripts that import NumPy, the tested package pair is `python-flint==0.9.0` and `numpy==2.5.5`.
