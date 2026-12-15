# Reproducing the finite checks

## General number fields, 15 December 2026

The [general preprint](paper/number-fields/manuscript.pdf) has two tables in Section 6. [Run the three scripts individually](paper/number-fields/audit/REPRODUCE.md) or use the extended command below from the repository root. This also runs the original checks.

~~~sh
uv run --no-project --python 3.13.15 --with python-flint==0.9.0 python -B verify.py --extended
~~~

Table 1 recomputes the centers and all 9,580 lattice errors by Smith forms. Table 2 uses the full factorial to reproduce 28 signs from Lamoureux's tables. The independent Gaussian center calculation checks seven of those same signs. The expected final line is `Passed the extended finite checks.` The [analytic review](paper/number-fields/audit/ANALYTIC-REVIEW.md) covers the infinite sequences separately. To rebuild the general paper, run `tectonic paper/number-fields/manuscript.tex`.

## Two cubic fields, 1 December 2026

Run these commands in the root of the clone. The Python commands use assertions, so run them with optimization disabled. The [factorial lattice paper](paper/factorial-oscillations.pdf) proves Theorem 1.1 and lists the finite checks in Section 6. To rebuild it with Tectonic, run `tectonic paper/factorial-oscillations.tex` from the root, keeping both LaTeX source files in the same directory. [Japanese proof](factorial-oscillation-rate.md).

## Exact lattice computations

```sh
python -B verify.py
```

Both checks use the Python standard library.

### First negative centered factorial indices

The quantity tested is $E_q(n)=\log(I_n/M_n)-c_qn$, where $I_n$ is the index of the original factorial ideal. The verifier proves $E_q(n)>0$ at every positive integer before the displayed first negative.

| Field discriminant | First negative $N$ | $E_q(N-1)$, rounded | $E_q(N)$, rounded |
|---|---:|---:|---:|
| −23 | 585 | +2.404910 | −0.446843 |
| −31 | 8,995 | +5.072124 | −2.249274 |

To run just this check, use `python -B factorial_first_negative.py`. For each unramified prime $p\le N$, the verifier compares the Fourier coefficient $a(p)$ with the number of roots of the defining cubic modulo $p$, minus one. It then uses the degree-one prime ideal formula $I_n=\prod_{p\ne q} p^{(a(p)+1)v_p(n!)}$. Each power of $p$ dividing $n$ contributes $a(p)\log p$ to the increment of $\log(I_n/M_n)$. The logarithm bounds are obtained by rounding the correctly rounded 50-digit decimal logarithm to a grid of step $10^{-17}$ and allowing one full grid step on either side. All subsequent interval additions and multiplications by integers are exact. The quick run takes the published bounds on $c_q$ as inputs. The extended run checks that both independently computed enclosures for each $c_q$ lie within the interval used here. [Degree-one formula](main-theorem.en.md#reducing-the-lattice-to-a-mellin-transform) · [Published intervals](factorial-oscillation-rate.md) · [Verifier](factorial_first_negative.py)

At each of $q-1,q,q+1,q^2-1,q^2,q^2+1,N-1,N$, the program also computes $I_n$ directly as the gcd of the three-row minors of the six ideal generators and checks the prime product as an integer. It verifies $(q-1)v_q(n!)=n-s_q(n)$, where $s_q(n)$ is the base-$q$ digit sum. [Cubic matrix at −23](index_lcm.py) · [Cubic matrix at −31](index_second_field.py)

### Weighted sums for the least-common-multiple lattice

For each field the program compares an integer-matrix calculation of the lattice index with its predicted prime exponents at every cutoff from 1 to 256 and at 4096 and 8192. Each of the 17 weight choices gives one comparison per cutoff, for **8,772 exact comparisons** in all. Only the decimal values printed for two sample cutoffs use floating point. The assertions compare exponents as integers or rational numbers. [Finite-check code](weight_replay.py)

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
