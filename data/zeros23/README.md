# Zero intervals for the discriminant −23 weight-one form

The [table](certified23-f-80000.json) contains 255,148 positive ordinates of the zeros of the weight-one form with Fourier expansion $\eta(z)\eta(23z)$. Each decimal center represents a closed interval of radius `4.1e-9`. Its byte length is 4,655,156 and its SHA-256 is `cc96ef80d543c04e1ead57433436943b120458ad4377ec5949fa57f2561f0a67`. These intervals are inputs to the finite variance and mixed-moment computations.

## Replay

Run these commands from the repository root. The first uses only Python's standard library. It verifies the recorded hashes, order, separation and count and compares the first 118,748 entries with the archived table through height 40,000.

~~~sh
python data/zeros23/replay.py
~~~

To check the analytic error budget and the Fourier coefficients, or to recompute the 602 sign intervals and the winding number up to height 400, use the pinned interval library. The original computations used NumPy 2.5.5 and python-flint 0.9.0.

~~~sh
uv run --no-project --with python-flint==0.9.0 --with numpy==2.5.5 python -B data/zeros23/generator/extend80.py f --preflight
uv run --no-project --with python-flint==0.9.0 --with numpy==2.5.5 python -B data/zeros23/generator/audit_coefficients80.py
uv run --no-project --with python-flint==0.9.0 --with numpy==2.5.5 python -B index_ingham.py
~~~

Use the stored intervals to recompute the cumulative variance through one of the cutoffs 400, 10,000, 40,000 or 80,000. The mixed-moment script separately adds the first 602, 1,794 and 4,030 terms at heights 400, 1,000 and 2,000.

~~~sh
uv run --no-project --with python-flint==0.9.0 python -B index_partial_variance.py --height 400
uv run --no-project --with python-flint==0.9.0 python -B factorial_zero_moment.py
~~~

For a full regeneration, give the following command a new output directory. It reruns every sign check and the independent winding count, then compares the resulting 255,148 root neighborhoods to the published intervals. The original generation took about 45 minutes and reached about 1.36 GB peak working set on Windows. A different platform can produce a different byte digest because the archived driver uses the platform's newline convention and floating-point calculations to propose centers. The final comparison checks that every newly certified inner interval fits within the corresponding published interval.

~~~sh
uv run --no-project --with python-flint==0.9.0 --with numpy==2.5.5 python -B data/zeros23/replay.py --full zeros23-regenerated
~~~

## Certification

The bounds on rotation, aliasing, interpolation and the argument-principle count are derived in [the analytical notes (Japanese)](analytic-bounds.ja.md).

The [height verifier](generator/race-three-high/height.py) forms a rotated Mellin integral of the difference of the two binary theta series. On the critical line the rotation multiplies the completed function by a positive real factor. For the height-80,000 run the verifier used 300-bit ball arithmetic, trapezoidal spacing `1/52000`, rotation `pi/2 - 1/640`, and a split DFT of length `2^23`. The sum of the Fourier truncation, integration tails and aliasing errors is bounded before root interpolation. The [recorded parameters](generator/parameters23-f-80000.json) include the bounds on the critical-line and horizontal evaluations.

Floating-point samples propose centers. Interval evaluations at each decimal center plus and minus `4.0e-9` certify opposite signs using the centered 176-point interpolation remainder. The 140th-degree horizontal Taylor expansion and the argument principle give the number of positive zeros through height 80,000 with multiplicity. Its agreement with the count of disjoint sign intervals gives simplicity and completeness in this finite range. The code computes this winding count independently of the list of proposed centers. The archived [generation log](generation.txt) records that both counts were 255,148. A [separate endpoint-check record](modular-signs23-f-40000-80000.json) covers the 136,400 entries above height 40,000. The [coefficient replay](generator/audit_coefficients80.py) compares the theta coefficients against the Euler pentagonal expansion of the eta product through degree 112,357.

## Provenance

The table and the frozen generator inputs come from the authors' earlier discriminant −23 prime-race calculations. The two height-40,000 prefix files also appear in the earlier public repository at commit `04554679bbce45ecd6599b4fa252bc47ac5900fd`, in the members `repo/research-ultra-1643/parent/certified23-f-40000.json` and `repo/research-ultra-1643/parent/certified23-chi-40000.json`. The archived generator checks both prefix hashes at startup. The new project distributes the full height-80,000 form table directly. [Pinned earlier archive](https://github.com/sugish/prime-race-23-83/blob/04554679bbce45ecd6599b4fa252bc47ac5900fd/replay/bulk-data.zip)

| Input | SHA-256 |
|---|---|
| Earlier public ZIP | `1dc80308086627255f8444a42aa5769da4479730c2675d0d2294f48f815f1c68` |
| [Form prefix through 40,000](generator/certified23-f-40000.json) | `1d3a51daebf01a91f1b50e68d2edf65f9066db99a5ba1489fcbcd886d486f35b` |
| [Quadratic prefix through 40,000](generator/certified23-chi-40000.json) | `76018edc39675f9cf9a6a77e1240e492dcbd66a2b238d02bb8ebe5d86557af47` |
| [Base integral and winding verifier](generator/race-three-high/height.py) | `04b06bf25c1faa557c2a507d79226bca9d5ab25ed6bd27ade2b58d0c5d834d9a` |
| [Split DFT driver](generator/generator40.py) | `a5dca7e50465ed1f3f90a0c557032b4410412667f7f00f6444ba36e41f9f7914` |
| [Height-80,000 driver](generator/extend80.py) | `104fe85a5f8c2f2047cb37640cf07031e1eed2baab227402e7688185f850fb02` |
