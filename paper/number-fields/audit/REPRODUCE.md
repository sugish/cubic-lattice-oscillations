# Reproducing Section 6

Use Python 3.13 and python-flint 0.9.0 with assertions enabled. Run in the folder containing the manuscript and the `audit` directory. No downloaded data or inputs from the previous repository are required. Keep the three scripts together.

```sh
uv run --no-project --python 3.13 --with python-flint==0.9.0 python -B audit/check_finite.py
uv run --no-project --python 3.13 --with python-flint==0.9.0 python -B audit/check_four_fields.py
uv run --no-project --python 3.13 --with python-flint==0.9.0 python -B audit/check_gaussian.py
```

The scripts were tested with Python 3.13.15. With the package installed, invoking the three scripts directly with `python -B` gives the same checks. Each exits with status zero on success. The point of comparison is the enclosure or the sign, not the number of digits printed by FLINT.

## Table 1. Lattice index

[check_finite.py](check_finite.py) uses integer Smith forms and Arb at 640 bits. It never counts polynomial roots modulo a prime. For each $j$, remove the $q$-part of $j$ to get $m_j$. In the power basis take the rows of $m_j$ times the identity together with the coordinates of $J_j,\alpha J_j,\alpha^2J_j$ reduced modulo the first three rows. The product of the three Smith factors is the ideal norm. Accumulate its logarithm minus $\log m_j+c_{K,S}$. The local identity justifying this procedure is in Section 6.

| $q$ | $c_{K,S}$ (approx.) | First negative $N$ | $e(N-1)$ | $e(N)$ |
|---|---:|---:|---:|---:|
| 23 | −1.91042113365394271221 | 585 | 2.40490970245407 | −0.44684309868974 |
| 31 | −1.78302610561450235357 | 8995 | 5.07212356102655 | −2.24927447974359 |

Every $1\le n<N$ is strictly positive in both cases, with the least positive error in the range at $n=1$. There are 9,580 indices including both endpoints. The script also checks the two six-decimal roundings on each row.

For the centers the inputs are the two classes of positive forms up to inversion with discriminant $-q$, their theta transformations and the splitting types of $S_3$. The two coefficient sequences use half the signed representation numbers of the principal form and one nonprincipal form. Their difference gives the standard Artin coefficients, and their sum with multiplicities 1 and 2 gives those of the quadratic resolvent. See the [original verification guide](https://github.com/sugish/cubic-lattice-oscillations/blob/5d6b35f3547364d2855a13f9716dad0f672fc952/REPRODUCE.md) for the reference calculation. The new script uses an incomplete gamma recurrence, explicit tails beyond 128 and explicit bounds for unused powers of 2 and 3. The two methods share the mathematical identities and interval library.

## Table 2. Full factorial

[check_four_fields.py](check_four_fields.py) uses all residue degrees, including the ramified primes. The normalization is $F_K(n)-n\log n+A n$ with $A=1+\gamma_K-\gamma$. The script computes $A$ from deflated Hurwitz zeta series for the quadratic fields. For $X^3-2$, it forms the Artin coefficients from the splitting degrees, uses the folded Mellin integral and imports the integration kernels from [check_finite.py](check_finite.py). At 384 bits it tests all seven signs in each row against Tables 1.1–1.2, printed pages 12–13, of [Lamoureux (2014)](https://digitalcommons.lib.uconn.edu/dissertations/412/).

| Field | $A$ (approx.) | Signs at $n=10^5,2\cdot 10^5,\ldots,7\cdot 10^5$ |
|---|---:|---|
| $\mathbb Q(i)$ | 1.24560958477731417239 | `++++-+-` |
| $\mathbb Q(\sqrt2)$ | 1.63211496603984832603 | `-+-+--+` |
| $\mathbb Q(\sqrt{10})$ | 1.05842523440550401567 | `-+----+` |
| $\mathbb Q(\sqrt[3]{2})$ | 1.43168771335041281292 | `---+++-` |

Each of the 28 absolute errors exceeds 41. The short constants tested in the script perturb the errors by less than 0.201 throughout. The comparison concerns signs. A truncated center need not reproduce the exact magnitude.

[check_gaussian.py](check_gaussian.py) uses 160 bits and a separate center formula for the first row,
$$
 A=1+\gamma+\log(2\pi)-2\log\big(\Gamma(1/4)/\Gamma(3/4)\big).
$$
It gives $-41.328856837348085$ at 700,000 to the precision shown, compared with $-41.325200957$ using 1.24560959. These seven checks overlap Table 2. They are not additional sampling points.

No finite computation is used to infer the oscillation theorems. The analytic argument occupies Sections 2–5 of the manuscript.
