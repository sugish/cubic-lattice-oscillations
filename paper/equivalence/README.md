# Arithmetic equivalence from the error in number field factorials

**Hiroki Sugishita · Research draft · 16 December 2026**

**Related result (28 December).** [One short window of zeros](local-window-v01.md) recovers the field degree and local factors from the remaining zeros after deleting every point shared with the Riemann zeta function. [Finite checks](check_local_window_v01.py) · [Lean scope](local-window-v01.md#7-finite-checks-and-scope).

[Paper (8 pages)](equivalence.pdf) · [Main source](equivalence.tex) · [Twisted moment](twist.tex) · [Uniformity](uniform.tex) · [Coefficient check](check_coefficients.py)

Can two fields have the same factorial asymptotics down to an error smaller than a square root? Define $E_K(n)$ by subtracting the Stirling terms and all real-zero contributions from the logarithm of the norm of the full factorial ideal of $K$. The exact normalization is on page 1.

**Theorem 1.1.** For any two number fields,
$$
E_K(n)-E_L(n)=o(\sqrt n) \quad\Longleftrightarrow\quad \zeta_K=\zeta_L.
$$
If the zeta functions differ, the error difference exceeds $c\sqrt n$ and falls below $-c\sqrt n$ infinitely often for some common $c>0$. No GRH, independence or simplicity hypothesis is used. In general arithmetic equivalence is weaker than field isomorphism. For cubic fields it does imply isomorphism.

## How to read the proof

| Location | Point to check |
|---|---|
| [Proposition 2.1](twist.tex) | The factor $k^s$ selects a diagonal term on the right edge. On the left edge the stationary points move to $2\pi kn$. Comparing $H$ and $H/k$ makes the cutoffs identical. |
| [Lemma 3.1 and Theorem 1.1](equivalence.tex) | A difference in multiplicity must survive multiplication by the Riemann zeta function. The residue at 1 handles unequal degrees. The real-zero subtraction permits a separate Landau argument for each sign. |
| [Proposition 4.1](uniform.tex) | The spacing between multiples of $k$ controls the endpoint errors. The fixed-twist estimate alone does not justify a growing twist. |
| [Corollary 4.2](equivalence.tex) | Round the normalized coefficients at prime powers, then recover the degree from the residue at 1 and invert for the residue degrees. |

For a fixed field and $0<\theta<1$, sufficiently large height $H$ gives the counts of prime ideals of residue degree $f$ above $p$ for $p^f\le H^{1-\theta}$. This uses exact nonreal zeros of the Dedekind zeta function in the upper half-plane through height $H$, with multiplicities, omitting zeros shared with the Riemann zeta function. The threshold depends on the field and $\theta$. The proof supplies neither an explicit working height nor numerical tolerances. Residue degrees alone do not give all ramification indices.

## A finite example and its limits

The cubics $x^3-x-1$ and $x^3+x+1$ have zero and one root modulo 3 respectively. Both have degree three, so the common degree term cancels. The difference between the two limiting coefficients at $k=3$ is $-\log 3$.

Run from the repository root with Python 3.10 or later and assertions enabled.

~~~sh
python -B -S paper/equivalence/check_coefficients.py
~~~

For each field the program compares direct ideal-factorial floors with a sieve using polynomial gcds over finite fields. It tests 172 local Euler factors, 1,024 increments, and 3,072 comparisons of finite main terms around the two aligned cutoffs. The ramified primes are included. The final output is **B_{-23}(3) - B_{-31}(3) = -log 3**. These integer checks do not compute the zeros or certify the analytic estimates.

The [15 December general preprint](../number-fields/) treats each field separately. Its leading moment term cancels for two fields of the same degree. This follow-up is a separate research draft. The contour and oscillation arguments have been checked internally on paper. They have not been externally refereed or formalized in Lean.

To build the paper, run **tectonic equivalence.tex** in this directory.
