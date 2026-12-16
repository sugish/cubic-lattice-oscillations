# Two-sided oscillations of number field factorials

**How far above and below Stirling's approximation must a number field factorial go?** For any fixed number field of degree $d>1$, subtract the real-zero terms in (1.1) from the error in the logarithmic norm. On the scale $\sqrt n\log\log\log n$, the limsup is at least $(d-1)/2$ and the liminf is at most $-(d-1)/2$. No zero hypothesis is needed for the corrected result. In the six examples on page 9 no subtraction is needed.

Hiroki Sugishita, *Two-sided oscillations in Stirling's formula for number field factorials*, 15 December 2026. [General preprint (PDF)](paper/number-fields/manuscript.pdf) · [Source](paper/number-fields/manuscript.tex) · [Proof checks](paper/number-fields/audit/ANALYTIC-REVIEW.md) · [Numerical checks](paper/number-fields/audit/REPRODUCE.md)

Theorem 1.2 gives ordered pairs of nearby opposite excursions under the additional zero condition (1.2). Proposition 5.1 transfers the bounds to a lattice that selects degree-one prime ideals and determines the leading correction. [Guide to the results](paper/number-fields/)

## Can two fields have nearly identical factorial errors?

The [16 December follow-up draft](paper/equivalence/equivalence.pdf) compares the corrected errors of two number fields. Their difference is $o(\sqrt n)$ exactly when their Dedekind zeta functions agree. Otherwise it exceeds a positive multiple of $\sqrt n$ in each direction infinitely often. The argument is unconditional and allows unequal degrees.

For the two original cubic fields, the prime 3 distinguishes them. Comparing twisted moments at heights $H$ and $H/3$ isolates a difference of $-\log 3$ in the limit. A separate uniform estimate recovers residue-degree counts from sufficiently high, exact zero data. No explicit starting height is given.

[Proof and scope](paper/equivalence/) · [Two-height calculation](paper/equivalence/twist.tex) · [Uniform estimate](paper/equivalence/uniform.tex) · [Finite coefficient checks](paper/equivalence/check_coefficients.py)

## The original two cubic fields

The [1 December two-field preprint](paper/factorial-oscillations.pdf) has [Zenodo DOI 10.5281/zenodo.24746133](https://doi.org/10.5281/zenodo.24746133). Use the [15 December permalink](https://github.com/sugish/cubic-lattice-oscillations/blob/dc7e3b3ecba8d409d6a85cd836f0718eec6c8f79/paper/number-fields/manuscript.pdf) for the general results.

When does the logarithmic index of a factorial lattice first fall below its main term? In these two cubic fields the error stays positive up to the integer just before each crossing.

| Field discriminant | Last positive error before the crossing | First negative error |
|---|---:|---:|
| −23 | $n=584$, +2.404910 | $n=585$, −0.446843 |
| −31 | $n=8{,}994$, +5.072124 | $n=8{,}995$, −2.249274 |

The errors are rounded to six decimal places. From the repository root, run `python -B factorial_first_negative.py` to check the sign at every positive integer through each crossing using the published intervals for the centering constants. [Finite check and inputs](REPRODUCE.md#first-negative-centered-factorial-indices)

How large do the later excursions get? In each field, for every fixed $0<b<1$, the error exceeds $b\sqrt n\log\log\log n$ infinitely often and falls below $-b\sqrt n\log\log\log n$ infinitely often. The proof is unconditional. [Factorial lattice theorem](main-theorem.en.md)

A second theorem studies a lattice built from least common multiples. With damping exponent $h=0$, its weighted sum divided by $\sqrt n$ tends to a negative constant. For every fixed $h>0$, that ratio takes arbitrarily large positive and negative values. Both conclusions hold unconditionally in each field. [Weight theorem](weights.en.md#unconditional-sign-and-oscillation)

| Result | Proof or computation | Version to cite |
|---|---|---|
| General number fields, corrected factorial error and degree-one lattice | [Paper and checks](paper/number-fields/) | [15 December preprint, Theorems 1.1–1.2 and Proposition 5.1](https://github.com/sugish/cubic-lattice-oscillations/blob/dc7e3b3ecba8d409d6a85cd836f0718eec6c8f79/paper/number-fields/manuscript.pdf) |
| Factorial lattice, both signs infinitely often | [Paper](paper/factorial-oscillations.pdf) · [Web proof](main-theorem.en.md) | [December 1 manuscript, Theorem 1.1](https://github.com/sugish/cubic-lattice-oscillations/blob/5cc37db1061ab7b58b48252406f54478c6d8aff5/paper/factorial-oscillations.pdf) |
| Least-common-multiple lattice, change of sign behavior under damping | [Weight theorem and proof](weights.en.md#unconditional-sign-and-oscillation) | [v0.1, weight theorem](https://github.com/sugish/cubic-lattice-oscillations/blob/v0.1/weights.en.md) |
| First negative factorial indices, 585 and 8,995 | [Finite interval check and centering inputs](REPRODUCE.md#first-negative-centered-factorial-indices) | [c83a13a, verification](https://github.com/sugish/cubic-lattice-oscillations/blob/c83a13a23862af61a1a5861ed862218125be4c0b/REPRODUCE.md#first-negative-centered-factorial-indices) |
| Nearby positive then negative excursions at −23, assuming GRH for its Artin $L$-function | [Gap bound and proof](main-theorem.en.md#ordered-excursions-for-the-factorial-lattice) | [c83a13a, corollary](https://github.com/sugish/cubic-lattice-oscillations/blob/c83a13a23862af61a1a5861ed862218125be4c0b/main-theorem.en.md#ordered-excursions-for-the-factorial-lattice) |

[Research contribution](#research-contribution) · [Reproduce the calculations](REPRODUCE.md) · [Questions for independent review](#questions-for-independent-review)

## Research contribution

The floor weight in the factorial can cancel poles that drive prime-ideal oscillations. Over the rationals the cancellation is complete. In higher degree a discrete first moment at Dedekind zeta zeros recovers the original factorial sum with a minus sign, leaving the coefficient $d-1$. The general preprint uses this identity to quantify both signs. Corollary 5.3 gives infinite oscillation for all four fields in [Lamoureux's Tables 1.1–1.2](https://digitalcommons.lib.uconn.edu/dissertations/412/).

Lamoureux connected the asymptotics of number-field factorials to zeros of the Dedekind zeta function. Diaz and Normanyo obtained explicit main terms for a class of ideal-valued factorials. On the prime-counting side, Kisilevsky and Rubinstein bounded the magnitude of discrepancies for Chebotarev sets, and Ng computed conditional prime-race densities for these very two cubic fields. [Lamoureux](https://digitalcommons.lib.uconn.edu/dissertations/412/) · [Diaz–Normanyo](https://arxiv.org/abs/2603.13720) · [Kisilevsky–Rubinstein, Theorem 1](https://arxiv.org/abs/1112.4945) · [Ng, §5.4.4](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=105)

Here the lattice index isolates the contribution of unramified prime ideals of residue degree one. This identifies an error term that can be computed from integer minors and studied through the values of $\zeta$ at zeros of the field's Artin $L$-function. Adapting the discrete-moment method of Li and a stationary-phase estimate of Gonek gives the two-sided bound above with normalized coefficient at least one, unconditionally in each field. [Index identity and oscillation proof](main-theorem.en.md) · [Li](https://doi.org/10.4153/S0008414X20000577) · [Gonek](https://people.math.rochester.edu/faculty/gonek/papers/5-MVZDrvs.pdf)

The damping result follows from exact cancellation at $h=0$ and a two-sided oscillation bound for every fixed $h>0$. [Comparison with Ng's prime-counting statistic](weight-literature.md)

## The factorial lattice

Let $\alpha$ be a root of $x^3-x-1$ for $q=23$, or of $x^3+x+1$ for $q=31$. In the ring of integers $R=\mathbb Z[\alpha]$, put $M_n=n!/q^{v_q(n!)}$ and $J_n=\prod_{j=0}^{n-1}(\alpha-j)$. The lattice is the ideal $M_nR+J_nR$. Its index can be computed by integer minors, without tabulating roots modulo primes. Write $D_n=\log[R:M_nR+J_nR]-\log M_n$.

For **every** $0<b<1$, each of the following inequalities holds for infinitely many positive integers $n$:

$$
D_n-c_qn>b\sqrt n\,\log\log\log n,\qquad
D_n-c_qn<-b\sqrt n\,\log\log\log n.
$$

The centering coefficients in the opening example are $c_{23}\approx-1.91042113365394271$ and $c_{31}\approx-1.78302610561450235$. Two interval computations enclose each coefficient. [Centering intervals and replay](REPRODUCE.md#interval-computations)

If a zero of the Artin $L$-function to the right of the critical line contributes an uncancelled pole, that pole forces the two-sided oscillation. If all such poles cancel, a mixed first moment of $\zeta(\rho)$ over Artin zeros on the critical line supplies the bound. The coefficient 1 is a lower bound for the normalized positive and negative amplitudes. Its optimality is open. [Proof in English](main-theorem.en.md) · [Full derivation and constants (Japanese)](factorial-oscillation-rate.md) · [Mixed first moment](factorial-zero-moment.md)

For discriminant $-23$, assume GRH for this field's Artin $L$-function. For any fixed $0<b,\theta<1$ there are pairs $n_+<n_-$ where the centered index exceeds $b\sqrt{n_+}\log_3 n_+$ and then falls below $-b\sqrt{n_-}\log_3 n_-$. As $n_+\to\infty$, their gap satisfies $n_--n_+\ll_{b,\theta} n_+/(\log\log n_+)^\theta$. [Conditional corollary for the factorial index](main-theorem.en.md#ordered-excursions-for-the-factorial-lattice)

## What changes when the theta coefficients are damped?

For the least-common-multiple lattice, write $P(x)$ for its logarithmic index relative to the modulus. Let $a(d)$ be the coefficients of the standard Artin $L$-function $L^*$ with the ramified Euler factor removed. The weighted sum is

$$
S_h(x)=\sum_{d\le x}a(d)d^{-h}P(x/d).
$$

At $h=0$ we have $S_0(n)/\sqrt n\to -L^*(1/2)<0$. For every fixed $h>0$, the two-sided oscillation has the same triple-logarithmic lower bound as the centered factorial index above.

Assuming GRH for the individual Artin $L$-function, the set where $S_h(n)>0$ has positive lower logarithmic density for each fixed $h>0$. Yet as $h$ tends to zero its upper logarithmic density is $O_{A,q}(h^A)$ for every fixed $A>0$. No linear independence of zero ordinates is assumed. The unweighted bound $P(n)=O_{\varepsilon,q}(n^{1/2+\varepsilon})$ for every $\varepsilon>0$ remains equivalent to that individual GRH. [Weight theorem in English](weights.en.md) · [Proof of the frequency bounds](weight-shift-distribution.md) · [Unweighted equivalence](index-inversion.md)

<a id="verify-the-release"></a>

## Reproduce the finite checks

For the general preprint, [three standalone scripts](paper/number-fields/audit/REPRODUCE.md) check the two tables in Section 6. The Smith-form calculation checks 9,580 lattice indices without counting polynomial roots. The full factorial calculation checks 28 signs in four fields. Both tables and a separate Gaussian check run with `python -B verify.py --extended` after installing `python-flint==0.9.0`.

From the repository root, with Python 3 and its standard library:

~~~sh
python -B verify.py
~~~

The quick replay checks every factorial error through the first negative value in each field and compares the original ideal indices with the prime product at eight cutoffs per field. For the least-common-multiple lattice it checks 17 weights at 258 cutoffs in each field, giving **8,772 exact comparisons**. The extended replay recomputes the centering constants, low zeros and mixed first moment using interval arithmetic. The oscillation theorems have written proofs. The Lean file proves three finite-sum and limit lemmas, including an obstruction to a uniform square-root bound as weights converge to the unit mass at 1, given the established excursions of $P$. [Verification commands and dependencies](REPRODUCE.md) · [Lean source](WeightObstruction.lean)

## Earlier calculations

The derivation of the factorial index at −23 and the initial theta-lift experiments are kept under their original filenames. The finite unitary group calculations later developed into a separate project. [Index derivation](INDEX.md) · [Theta-lift experiments](RESULTS.md) · [Early finite unitary example](finite/README.md) · [Current finite unitary project](https://github.com/sugish/finite-unitary-theta-stability) · [Comparison with upstream Lean hypotheses](upstream.md)

## Questions for independent review

For the [general preprint](paper/number-fields/manuscript.pdf), does the contour identity (2.2) retain the stated bound for the imaginary part in the presence of common zeros, and does the single translation in Section 4 give both strict inequalities for the same pair of integers? [Reconstruction of the proof](paper/number-fields/audit/ANALYTIC-REVIEW.md)

Two notes from this project reconstruct the analytic steps from their inputs. The first derives the real main terms and the power saving in the imaginary parts of the mixed moments. The second traces the signs from a nonnegative smoothing kernel to individual integers, including the order of limits for fixed $h>0$. Both identify where they use existing analytic results. [Mixed-moment check](review-mixed-moment.md) · [Passage to integers](review-unsmoothing.md)

External expert review is open. References to earlier proofs of these bounds would help establish priority. We particularly welcome checks of these three steps.

1. The ramified-prime correction in the passage from the lattice to the primitive logarithmic derivative. [Factorial lattice proof](main-theorem.en.md)
2. The sign of the linear term in the mixed moment and the error bound for its imaginary part. [Contour calculation](factorial-zero-moment.md)
3. The uniform tail estimate when zero phases are approximated simultaneously, and the step from the smoothed sum back to integer indices. [Oscillation argument](factorial-oscillation-rate.md)

Please include the equation or command and the release tag or commit when reporting a discrepancy. [Open a review issue](https://github.com/sugish/cubic-lattice-oscillations/issues/new)

[Japanese summary](README.ja.md)
