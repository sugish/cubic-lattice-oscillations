# Oscillations of factorial lattices in two cubic fields

[Research contribution](#research-contribution) · [Proof in English](main-theorem.en.md) · [Questions for independent review](#questions-for-independent-review) · [Reproduce the calculations](REPRODUCE.md)

How far can the index of an explicitly constructed integer lattice move away from its main term? For the cubic fields of discriminants **−23 and −31**, the centered logarithmic index exceeds a constant times $\sqrt n\log\log\log n$ in **both directions**, infinitely often. The two assertions hold separately in each field. The proof is unconditional.

**Why is the oscillation theorem unconditional?** If a zero of the Artin $L$-function to the right of the critical line gives an uncancelled pole in the Mellin transform of the error term, that pole forces large excursions of both signs. If all such poles are cancelled, a mixed first moment of the Riemann zeta function over the Artin zeros on the critical line yields the two-sided oscillation. [Proof of the factorial lattice theorem](main-theorem.en.md)

A related lattice built from least common multiples shows how the sign of a weighted sum of its logarithmic indices changes when the theta coefficients are multiplied by $d^{-h}$.

| Damping exponent | Weighted sum $S_h(n)/\sqrt n$ in either field, unconditionally |
|---|---|
| $h=0$ | Eventually negative. Its limit is $-L^*(1/2)<0$. |
| Any fixed $h>0$, however small | Takes arbitrarily large positive and negative values. |

Here $L^*$ is the field's standard Artin $L$-function with the ramified Euler factor removed. [The weighted sum and its proof](weights.en.md)

## The factorial lattice

Let $\alpha$ be a root of $x^3-x-1$ for $q=23$, or of $x^3+x+1$ for $q=31$. In the ring of integers $R=\mathbb Z[\alpha]$, put $M_n=n!/q^{v_q(n!)}$ and $J_n=\prod_{j=0}^{n-1}(\alpha-j)$. The lattice is the ideal $M_nR+J_nR$. Its index can be computed by integer minors, without tabulating roots modulo primes. Write $D_n=\log[R:M_nR+J_nR]-\log M_n$.

For **every** $0<b<1$, each of the following inequalities holds for infinitely many positive integers $n$:

$$
D_n-c_qn>b\sqrt n\,\log\log\log n,\qquad
D_n-c_qn<-b\sqrt n\,\log\log\log n.
$$

| Discriminant | Centering coefficient $c_q$ (rounded) | First positive integer $n$ with $D_n-c_qn<0$ |
|---|---:|---:|
| −23 | −1.91042113365394271 | 585 |
| −31 | −1.78302610561450235 | 8,995 |

Two interval computations enclose each coefficient. The proof of oscillation uses a mixed first moment of $\zeta(\rho)$ over zeros of the standard two-dimensional Artin $L$-function. It covers both possibilities for zeros to the right of the critical line. The coefficient 1 is a lower bound for the normalized positive and negative amplitudes. Its optimality is open. [Proof in English](main-theorem.en.md) · [Full derivation and constants (Japanese)](factorial-oscillation-rate.md) · [Mixed first moment](factorial-zero-moment.md)

For discriminant $-23$, assume GRH for this field's Artin $L$-function. For any fixed $0<b,\theta<1$ there are pairs $n_+<n_-$ where the centered index exceeds $b\sqrt{n_+}\log_3 n_+$ and then falls below $-b\sqrt{n_-}\log_3 n_-$. As $n_+\to\infty$, their gap satisfies $n_--n_+\ll_{b,\theta} n_+/(\log\log n_+)^\theta$. [Conditional corollary for the factorial index](main-theorem.en.md#ordered-excursions-for-the-factorial-lattice)

## What changes when the theta coefficients are damped?

For the least-common-multiple lattice, write $P(x)$ for its logarithmic index relative to the modulus and $a(d)$ for the coefficients of $L^*$. The weighted sum in the opening table is

$$
S_h(x)=\sum_{d\le x}a(d)d^{-h}P(x/d).
$$

For every fixed $h>0$, the two-sided oscillation has the same triple-logarithmic lower bound as the centered factorial index above.

Assuming GRH for the individual Artin $L$-function, the set where $S_h(n)>0$ has positive lower logarithmic density for each fixed $h>0$. Yet as $h$ tends to zero its upper logarithmic density is $O_{A,q}(h^A)$ for every fixed $A>0$. No linear independence of zero ordinates is assumed. The unweighted bound $P(n)=O_{\varepsilon,q}(n^{1/2+\varepsilon})$ for every $\varepsilon>0$ remains equivalent to that individual GRH. [Weight theorem in English](weights.en.md) · [Proof of the frequency bounds](weight-shift-distribution.md) · [Unweighted equivalence](index-inversion.md)

## Verify the release

From the repository root, with Python 3 and its standard library:

~~~sh
python -B verify.py
~~~

The quick replay checks every factorial error through the first negative value in each field and compares the original ideal indices with the prime product at eight cutoffs per field. For the least-common-multiple lattice it checks 17 weights at 258 cutoffs in each field, giving **8,772 exact comparisons**. The extended replay recomputes the centering constants, low zeros and mixed first moment using interval arithmetic. The oscillation theorems have written proofs. The Lean file proves three finite-sum and limit lemmas, including an obstruction to a uniform square-root bound as weights converge to the unit mass at 1, given the established excursions of $P$. [Verification commands and dependencies](REPRODUCE.md) · [Lean source](WeightObstruction.lean)

## Research contribution

Lamoureux connected the asymptotics of number-field factorials to zeros of the Dedekind zeta function. Diaz and Normanyo obtained explicit main terms for a class of ideal-valued factorials. On the prime-counting side, Kisilevsky and Rubinstein bounded the magnitude of discrepancies for Chebotarev sets, and Ng computed conditional prime-race densities for these very two cubic fields. [Lamoureux](https://digitalcommons.lib.uconn.edu/dissertations/412/) · [Diaz–Normanyo](https://arxiv.org/abs/2603.13720) · [Kisilevsky–Rubinstein, Theorem 1](https://arxiv.org/abs/1112.4945) · [Ng, §5.4.4](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=105)

Here the lattice index isolates the contribution of unramified prime ideals of residue degree one. This identifies an error term that can be computed from integer minors and studied through the values of $\zeta$ at zeros of the field's Artin $L$-function. Adapting the discrete-moment method of Li and a stationary-phase estimate of Gonek gives the two-sided bound above with normalized coefficient at least one, unconditionally in each field. [Index identity and oscillation proof](main-theorem.en.md) · [Li](https://doi.org/10.4153/S0008414X20000577) · [Gonek](https://people.math.rochester.edu/faculty/gonek/papers/5-MVZDrvs.pdf)

The related least-common-multiple lattice shows how a weight affects signs while the field and its prime data stay fixed. At zero damping, an exact cancellation leaves an eventually negative sum. Every fixed positive damping exponent gives arbitrarily large excursions of both signs after division by $\sqrt n$. [Proof for the weighted sums](weights.en.md) · [Comparison with Ng's statistic](weight-literature.md)

A separate exploration compares tools from `grh-lean` for iterated theta lifts with the discriminant −23 example. [Which hypotheses apply (in Japanese)](upstream.md)

## Questions for independent review

Two proof checks reconstruct the analytic steps from their inputs. The first derives the real main terms and the power saving in the imaginary parts of the mixed moments. The second traces the signs from a nonnegative smoothing kernel to individual integers, including the order of limits for fixed $h>0$. Both identify where they use existing analytic results. [Mixed-moment check](review-mixed-moment.md) · [Passage to integers](review-unsmoothing.md)

Three places where an independent check would be particularly valuable:

1. The ramified-prime correction in the passage from the lattice to the primitive logarithmic derivative. [Factorial lattice proof](main-theorem.en.md)
2. The sign of the linear term in the mixed moment and the error bound for its imaginary part. [Contour calculation](factorial-zero-moment.md)
3. The uniform tail estimate when zero phases are approximated simultaneously, and the step from the smoothed sum back to integer indices. [Oscillation argument](factorial-oscillation-rate.md)

Please include the equation or command and the release tag when reporting a discrepancy. [Open a review issue](https://github.com/sugish/cubic-lattice-oscillations/issues/new)

[Japanese summary](README.ja.md)
