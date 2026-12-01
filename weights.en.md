# How damping the theta coefficients changes the sign of the lattice sum

Take either cubic polynomial, $`t^3-t-1`$ of discriminant $`-23`$ or $`t^3+t+1`$ of discriminant $`-31`$, and let $`q`$ be the absolute value of its discriminant. Write $`r_p`$ for the number of roots modulo an unramified prime $`p`$. The logarithmic index ratio of the least-common-multiple lattice equals

```math
P(x)=\sum_{\substack{p^k\le x\\p\ne q}}(r_p-1)\log p .
```

Thus the lattice gives an integer-matrix construction of the same statistic. Let $`L=L_\tau`$ be the primitive Artin $`L`$-function of the standard two-dimensional representation of the splitting group $`S_3`$. Remove the ramified Euler factor and define

```math
L^*(s)=(1-q^{-s})L(s)=\sum_{d\ge1}a(d)d^{-s},
\qquad S_h(x)=\sum_{d\le x}a(d)d^{-h}P(x/d).
```

The coefficients $`a(d)`$ come from weight-one theta series. Increasing $`h`$ suppresses terms with large $`d`$. At fixed $`x`$, $`S_h(x)`$ tends to $`P(x)`$ as $`h\to\infty`$. [Lattice identity](index-inversion.md) · [The second cubic field](index-second-field.md)

## Unconditional sign and oscillation

At $`h=0`$, for some $`c_q>0`$,

```math
S_0(x)=-L^*(1/2)\sqrt{x}
       +O_q\!\left(\sqrt{x}\exp(-c_q\sqrt{\log x})\right).
```

The central values are approximately $`0.1377472442`$ for $`q=23`$ and $`0.1786405137`$ for $`q=31`$. In particular, $`S_0(x)`$ is eventually negative in both fields. [Endpoint proof](weight-main-term.md) · [Certified central values](weight_shift.py)

For **every fixed $`h>0`$**, however small, write $`\log_3 n=\log\log\log n`$. Then

```math
\limsup_{n\to\infty}\frac{S_h(n)}{\sqrt n\,\log_3 n}\ge1,
\qquad
\liminf_{n\to\infty}\frac{S_h(n)}{\sqrt n\,\log_3 n}\le-1 .
```

For either field, every $`0<b<1`$ therefore gives arbitrarily large integers with $`S_h(n)>b\sqrt n\log_3 n`$ and arbitrarily large integers with $`S_h(n)<-b\sqrt n\log_3 n`$. The locations can depend on $`h`$. The same bounds hold for $`P(n)`$ itself. [Fixed-shift proof](weight-shift-rate.md) · [The sum without theta coefficients](weight-oscillation-rate.md)

### Where the endpoint changes

Let $`g_p`$ be Frobenius at $`p`$ and define $`\Psi^*(x)`$ by replacing $`\tau(g_p)=r_p-1`$ in $`P`$ with $`\tau(g_p^k)`$ at each prime power $`p^k`$. Its Dirichlet series of increments is $`G=-(L^*)'/L^*`$. At $`h=0`$, the identity $`L^*G=-(L^*)'`$ gives the exact convolution $`\sum_{d\le x}a(d)\Psi^*(x/d)=\sum_{d\le x}a(d)\log d`$. The difference of two ellipse counts with equal area gives $`\sum_{d\le y}a(d)=O_q(y^{1/3})`$. The prime-square correction has $`\Psi^*(x)-P(x)\sim\sqrt{x}`$. Convolving its effective asymptotic and its variation bound with the theta coefficients gives the negative main term above. [Ellipse count and convolution error](weight-main-term.md)

For fixed $`h>0`$, the Mellin transform of the convolution with $`\Psi^*`$ is $`L^*(s+h)G(s)/s`$. If $`L`$ has a zero to the right of the critical line, choose such a zero $`\rho`$ for which $`L^*(\rho+h)\ne0`$. Such a choice is possible because a chain of zeros $`\rho,\rho+h,\ldots`$ must terminate before reaching the zero-free half-plane $`\Re s>1`$. Its pole survives multiplication by $`L^*(s+h)`$. Positivity of $`L`$ on the positive real axis and Landau's theorem give excursions of both signs on the larger scale $`x^{\Re\rho}`$. [Real-axis positivity and the surviving pole](weight-shift-unbounded.md)

In the remaining case all nontrivial zeros lie on the critical line. Write $`\rho=1/2+i\gamma`$, let $`m_\gamma`$ denote multiplicity, and let $`N(T)`$ count the positive ordinates through $`T`$ with multiplicity. A short Dirichlet-series approximation and a contour integral give

```math
\sum_{0<\gamma\le T}m_\gamma L^*(\rho+h)
   =N(T)+c_h T+O_{q,h}(T^{1-\kappa_h}),
\qquad c_h\in\mathbb R,\quad\kappa_h>0 ,
```

where the sum is over distinct ordinates. The power saving for the imaginary part and the leading term $`N(T)\sim(T/\pi)\log T`$ give opposite values $`\pm\log T+O_{q,h}(1)`$ in a smoothed zero sum at phases $`\mp 1/T`$. Simultaneous Dirichlet approximation reproduces these phases at large times with a quantitative bound on the recurrence time. Positivity of the smoothing kernel then yields the stated $`\log_3 n`$ factor. The correction from $`\Psi^*`$ to $`P`$ contributes $`-L^*(1/2+h)\sqrt{x}+o_{q,h}(\sqrt{x})`$ to $`S_h`$. These two cases exhaust the zero configurations, so the oscillation theorem is unconditional. [Shifted first moment](weight-shift-moment.md) · [Recurrence and removal of smoothing](weight-shift-rate.md)

## Frequency of positive values under the individual GRH

Assume GRH for the one $`L_\tau`$ attached to the chosen field. Let $`E_h=\{n:S_h(n)>0\}`$. Its lower and upper logarithmic densities are the liminf and limsup of $`(\log X)^{-1}\sum_{n\le X,\,n\in E_h}1/n`$. For every fixed $`h>0`$ the lower density is positive. For every fixed $`A>0`$ the upper density satisfies

```math
\overline{\delta}_{\log}(E_h)\ll_{A,q}h^A\qquad(h\downarrow0).
```

The normalized sum $`S_h(n)/\sqrt n`$ has a limiting distribution of mean $`-L^*(1/2+h)`$. Its centered Fourier coefficients on the closure of the actual phase orbit are $`-m_\gamma L^*(\rho+h)/\rho`$. For every fixed $`p\ge2`$, interpolation on dyadic frequency intervals bounds the centered $`L^p`$ norm by $`O_{p,q}(h)`$ for small $`h`$. The mean tends to a strictly negative constant, so Markov's inequality gives the upper density estimate. At each fixed $`h>0`$, positive smoothing and the growing zero sums above imply positive mass beyond every fixed threshold on each side. Weak convergence gives the lower density estimate. This argument allows rational relations between zero ordinates and allows atoms at a threshold. [Distribution and small-shift estimates](weight-shift-distribution.md) · [Quantitative lower bounds for large thresholds](factorial-tail-frequency.md)
