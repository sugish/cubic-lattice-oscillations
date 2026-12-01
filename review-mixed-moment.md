# Checking the first moments over the Artin zeros

The factorial-lattice argument needs a real main term of size $`T\log T`$ and cancellation in the imaginary part of a complex sum. For each of $`q=23,31`$, reconstruction of the contour gives the coefficient $`1/\pi`$ and the bound $`O_q(T^{3/4})`$ for the imaginary part, without a hypothesis on zero locations. The related sum weighted by $`L^*(\rho+h)`$ has a different diagonal term and uses GRH for the chosen field at each fixed $`h>0`$. This is an AI-assisted rederivation of the stated analytic steps. [Factorial-lattice moment, equations (1)–(4)](factorial-zero-moment.md) · [Fixed-shift moment, equations (1)–(4)](weight-shift-moment.md)

## Where the sign and the factor of two come from

Use the primitive function $`L=\zeta_K/\zeta`$, including its ramified Euler factor, and put $`G=-L'/L`$, $`Q=\sqrt q/(2\pi)`$. The completion $`Q^s\Gamma(s)L(s)`$ is self-dual. Integrate $`\zeta(s)L'(s)/L(s)`$ counterclockwise on the rectangle with real endpoints $`1-a,a`$, $`a=9/8`$, above a fixed positive height. At a zero of order $`m_\rho`$ the residue is $`m_\rho\zeta(\rho)`$, including zero when the two functions share a zero. The pole of $`\zeta`$ at $`1`$ lies below the rectangle. [Field and local factor identification](index-second-field.md)

The right edge contributes $`O_q(1)`$ because $`\zeta G`$ has no constant coefficient and its Dirichlet coefficients $`B(n)=\sum_{d\mid n}\lambda(d)`$ satisfy $`|B(n)|\le2\log n`$, where $`G(s)=\sum\lambda(d)d^{-s}`$. Take the top edge at $`U\in[T,T+1]`$ at distance $`\gg_q1/\log T`$ from every zero ordinate. This uses the local zero count with multiplicity in $`[T-1,T+2]`$. The local logarithmic derivative is then $`O_q(\log^2 T)`$, and zeta convexity on this strip costs $`O_\epsilon(T^{5/8+\epsilon})`$. [Local estimates](index-equivalence.md)

On the left edge, at $`s=1-a+it`$, logarithmic differentiation of the functional equation gives

```math
L'/L(s)=G(1-s)-2\log Q-\psi(s)-\psi(1-s)
       =G(1-s)-2\log(Qt)+O_q(1/t).
```

The contour traverses this edge downwards. Reversing it gives the two series $`+2\log(Qt)\zeta(a-it)`$ and $`-(\zeta G)(a-it)`$ multiplied by the zeta functional-equation factor $`\chi_\zeta(1-a+it)`$. Its size is $`O(t^{5/8})`$, so the integrated digamma error is $`O_q(U^{5/8})`$.

For either real coefficient sequence $`1,B(n)`$, apply Gonek's stationary-phase lemma with $`m=1`$, $`\alpha=a`$, conjugating the upward integral. Both sequences satisfy $`b(n)\ll_\epsilon n^\epsilon`$ and converge as Dirichlet series for $`\Re s>1`$. The contributing phase at $`t=2\pi n`$ is $`e^{2\pi i n}=1`$. The second exponential in the gamma-factor decomposition contributes $`O(1)`$. Partial summation evaluates the logarithmic weight at each jump $`2\pi n`$ and costs at most $`O_{q,\epsilon}(U^{5/8+\epsilon}\log U)`$. This use of a degree-one stationary phase is possible because the functional equation factor in this integral comes from $`\zeta`$. Li gives a related contour method for discrete moments over zeros of more general functions. [Steuding–Suriajaya, §3, immediately after (18)](https://link.springer.com/article/10.1007/s40315-020-00316-x#Sec3) · [Li, §6](https://doi.org/10.4153/S0008414X20000577)

Put $`X=\lfloor T/(2\pi)\rfloor`$. Changing from $`U`$ to $`T`$ crosses $`O_q(\log T)`$ zeros counted with multiplicity, including any endpoint under the convention $`0<\Im\rho\le T`$. Convexity bounds their total absolute contribution within $`O_q(T^{3/4})`$. The arithmetic cutoff moves by at most one integer. Choosing $`\epsilon`$ small enough gives

```math
\sum_{0<\Im\rho\le T}m_\rho\zeta(\rho)
=X\log q+2\log(X!)-\sum_{d\le X}\lambda(d)\lfloor X/d\rfloor+O_q(T^{3/4}),
```

where the sum on the left runs over distinct zeros. Every displayed term on the right except the remainder is real. This supplies the imaginary estimate before either arithmetic sum is replaced by its asymptotic.

For the real part, the fixed-field prime ideal theorem gives cancellation in $`\sum_{d\le y}\lambda(d)=\psi_K(y)-\psi_{\mathbb Q}(y)`$. Splitting the floor sum at $`d=\sqrt X`$ gives $`XG(1)+O_q(Xe^{-c\sqrt{\log X}})`$. Above the split sum first over $`k\le\sqrt X`$, applying the prime ideal theorem at $`X/k`$ and at $`\sqrt X`$. Below the split the floor errors cost $`O(\sqrt X)`$ by $`|\lambda(d)|\le2\Lambda(d)`$. Combining Stirling's formula with $`-G(1)=L'(1)/L(1)`$ gives the two main terms $`T\log(QT/e)/\pi+T(L'/L)(1)/(2\pi)`$. Removing the Euler factor at $`q`$ here would change the linear term. [Arithmetic sum in the proof](factorial-zero-moment.md)

## What changes at a fixed positive shift

For this calculation assume GRH for the single primitive $`L`$ and write $`a^*(n)`$ for the real coefficients of $`L^*=(1-q^{-s})L`$. The contour for $`(L'/L)(s)n^s`$ has a right-edge diagonal at the integer $`n\ge2`$. Dividing the sum of residues by $`\sqrt n`$ and conjugating gives the real main term $`-T\lambda(n)/(2\pi\sqrt n)`$ in $`\sum m_\gamma n^{-i\gamma}`$. On the right edge the remaining terms with $`n/2<k<2n`$ cost $`O(n\log^2(2n))`$ before division, since $`|\log(n/k)|\gg|n-k|/n`$. The rest costs $`O(n^2)`$. The reflected series on the left edge oscillates at $`\log(nk)>0`$. With the same good-height construction, the resulting error after division is $`O_q(n^{3/2}\log^2(2nT))`$. [Integer-frequency calculation, equation (2)](weight-shift-moment.md)

Smooth the Dirichlet series with $`e^{-n/Y}`$, $`Y=T^{1/10}`$, and put $`d=\min(h/2,1/4)`$. Moving the Mellin contour to $`\Re w=-d`$ stays at $`\Re(\rho+h+w)\ge1/2+d`$. GRH supplies the fixed-strip bound $`L^*(\rho+h+w)\ll_{q,h,\eta}(2+|\Im(\rho+w)|)^\eta`$. The term $`n=1`$ contributes $`N(T)+O(N(T)/Y)`$, where $`N(T)`$ counts zeros with multiplicity. The diagonal from $`n\ge2`$ is $`c_hT`$ with

```math
c_h=-\frac1{2\pi}\sum_{n\ge2}\frac{a^*(n)\lambda(n)}{n^{1+h}}\in\mathbb R.
```

The cumulative Mellin error is $`O_{q,h,\eta}(T^{1+\eta}Y^{-d}\log(2T))`$. Removing the exponential from the diagonal costs $`O_{q,h}(TY^{-d})`$ by absolute convergence at $`1+h-d>1`$. Summing the integer-frequency errors costs $`O(Y^3\log^2(2T))`$ using the divisor bound for $`a^*(n)`$. Taking $`\eta=d/40`$ puts each error within $`O_{q,h}(T^{1-d/40})`$, including its imaginary part. Both $`d`$ and the implicit constants depend on $`h`$. The oscillation proof treats a zero to the right of $`1/2`$ by a surviving pole and Landau's theorem in a separate case. [Shifted moment proof](weight-shift-moment.md) · [Two zero configurations](weights.en.md#where-the-endpoint-changes)

## Finite check and scope

At $`q=23`$, $`T=2000`$, the published replay evaluated $`\zeta`$ over the 4,030 bundled positive zero intervals, placing the real sum in $`[4340.2274,4340.2305]`$ and the imaginary sum in $`[-3.4436,-3.4405]`$. Independently, $`X=318`$ gives $`X\log 23+2\log(X!)\approx4033.35229`$ and $`\sum_{d\le X}\lambda(d)\lfloor X/d\rfloor\approx-308.32533`$. The latter uses the traces of the powers of each unramified prime's Frobenius permutation on the standard representation, and $`\lambda(23^j)=\log 23`$. Thus the corresponding real arithmetic expression is about $`4341.67763`$. These finite values check the sign and normalization in one example. The asymptotic error estimates come from the contour argument. [Replay instructions and input provenance](REPRODUCE.md#interval-computations) · [Transfer from moments to the integer sequence](review-unsmoothing.md)
