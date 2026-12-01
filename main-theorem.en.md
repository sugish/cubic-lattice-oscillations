# Oscillations of two cubic factorial lattice indices

Let $`K=\mathbb Q(\alpha)`$, where $`\alpha`$ is a root of $`X^3-X-1`$ for $`q=23`$ or $`X^3+X+1`$ for $`q=31`$. The discriminant is $`-q`$ and $`R=\mathbb Z[\alpha]`$ is the full ring of integers. For $`n\ge 1`$ put

```math
M_n=n!/q^{v_q(n!)},\qquad J_n=\prod_{j=0}^{n-1}(\alpha-j),\qquad
I_n=[R:M_nR+J_nR],\qquad D_n=\log I_n-\log M_n .
```

**Theorem.** Write $`\log_3 n=\log\log\log n`$. For each of these two fields, separately and unconditionally,

```math
\limsup_{n\to\infty}\frac{D_n-c_qn}{\sqrt n\,\log_3 n}\ge 1,\qquad
\liminf_{n\to\infty}\frac{D_n-c_qn}{\sqrt n\,\log_3 n}\le -1 .
```

The centering constants are $`c_{23}\approx-1.91042113365394271`$ and $`c_{31}\approx-1.78302610561450235`$, with error less than $`7\times10^{-18}`$ in each displayed decimal approximation. The theorem gives a lower bound for both excursions. Their optimal constants remain open. [Japanese proof and constant enclosures](factorial-oscillation-rate.md)

## Reducing the lattice to a Mellin transform

Let $`L=\zeta_K/\zeta`$, the Artin $`L`$-function of the standard two-dimensional representation of the splitting group $`S_3`$. In these cases it is the $`L`$-function of a weight-one cusp form induced from a class-group character of the imaginary quadratic field of discriminant $`-q`$. Write $`G=-L'/L=\sum_m\lambda(m)m^{-s}`$, $`L_*=(1-q^{-s})L`$ and $`G_*=-L_*'/L_*`$. Its completed form is $`Q^s\Gamma(s)L(s)`$, with $`Q=\sqrt q/(2\pi)`$, real coefficients and functional equation under $`s\mapsto1-s`$. [Field identifications and local factors](index-second-field.md)

At an unramified prime ideal $`\mathfrak p`$ of degree one over $`p`$, the completion is $`\mathbb Z_p`$. For each $`k`$, at least $`\lfloor n/p^k\rfloor`$ of the integers $`0\le j<n`$ are congruent to $`\alpha`$ modulo $`p^k`$. Thus $`v_{\mathfrak p}(J_n)\ge v_p(n!)`$ and $`v_{\mathfrak p}(M_nR+J_nR)=v_p(n!)`$. At a prime of higher residue degree the image of $`\alpha`$ generates the larger residue field, so every $`\alpha-j`$ is a unit. Consequently $`\log I_n`$ is precisely the degree-one part of

```math
F_n=\sum_{\mathfrak p\nmid q}\log N\mathfrak p
       \sum_{k\ge1}\left\lfloor n/(N\mathfrak p)^k\right\rfloor .
```

Define $`\delta_q=\sum_{\mathfrak p\nmid q,\ f_{\mathfrak p}\ge2}\log(N\mathfrak p)/(N\mathfrak p-1)`$ and $`c_q=G_*(1)-\delta_q`$. The difference $`\delta_qn-(F_n-\log I_n)`$ is $`O(\sqrt n)`$. Indeed, replacing the floors for degree $`f\ge2`$ by real numbers costs a sum of fractional parts. For $`p\le\sqrt n`$ each prime contributes $`O(\log(2n))`$, including the geometric tail after $`p^{fk}>n`$. For $`p>\sqrt n`$ the total is $`O(n\sum_{p>\sqrt n}(\log p)/p^2)`$. Chebyshev's bounds give $`O(\sqrt n)`$ for both ranges. [Sharper asymptotic for this correction](INDEX.md)

For real $`x\ge1`$ put $`b(x)=\sum_{m\le x}\lambda(m)\lfloor x/m\rfloor-G(1)x`$. Expanding $`\zeta_K=\zeta L`$ prime by prime shows that the convolution for $`G_*`$ gives $`F_n-\log M_n`$. Restoring the local factor of $`L`$ at $`q`$ adds $`(\log q)v_q(n!)`$ to the convolution and $`n\log q/(q-1)`$ to the centering term. Their difference is $`-(\log q)s_q(n)/(q-1)`$, where $`s_q(n)`$ is the base-$`q`$ digit sum. Hence $`D_n-c_qn=b(n)+O(\sqrt n)`$. For $`\Re s>1`$ we have

```math
\mathcal B(s)=\int_1^\infty b(x)x^{-s-1}\,dx
       =\frac{\zeta(s)G(s)}s-\frac{G(1)}{s-1}.
```

## The two possible zero configurations

The transform is regular at $`1`$ and on the rest of the positive real axis. For the latter claim, fold the Mellin integral for the weight-one form $`f`$ at its Fricke symmetry point. For real $`s>0`$ the resulting weight on $`t\ge1`$ is positive. With $`z=e^{-2\pi t/\sqrt q}<1/3`$, the coefficients of $`f=\sum a(n)z^n`$ satisfy $`a(1)=1`$, $`a(2)\ge-1`$ and $`|a(n)|\le d(n)\le n`$. In particular $`f/z\ge1-1/3-\sum_{n\ge3}n3^{1-n}=1/12`$, so $`L(s)>0`$. [Folded integral](weight-shift-unbounded.md)

Suppose first that $`L(\rho)=0`$, $`\beta=\Re\rho>1/2`$ and $`\zeta(\rho)\ne0`$. The nonreal pole of $`\mathcal B`$ has residue $`r=-m_\rho\zeta(\rho)/\rho`$, where $`m_\rho`$ is the multiplicity. If $`b(x)\le Cx^\beta`$ eventually for some $`0<C<|r|`$, the Mellin transform $`H`$ of the nonnegative tail $`Cx^\beta-b(x)`$ is regular at every real $`\sigma>\beta`$. Landau's theorem therefore gives absolute convergence for $`\Re s>\beta`$. Multiplying $`|H(\sigma+i\Im\rho)|\le H(\sigma)`$ by $`\sigma-\beta`$ and taking $`\sigma\downarrow\beta`$ yields $`|r|\le C`$. Applying the same argument to $`-b`$ proves excursions of both signs on the larger scale $`x^\beta`$. [Landau comparison](index-landau.md)

In the remaining case every zero of $`L`$ to the right of the critical line is shared with $`\zeta`$. The two functional equations and complex conjugation give the corresponding inclusion on the left. Since the poles of $`G`$ at zeros of $`L`$ are simple, $`\zeta G`$ is regular at all these shared zeros, irrespective of their multiplicities. It suffices to estimate the sum over the critical line.

## The mean of the residues

The mixed first moment, summed over distinct nontrivial zeros at positive heights and weighted by multiplicity, satisfies

```math
U(t)=\sum_{0<\Im\rho\le t}m_\rho\zeta(\rho),\qquad
\Re U(t)=\frac{t}{\pi}\log t+O_q(t),\qquad \Im U(t)=O_q(t^{3/4}).
```

These estimates hold in either zero configuration. Here is the contour calculation giving the real leading coefficient and the power saving in the imaginary part. Integrate $`\zeta(s)(L'/L)(s)`$ around the rectangle of real parts $`1-a,a`$, with $`a=9/8`$, between a fixed positive height and a height in $`[t,t+1]`$ separated from all zero ordinates by $`\gg1/\log t`$. Such a height exists since the number of zeros in a unit interval is $`O_q(\log t)`$. The right edge costs $`O(1)`$ by absolute convergence and absence of a constant coefficient. On the top edge the local partial fraction expansion gives $`L'/L\ll_q\log^2t`$ and convexity gives $`\zeta\ll_\epsilon t^{5/8+\epsilon}`$. On the downward left edge the functional equations give $`2\log(Qu)\zeta(a-iu)-(\zeta G)(a-iu)`$ times the zeta functional-equation factor $`\chi_\zeta(1-a+iu)`$, up to integrated error $`O_q(t^{5/8})`$.

Gonek's stationary-phase lemma takes each real Dirichlet coefficient $`d(m)`$ of these series to the summand $`d(m)`$ at $`m\le X=t/(2\pi)`$. The phase there is $`e^{-2\pi i m}=1`$. Partial summation handles the logarithm. Writing $`B(m)=\sum_{d\mid m}\lambda(d)`$ gives

```math
U(t)=2\sum_{m\le X}\log(2\pi Qm)-\sum_{m\le X}B(m)+O_q(t^{3/4}).
```

Both sums are real. The prime ideal theorem for the fixed field and the ordinary prime number theorem give $`\sum_{d\le v}\lambda(d)\ll_q v e^{-c\sqrt{\log(2v)}}`$ and hence $`\sum_d\lambda(d)/d=G(1)`$. Splitting the double sum $`\sum_{dk\le X}\lambda(d)`$ at $`d=\sqrt X`$ gives $`G(1)X+o(X)`$, using $`|\lambda(d)|\le2\Lambda(d)`$ for the floor errors. Stirling's formula for the first sum proves the stated moment estimates. In the present zero configuration all terms off the critical line vanish individually. [Detailed contour and endpoint bounds](factorial-zero-moment.md) · [Gonek's lemma following Eq. (18)](https://link.springer.com/article/10.1007/s40315-020-00316-x#Sec3) · [Li's mixed-moment method, §6](https://doi.org/10.4153/S0008414X20000577)

## Recovering arbitrarily late positive and negative values

Take a nonnegative even smooth function $`k`$ of integral one supported on $`[-1,1]`$. Write $`\widehat k(u)=\int k(v)e^{iuv}\,dv`$ and $`A(y)=e^{-y/2}b(e^y)`$. In the following sum $`\rho=1/2+i\gamma`$ and each positive ordinate occurs once. Smoothed Perron inversion gives

```math
\begin{aligned}
Z_T(y)&=2\Re\sum_{\gamma>0}
 \frac{-m_\rho\zeta(\rho)}{\rho}\widehat k(\gamma/T)e^{i\gamma y},
\\ \int k(v)A(y+v/T)\,dv&=Z_T(y)+
 O_{q,k}\!\left((1+y)e^{-y/2}+e^{-3y/4}T^{3/4}\log(2T)\right)
 \quad (T,y\ge2).
\end{aligned}
```

To obtain the error, shift from $`\Re s=2`$ to $`-1/4`$ in the integral for the uncentered sum. The residue at $`1`$ cancels the smoothed linear term. The pole at $`0`$ has order at most two. On the new line the functional equations give $`G(s)\ll_q\log(2+|\Im s|)`$ and $`\zeta(s)\ll(1+|\Im s|)^{3/4}`$. The factor $`\int k(v)e^{(s-1/2)v/T}\,dv`$ decays faster than any power of $`1+|\Im s|/T`$ on this strip. The horizontal edges can use the same good heights as in the moment calculation.

In the absolutely convergent sum $`Z_T`$, replacing $`-1/\rho`$ by $`i/\gamma`$ costs $`O_q(1)`$ by the convexity bound $`|\zeta(\rho)|\ll_\epsilon (1+\gamma)^{1/4+\epsilon}`$. At $`y=\pm1/T`$, the real part of the moment is integrated against $`\mp2g(t/T)/T`$, with $`g(v)=\widehat k(v)\sin(v)/v`$. Partial summation bounds the contribution of its $`O_q(t)`$ error by $`O_{q,k}(1)`$ since $`\int_0^\infty v|g'(v)|\,dv<\infty`$. The derivative of the cosine weight $`\widehat k(t/T)\cos(t/T)/t`$ for the imaginary part is $`O_k(t^{-2})`$, which is integrable against $`O_q(t^{3/4})`$ above the first positive zero. Fourier inversion gives $`\int_0^\infty g(v)\,dv=\pi/2`$ because $`k`$ is supported on $`[-1,1]`$ and has mass one. We obtain $`Z_T(\pm1/T)=\mp\log T+O_{q,k}(1)`$.

Fix $`0<\eta<1/2`$, let $`R_T=T^{1+\eta}`$ and $`H=\lceil T^2\rceil`$. There are $`\ell\ll R_T\log(2R_T)`$ distinct positive ordinates up to $`R_T`$. Dirichlet's simultaneous approximation theorem applied to the numbers $`T\gamma/(2\pi)`$ gives a real $`Y=Tj`$ with $`1\le j\le H^\ell`$ and $`|e^{i\gamma Y}-1|\le2\pi/H`$ for all these ordinates. The cost of shifting their phases is $`O_\epsilon(H^{-1}R_T^{1/4+\epsilon}\log(2R_T))`$. The tail above $`R_T`$ is $`O_{k,M,\epsilon}(T^M R_T^{-M+1/4+\epsilon}\log(2R_T))`$ for any $`M`$. For fixed $`\eta`$, small $`\epsilon`$ and large $`M`$, both tend to zero. This simultaneous approximation works for arbitrary rational relations among the ordinates.

Thus $`Z_T(Y-1/T)\ge\log T-O(1)`$ and $`Z_T(Y+1/T)\le-\log T+O(1)`$. Since $`Y\ge T`$, the Perron error tends to zero here. Positivity of $`k`$ gives points $`u_+\in[Y-2/T,Y]`$ and $`u_-\in[Y,Y+2/T]`$ where $`A`$ attains the respective one-sided bounds, allowing a further error of one. For $`n_\pm=\lfloor e^{u_\pm}\rfloor`$ we have

```math
\log_3 n_\pm\le\log\log(Y+2)
\le(1+\eta)\log T+O_\eta(\log\log T).
```

These integers tend to infinity. Replacing $`x`$ by $`\lfloor x\rfloor`$ changes $`b(x)`$ by $`O_q(1)`$, and the earlier lattice correction is $`O_q(\sqrt n)`$. Both disappear upon division by $`\sqrt n\log_3 n`$. The resulting one-sided constants have absolute value at least $`1/(1+\eta)`$. Taking $`\eta\downarrow0`$ proves the theorem.

The oscillation argument above is a paper proof. The accompanying Lean module formalizes a separate corollary used for removing weights. Given square-root excursions of an input sequence, it proves that pointwise convergence of the weights to the point mass at one precludes an eventually uniform square-root bound for the weighted sums. [Lean statements and proofs](WeightObstruction.lean)

## Ordered excursions for the factorial lattice

**Corollary of the preceding proof.** Fix the field of discriminant $`-23`$ and assume GRH for its standard Artin $`L`$-function $`L=\zeta_K/\zeta`$. Write $`E(n)=D_n-c_{23}n`$. For any fixed $`0<b<1`$ and $`0<\theta<1`$, there is a sequence of pairs of integers $`n_+<n_-`$ with $`n_+\to\infty`$ such that **in every pair**

```math
E(n_+)>b\sqrt{n_+}\log_3 n_+,\qquad
E(n_-)<-b\sqrt{n_-}\log_3 n_-,\qquad
n_--n_+\ll_{b,\theta}\frac{n_+}{(\log\log n_+)^\theta}.
```

In particular $`n_-/n_+\to1`$. The analogous spacing bound for weighted sums concerns the least-common-multiple lattice. For the factorial index, the argument below also applies if every zero of $`L`$ to the right of the critical line is shared with $`\zeta`$. Individual GRH suffices for this condition. [Weighted-sum spacing bound](weight-shift-rate.md#位相の再現時刻と整数への移行) · [Cancellation of off-line poles](#the-two-possible-zero-configurations)

**Proof.** Fix $`b,\theta`$, choose $`0<\eta<\min(1/2,1/b-1,1/\theta-1)`$, and fix one even, nonnegative smooth kernel $`k`$ of mass one supported on $`[-1/2,1/2]`$ for both signs. With this support the integral $`\int_0^\infty\widehat k(v)\sin(v)\,dv/v`$ is still $`\pi/2`$. Indeed, Abel regularization gives the inner integral $`\int_0^\infty\cos(uv)\sin(v)\,dv/v=\pi/2`$ for every $`|u|\le1/2`$, and integration against $`k(u)`$ preserves it. Thus the same recurrence time $`Y\ge T`$ gives averages at $`Y-1/T`$ and $`Y+1/T`$ of at least $`\log T-O(1)`$ and at most $`-\log T+O(1)`$, respectively. [Integral and recurrence estimates](review-unsmoothing.md#signs-of-the-smoothed-sums)

Positivity gives points $`u_+`$ and $`u_-`$ within $`1/(2T)`$ of the respective centers at which the same one-sided estimates hold for $`A`$, allowing an error of one. Hence $`1/T\le u_--u_+\le3/T`$. Put $`x_\pm=e^{u_\pm}`$ and $`n_\pm=\lfloor x_\pm\rfloor`$. Then $`x_--x_+\ge x_+/T\to\infty`$ since $`x_+\ge\exp(Y-3/(2T))`$, so the floors preserve strict order. Moreover,

```math
1<\frac{n_-}{n_+}\le\frac{e^{3/T}}{1-1/x_+}=1+O(1/T).
```

The upper bound $`Y\le T\lceil T^2\rceil^\ell`$ from simultaneous approximation, with $`\ell\ll_\eta T^{1+\eta}\log(2T)`$, gives

```math
\log\log n_+\le\log Y\ll_\eta T^{1+\eta}\log^2(2T).
```

Here $`n_+\le e^{u_+}<e^Y`$. Since $`\theta(1+\eta)<1`$, raising the bound to the power $`\theta`$ gives $`(\log\log n_+)^\theta\ll_{b,\theta}T`$ for large $`T`$. Inserting this in $`n_--n_+\ll n_+/T`$ proves the stated gap.

For either sign $`\sigma\in\{+1,-1\}`$, multiply the bound for $`\sigma A(u_\sigma)`$ by $`\sqrt{x_\sigma/n_\sigma}\ge1`$. The floor changes the centered floor sum by $`O_q(1)`$ and the passage to $`E(n_\sigma)`$ costs $`O_q(\sqrt{n_\sigma})`$, giving $`\sigma E(n_\sigma)/\sqrt{n_\sigma}\ge\log T-O(1)`$. Both indices satisfy $`\log_3 n_\sigma\le(1+\eta)\log T+O_\eta(\log\log T)`$. Since $`b(1+\eta)<1`$, every sufficiently large integer $`T`$ gives both strict inequalities for that pair. The separate Landau argument for an uncancelled pole gives no spacing estimate. [Floor and lattice corrections](review-unsmoothing.md#returning-to-the-integer-lattice)
