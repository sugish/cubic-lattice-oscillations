# Recovering prime ideal degrees from one short interval of Dedekind zeros

Research draft · 28 December 2026 · v01

## Abstract

Fix a number field $K$. Delete every zero of $\zeta_K$ at which the Riemann zeta function vanishes, including every copy at a shared point. In each sufficiently high interval of length $\sqrt T(\log T)^{2+\beta}$, for any fixed $\beta>0$, the remaining complex zeros with multiplicity determine the degree of $K$ and the complete Euler factors at all primes up to $(\log T)^{2+\beta}$. We give a larger range for longer intervals. Rescaling the height aligns the cutoffs in the stationary-phase sums for two nearby integer twists. Four twists recover residue degrees greater than one. An average over blocks of consecutive integers supplies the missing degree-one term, including at ramified primes. We also detect arithmetic inequivalence at many distinct ordinates in every such interval.

## 1. The data and the assertions

Write $d=[K:\mathbb Q]$, let $\Delta$ be the absolute discriminant and let $g_f(p)$ count prime ideals of $K$ of norm $p^f$. Thus the local factor is $\prod_f(1-p^{-fs})^{-g_f(p)}$. The counts do not in general determine ramification indices. Let $m_K(z)$ be the multiplicity at $z$ of a nontrivial zero of $\zeta_K$, extended by zero elsewhere. All asymptotic assertions use fixed fields and $T\to\infty$. The primes and their exponents may vary in the displayed recovery ranges. Put $L=\log(2T)$ and let the positive real functions $W=W(T)$ and $X=X(T)$ satisfy

$$
 W=o(T),\qquad \sqrt T\le X,\qquad X L^2=o(W),\qquad P=XW/T.
 \tag{1}
$$

In particular $P/L^2=(X^2/T)(W/(XL^2))\to\infty$ while $P=o(X)$.

**Theorem 1.** For every fixed number field $K$ and all sufficiently large $T$, take as input the multiset

$$
 \{\,\rho=\sigma+i\gamma:T<\gamma\le T+W,\quad
          m_K(\rho)>0,\quad \zeta(\rho)\ne0\,\}
 \quad\text{with multiplicity }m_K(\rho).
$$

This input determines $d$ and, simultaneously, $g_f(p)$ for every prime $p\le P$ and every $f\ge1$ with $p^f\le X$. It also suffices to supply **all** the zeros of $\zeta_K$ in the interval, with multiplicities. The formulas use ordinary values of $\zeta$ and require no zeros outside the interval. There is no assumption on the locations, simplicity or linear independence of the zeros. The threshold may depend on $K$ and the scales in (1). We do not give a numerical threshold. The endpoint observation at the end of Section 4 relaxes (1) for exact-input recovery alone.

For example, take $W=\sqrt T(\log T)^{2+\beta}$ and $X=\sqrt T$. Then $P=(\log T)^{2+\beta}$, with $P^d\le X$ eventually. Alternatively, for $0<\eta<\epsilon<1/2$ take

$$
 W=T^{1/2+\epsilon},\qquad X=T^{1/2+\epsilon-\eta},
 \qquad P=T^{2\epsilon-\eta}.
$$

In either case the full local factor is recovered for $p\le\min(P,X^{1/d})$. The proof uses the real and imaginary parts of the zeros. In Section 6 we quantify a permissible error in their locations.

**Theorem 2.** If two fixed fields $K,K'$ are not arithmetically equivalent, then under (1) the number of distinct ordinates $\gamma\in(T,T+W]$ supporting some $\rho=\sigma+i\gamma$ with $\zeta(\rho)\ne0$ and $m_K(\rho)\ne m_{K'}(\rho)$ is

$$
 \gg_{K,K'}\frac{W}{\sqrt T L^2}.
$$

Both multiplicities may be positive. If the fields are arithmetically equivalent, the two multisets coincide in every interval.

The output in Theorem 1 is local. It can also identify the arithmetic equivalence class in the following eventual sense. For sufficiently large $T$, among fields of the recovered degree matching all the recovered counts, choose any of least absolute discriminant. The true field is a candidate. By [Hermite's theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=153), only finitely many fields up to isomorphism have absolute discriminant at most $\Delta$. Each arithmetically inequivalent one differs at some fixed Euler factor, eventually recovered in full. Hence every such choice is arithmetically equivalent to $K$ for all sufficiently large $T$. This does not claim a stopping test or determination up to isomorphism.

### Relation to earlier work

The unweighted Landau formula for the full zero multiset already detects local coefficients. See [Ford, Soundararajan and Zaharescu, Lemma 2](https://arxiv.org/pdf/0805.2745#page=14), taking the limit at an integer and differencing two heights. Deleting every point shared with $\zeta$ removes unknown terms in that formula. [Srinivas, theorem on p. 202](https://doi.org/10.4064/aa103-3-1) detects a multiplicity excess in a much shorter interval for two distinct functions in the Selberg class in the appropriate degree order. That theorem permits the excess to occur at a zero of $\zeta$.

[Banks and Loftus, Theorem 1.1](https://arxiv.org/pdf/2607.22930#page=2) and [Banks, Theorems 1.1–1.2](https://arxiv.org/pdf/2612.25738#page=2) use integer twists to test nonvanishing on zeros of a primitive Dirichlet or a cuspidal automorphic $L$-function. Their stated short intervals have lengths at least $T\exp(-c\sqrt{\log T})$. Here the zero side consists of Dedekind zeta functions. We compare multiplicities after deletion and seek the individual Euler coefficients. In particular, taking differences of main terms depending only on the degree loses the distinction between fields of equal degree.

The companion [arithmetic equivalence draft, Propositions 2.1 and 4.1](equivalence.pdf) uses data from height zero to a large cutoff, with a comparison at a second, generally much smaller height. We return to the estimate **before** that comparison, track logarithmic losses and align two nearby twists within a single interval. The larger prime-power range of the full-height result serves a different purpose. We make no claim of priority beyond these comparisons.

## 2. A uniform moment estimate

For positive integers $k$ define

$$
 -\frac{\zeta_K'}{\zeta_K}(s)=\sum_{m\ge1}\frac{\Lambda_K(m)}{m^s}
 \quad(\Re s>1),\qquad
 B(k)=\sum_{m\mid k}\Lambda_K(m),\qquad C(k)=B(k)-d\log k,
$$

$$
 M_k(H)=\sum_{0<\Im\rho\le H}m_K(\rho)\zeta(\rho) k^\rho .
$$

The sum is over distinct nontrivial zeros before insertion of $m_K$. The Euler product gives

$$
 \lambda_j(p):=\frac{\Lambda_K(p^j)}{\log p}
     =\sum_{f\mid j} f g_f(p)\le d,\qquad
 0\le B(k)\le d\log k.
 \tag{2}
$$

This includes ramified primes, since $\sum_{\mathfrak p\mid p} e_{\mathfrak p} f_{\mathfrak p}=d$. In particular $B$ is additive on coprime arguments.

**Lemma 3.** Uniformly for $1\le k\le H$ and all sufficiently large real $H$, with $D=\log(2H)$,

$$
 M_k(H)=-\frac{H}{2\pi}B(k)
  + k\sum_{m\le H/(2\pi k)}
       \bigl(d\log(km)+\log\Delta-B(m)\bigr)
  +O_K\bigl((\sqrt H+k)D^2\bigr).
 \tag{3}
$$

**Proof.** We give the logarithmic version of the argument in [the fixed-twist proof](twist.tex) and [the uniformity proof](uniform.tex). In particular we need constants uniform as the contour approaches $\Re s=1$.

**Heights and horizontal edges.** Write $H_K=-\zeta_K'/\zeta_K$. We use the classical functional equation and Hadamard product of the completed Dedekind zeta function as in [Zaman, Section 2.1](https://arxiv.org/pdf/1508.00287#page=4). With signature $(r_1,r_2)$ and $A_K=\sqrt\Delta/(2^{r_2}\pi^{d/2})$, the entire completion is

$$
 \xi_K(s)=s(s-1) A_K^s \Gamma(s/2)^{r_1}\Gamma(s)^{r_2}\zeta_K(s),
 \qquad \xi_K(s)=\xi_K(1-s).
$$

Taking real parts of its logarithmic derivative at $2+it$ gives

$$
 \sum_\rho \frac{m_K(\rho)}{1+(t-\Im\rho)^2}
       \ll_K \log(2+|t|).
 \tag{4}
$$

Indeed $\Re(2+it-\rho)^{-1}$ is comparable to the displayed weight, the real parts of the convergence terms are absolutely summable and the logarithmic derivative at $2+it$ is $O_K(\log(2+|t|))$ by Stirling and absolute convergence.

Put $a=1+1/D$. We choose a height $U\in[H,H+1]$ avoiding zero ordinates and satisfying

$$
 \int_{1-a}^{a}|H_K(\sigma+iU)|\,d\sigma\ll_K D .
$$

For $s=\sigma+it$ with $1-a\le\sigma\le a$ and $H\le t\le H+1$, subtract the Hadamard logarithmic derivative at $2+it$ from the one at $s$. Terms with $\Im\rho\notin[H-1,H+2]$ contribute $O_K(D)$ uniformly by (4), since the difference of reciprocals decays quadratically. The gamma terms and the logarithmic derivative at $2+it$ are also $O_K(D)$. Hence, away from poles,

$$
 |H_K(s)|\ll_K D+
    \sum_{H-1\le\Im\rho\le H+2}\frac{m_K(\rho)}{|s-\rho|}.
$$

Each kernel $1/|s-\rho|$ has bounded integral over the rectangle, by polar coordinates on a disk of fixed radius. There are $O_K(D)$ terms counted with multiplicity. Integrate first over the rectangle and then select a horizontal segment by averaging in $t$, excluding the finitely many zero heights. This saves a logarithm over a pointwise bound on the segment.

On $1-a\le\sigma\le a$ and $H\le t\le H+1$,

$$
 |\zeta(\sigma+it)|\ll D\,H^{(a-\sigma)/2},\qquad
 |k^{\sigma+it}\zeta(\sigma+it)|\ll(\sqrt H+k)D .
 \tag{5}
$$

For the first inequality, apply the three-lines theorem to
$\zeta(s)(s-1)(s+1)^{-1}\exp((s-it)^2)$, where $t$ is fixed. The right edge costs $O(D)$ and the left costs $O(D H^{a-1/2})$ by the functional equation and the Gaussian decay. Interpolation gives the stated exponent. For the second inequality take the larger endpoint and use $H^{1/D},k^{1/D}\le e$.

Fix $t_0\in[1,2]$ avoiding the zero ordinates. Integrate $k^s\zeta(s)\zeta_K'(s)/\zeta_K(s)$ counterclockwise about the rectangle with sides $1-a,a$ and heights $t_0,U$, dividing by $2\pi i$. The residues give $M_k(U)+O_K(k^a)$, since common zeros contribute zero. By (5) and the integral bound at $U$, the top edge costs $O_K((\sqrt H+k)D^2)$ and the bottom costs $O_K(k^a)$. On replacing $U$ by $H$ in the moment, the crossed zeros cost $O_K((\sqrt H+k)D^2)$ by (4)–(5). On the upward right edge the constant frequency gives $-U B(k)/(2\pi)$ up to $O_K(\log(2k))$. The other terms cost

$$
 \ll \sum_{m\ne k} B(m)(k/m)^a |\log(k/m)|^{-1}
 \ll_K kD^2.
$$

For $k/2<m<2k$ sum the harmonic bound $k/|k-m|$ times $O_K(\log(2k))$. Outside that range use $\sum B(m)m^{-a}\ll_K D^2$.

**Left edge.** Write $\zeta(s)=\chi(s)\zeta(1-s)$. At $s=1-a+it$ the functional equation for $K$ gives

$$
 \frac{\zeta_K'}{\zeta_K}(s)
   =H_K(1-s)-V(t)+O_K(1/t),
 \qquad V(t)=d\log(t/(2\pi))+\log\Delta .
$$

Here the two sets of gamma terms contribute $2\log A_K+r_1\log(t/2)+r_2\log t$. Reversing orientation, the left integral becomes

$$
 \frac{k}{2\pi}\int_{t_0}^U\chi(1-a+it)
   \sum_{m\ge1}\bigl(V(t)-B(m)\bigr)(km)^{-a+it}\,dt
   +O_K(\sqrt H D).
$$

For the last error use $|\chi(1-a+it)|\ll t^{a-1/2}$ and $k^{1-a}\sum m^{-a}\ll D$. To evaluate the integral, set $b_0(m)=1$, $b_1(m)=B(m)$. For $i=0,1$ and $t_0\le Y\le U$ we claim

$$
 \frac{k}{2\pi}\int_{t_0}^Y \chi(1-a+it)
       \sum_{m\ge1} b_i(m)(km)^{-a+it}\,dt
  = k\sum_{2\pi km\le Y} b_i(m)
    + O_K\bigl((\sqrt Y+k)D^{i+1}\bigr).
 \tag{6}
$$

This is the sparse version of the stationary-phase calculation in [Gonek, Lemmas 2 and 5](https://www.sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/5-mvzdrvs.pdf). We detail the estimates at the endpoints. Work on a dyadic interval $A<t\le B'\le2A$ and conjugate the integral. With $r=2\pi km$, Stirling's formula leaves, before multiplication by $k b_i(m)(km)^{-a}$,

$$
 \frac{e^{-i\pi/4}}{2\pi}\int_A^{B'}
   (t/(2\pi))^{a-1/2}
   \exp\!\left(it\log\frac{t}{er}\right)\,dt
   +O(A^{a-1/2}).
$$

If $r$ is outside $[A/2,4A]$, integration by parts gives $O(A^{a-1/2})$ since the phase derivative is monotone and bounded away from zero. Otherwise the main term is $(km)^a {\bf1}_{A<r\le B'}$ with error

$$
 \ll A^{a-1/2}
    + \sum_{E\in\{A,B'\}}\frac{A^{a+1/2}}{|r-E|+\sqrt A}.
 \tag{7}
$$

Indeed, set $t=rx$ and $u=\operatorname{sgn}(x-1)\sqrt{2(x\log x-x+1)}$. On $[1/4,4]$ this is a smooth change of variable with derivative one at $x=1$. The new amplitude $x^{a-1/2}dx/du=1+uR_a(u)$ has $R_a$ and its first derivative uniformly bounded for $1\le a\le5/4$. The $uR_a$ integral costs $O(1/r)$ by parts before restoring the prefactor of size $O(r^{a+1/2})$. For the constant term, the full Fresnel integral is $e^{i\pi/4}\sqrt{2\pi/r}$, and $e^{-ir}=1$. The two endpoint errors before restoring the prefactor are bounded by $\min(r^{-1/2},1/(r|u|))$ up to an absolute factor, by rescaling near zero and integrating by parts farther away. This proves (7) including either convention when an endpoint equals $r$.

The first error in (7), together with all far terms, contributes $\ll_K A^{a-1/2}D^{i+1}$ since $k\sum_m |b_i(m)|(km)^{-a}\ll_K D^{i+1}$. For a fixed endpoint, the spacing $2\pi k$ gives

$$
 \sum_{A/2\le 2\pi km\le4A}\frac1{|2\pi km-E|+\sqrt A}
      \ll A^{-1/2}+k^{-1}\log(2A).
$$

Multiply this by $O_K(kD^i\sqrt A)$ to bound the endpoint contribution. Summing the dyadic pieces costs $O_K((\sqrt Y+k)D^{i+1})$, using $Y^{1/D}\ll1$. A bounded initial piece costs $O_K(D^{i+1})$ and contains only boundedly many possible stationary points. This proves (6).

Integrating (6) for $i=0$ by parts against $V(t)$ weights the jumps by $V(2\pi km)=d\log(km)+\log\Delta$ and costs $O_K((\sqrt H+k)D^2)$ in error since $V'(t)=d/t$. Subtract (6) for $i=1$. Replacing $U$ by $H$ in the main terms changes the diagonal by $O_K(D)$ and crosses at most one stationary point at cost $O_K(kD)$. This proves (3). $\square$

## 3. Two nearby twists and the higher residue degrees

For integers $1\le k\le l\le 40X$ satisfying $2T(l-k)\le Wk$, put

$$
 u=T/k,\qquad v=(T+W)/l,\qquad v-u\ge W/(2l).
$$

Both $(ku,kv]$ and $(lu,lv]$ lie in $(T,T+W]$. Form

$$
 Q_K(k,l)=\frac{2\pi}{v-u}\Re\left(
   \frac{M_k(ku)-M_k(kv)}k
  -\frac{M_l(lu)-M_l(lv)}l
 \right).
$$

Only zeros in those two subintervals enter. When $k=l$ the statistic is zero. For $z=u,v$ the floors on the right side of (3) at $(k,kz)$ and $(l,lz)$ are both $\lfloor z/(2\pi)\rfloor$. Thus, with $D_K(k)=d\log k$,

$$
 \frac{M_k(kz)}k-\frac{M_l(lz)}l
   =-\frac z{2\pi}(B(k)-B(l))
      +\left\lfloor\frac z{2\pi}\right\rfloor(D_K(k)-D_K(l))
      +O_K\left(\frac{(\sqrt T+l)L^2}{k}\right).
$$

The discriminant and the entire sum involving $B(m)$ cancel. Subtract the identity at $v$ from that at $u$. As $l/k\le 2$, the floor error costs $O_K(l/W)$ after normalization, and

$$
 Q_K(k,l)=C(k)-C(l)+O_K(X L^2/W).
 \tag{8}
$$

This error is uniform and tends to zero. Using only the final, normalized two-height formula of the companion draft would give a weaker error.

Set $N=\lceil4T/W\rceil$. For each $p\le P$ and $j\ge2$ with $p^j\le 10X$, choose $n$ with

$$
 N\le n<N+2p^{j-1},\qquad v_p(n)=j-1 .
$$

Of the first two multiples of $p^{j-1}$ at least one works. Both pairs $(n,n+1)$ and $(pn,p(n+1))$ have relative gap $1/n\le W/(4T)$ and largest index at most $pN+2p^j\le25X$ eventually. Define

$$
 U_j(p)=\frac{Q_K(pn,p(n+1))-Q_K(n,n+1)}{\log p}.
$$

Since $C(pm)-C(m)=\Lambda_K(p^{1+v_p(m)})-d\log p$ and $p\nmid n+1$, equation (8) gives

$$
 U_j(p)=\lambda_j(p)-\lambda_1(p)+o(1)
       =\sum_{\substack{f\mid j\\ f>1}} f g_f(p)+o(1)
 \tag{9}
$$

uniformly. Round to the nearest integer $b_j(p)$ **before** inverting and set $b_1(p)=0$. The factor ten in the auxiliary range $p^j\le10X$ will cover all the corrections in Section 4. For every eligible $f>1$,

$$
 f g_f(p)=\sum_{\substack{j\mid f\\ j>1}} \mu(f/j)b_j(p).
$$

The smaller divisors lie in the same allowed range. In particular the inversion never accumulates errors from unrounded moments.

## 4. The missing degree-one term

Subtracting the two twists in (9) removes $g_1(p)$ identically. A different average restores it. Set

$$
 A_p=\frac1N\sum_{n=N}^{2N-1}
      \left(\frac{1}{p\log p}\sum_{h=0}^{p-1} Q_K(pn,pn+h)
           - b_{1+v_p(n)}(p)\right).
$$

All pairs satisfy (8) since $h/(pn)<1/N$ and $pn+h<2pN\le10X$. The subtracted integers are known exactly from (9), since $p^{1+v_p(n)}\le pn<2pN\le10X$. We claim that, uniformly in $p\le P$,

$$
 A_p=g_1(p)-1+o(1).
 \tag{10}
$$

**Proof.** Let $\overline C(Y)=Y^{-1}\sum_{Y\le n<2Y}C(n)$ for positive integers $Y$. The blocks $pn,\ldots,pn+p-1$ partition $[pN,2pN)\cap\mathbb Z$. For each $n$ with $j=1+v_p(n)$ we have

$$
 \frac{C(pn)-C(n)}{\log p}-b_j(p)
 =\lambda_j(p)-d-(\lambda_j(p)-\lambda_1(p))=g_1(p)-d.
$$

Thus by (8),

$$
 A_p=\frac{\overline C(N)-\overline C(pN)}{\log p}
       +g_1(p)-d
       +O_K(X L^2/W).
 \tag{11}
$$

The ordinary number field factorial estimate is

$$
 \sum_{m\le Y}B(m)
 =\sum_{a\le Y}\Lambda_K(a)\lfloor Y/a\rfloor
 =Y\log Y+c_K Y+o_K(Y).
 \tag{12}
$$

This is [Diaz and Normanyo, Theorem 1.1](https://arxiv.org/pdf/2603.13720#page=2) with no excluded primes, their function $f(\mathfrak p)=\mathrm N\mathfrak p$ and $c=1$. Alternatively, the classical fixed-field prime ideal theorem gives $\sum_{m\le y}\Lambda_K(m)=y+O_K(y\exp(-c\sqrt{\log y}))$ for some $c>0$. By partial summation $\sum_{m\le Y}\Lambda_K(m)/m=\log Y+c'_K+o(1)$. The fractional-part term $Y^{-1}\sum_{m\le Y}\Lambda_K(m)\{Y/m\}$ tends to $\int_0^1\{1/t\}\,dt$ by the prime ideal theorem on each fixed interval in $[\delta,1]$, Riemann approximation there and an $O_K(\delta)$ bound below $\delta$ as $Y\to\infty$. This also proves (12).

Subtract $d\log(Y!)$ and difference at $2Y,Y$ to get $\overline C(Y)=(1-d)\log Y+c''_K+o_K(1)$. Changing the endpoint convention costs $O_K(\log(2Y)/Y)$. Since $N\to\infty$, the error tends uniformly to zero at every $Y\ge N$. Thus the first fraction in (11) is $d-1+o(1)$ even for growing $p$. No prime ideal theorem in a short interval is involved.

Substitution into (11) proves (10). Rounding $1+A_p$ gives $g_1(p)$ without knowing $d$ in advance, including at ramified primes. $\square$

Finally, put $Y=\lfloor\sqrt L\rfloor$. Eventually $Y\le P$, $Y^Y\le X$ and $Y\ge d$. For all sufficiently large $T$,

$$
 d=\max_{p\le Y}\ \sum_{1\le f\le Y} f g_f(p).
$$

Indeed every sum is at most $d$ and equality holds at any unramified prime once all degrees are included. Only finitely many primes ramify. This proves Theorem 1.

**Endpoint for rounding with exact input.** For this conclusion alone, one may replace $XL^2=o(W)$ by $W\ge A_K XL^2$ for a sufficiently large constant $A_K$ depending on the fixed field, keeping $W=o(T)$, $X\ge\sqrt T$ and $P=XW/T$. Indeed, let $c_K^*>0$ bound the implied constant in (8) for all the pairs used in Sections 3 and 4. This bound only requires $W\le T$ and $40X\le T$ once $T$ is large. Choose $A_K\ge 16c_K^*/\log 2$. The error before rounding the four-term statistic in (9) is at most $2c_K^*/(A_K\log 2)\le 1/8$. With the correction integers then exact, the contribution of (8) to (11) is at most $c_K^*/(A_K\log 2)\le 1/16$. The error from (12) still tends uniformly to zero, since $N\to\infty$. Both roundings are therefore valid. The degree calculation still works because $P\ge A_K L^2$. Taking $X=\sqrt T$ gives the window length $A_K\sqrt T L^2$. No value of $A_K$ is asserted. The vanishing errors, limiting vectors and perturbation estimates elsewhere in this paper retain (1).

## 5. Multiplicity differences and relations among fields

**Proof of Theorem 2.** For arithmetically inequivalent fields there is a fixed unramified prime $p$ and $j\ge2$ with unequal integers on the right of (9). To see this, suppose all the counts with $f>1$ agreed at all primes unramified in a common Galois closure. Let $\chi_K,\chi_{K'}$ be the two permutation characters of its group on the embeddings. Then $\chi_K-\chi_{K'}$ equals $d_K-d_{K'}$ at every Frobenius class, hence everywhere by Chebotarev. Both actions are transitive, so both characters have average one. The constant difference vanishes. The permutation characters then agree, giving arithmetic equivalence by Artin formalism. Equivalently, apply [Perlis's criterion as stated by Mantilla-Soler, Theorem 1.3](https://nyjm.albany.edu/j/2019/25-25p.pdf#page=2) to the resulting cycle types. Inverting (9) gives the desired contrapositive.

Fix this $p,j$ and now choose $n$ in $[\sqrt T,\sqrt T+2p^{j-1})$ with the same valuation. All four indices are comparable to $\sqrt T$ with constants depending on $p,j$. The relative gap condition holds by (1), and (8) remains valid with a fixed larger implied constant in the upper bound for the indices. For $k\asymp_{p,j}\sqrt T$ each zero contributes $O_{p,j}(\sqrt T L/W)$ per unit multiplicity to a normalized comparison by (5) and $v-u\ge W/(2l)$. The difference of the two values of $U_j(p)$ has absolute value at least $1/2$ for all sufficiently large $T$. It follows that

$$
 \sum_{\substack{T<\Im\rho\le T+W\\\zeta(\rho)\ne0}}
        |m_K(\rho)-m_{K'}(\rho)|
       \gg_{K,K'} W/(\sqrt T L),
$$

summing over the union of distinct points. At each ordinate the total multiplicity of both fields is $O_{K,K'}(L)$ by (4). This proves the asserted count of distinct ordinates. The converse follows from equality of the zeta functions. $\square$

**Corollary 4 (finite families).** Let $K_1,\ldots,K_r$ be fixed fields with permutation characters $\chi_i$ on a common Galois group $G$. For all sufficiently large $T$ under (1), the linear relations over $\mathbb C$ among the columns of the matrix

$$
 (m_{K_i}(\rho))_{\rho,i},\qquad
 T<\Im\rho\le T+W,\quad \zeta(\rho)\ne0,
$$

where rows run over the union of the zero sets after deletion, are exactly the relations among $\chi_i-1$.

**Proof.** A relation among the characters is a complex combination of rational relations since their values are integers. For an integral relation with coefficients $a_i$, Artin formalism gives $\prod_i\zeta_{K_i}^{a_i}=\zeta^{\sum_i a_i}$. Taking orders outside the zero set of $\zeta$ gives a column relation. Conversely, for each nonidentity conjugacy class of $G$, choose a fixed unramified prime $p$ with that class and let $j$ be the order of its Frobenius $g$. Use the same $n$ for all fields in (9). The vector of **unrounded** statistics belongs to the row space, as the real part in $Q_K$ acts on scalar weights and each multiplicity is real. Its limit is $(d_i-\chi_i(g))_i$ by the cycle types. The vectors of these limits have the same annihilator as the functions $\chi_i-1$. Indeed a combination of the $\chi_i$ is constant if and only if it equals its average. Select a basis of the limit vectors. A nonzero minor remains nonzero for all sufficiently large $T$, giving the reverse rank inequality. This argument works even for relations whose coefficients might vary with $T$. $\square$

## 6. Location errors

For Theorem 1, one may move each supplied zero by at most $\tau=1/(TL)$ in the complex plane and use the perturbed ordinates in the interval tests. Assume one supplied location per required copy, with no spurious entries. Copies of exact common zeros may also be supplied. We measure precision in the input locations only and use exact arithmetic for the subsequent formulas.

To check this, apply (5) at the relevant heights, allowing a distance $O(1/L)$ outside the critical strip with a sufficiently small absolute constant. By Cauchy's estimate on circles of radius $1/(10L)$ the derivative of $k^s\zeta(s)$ at points within $T^{-1}$ of the strip in the window is $O((\sqrt T+k)L^2)$. The $O_K(W L)$ points by (4) contribute a total change $O_K(\tau X L^3)$ after normalization in (8). At either end of each subinterval at most $O_K(L)$ copies can cross the endpoint, giving an additional $O_K(XL^2/W)$. Both errors tend to zero by (1). When $W=O(T/L)$, one can even take $\tau=1/T$ since $X L^3/T=(XL^2/W)(WL/T)=o(1)$. A common zero originally contributes exactly zero, so the same estimate applies if a perturbed copy is included. The averages in (11) do not magnify a uniform error. Completeness of a numerical zero list requires separate certification.

## 7. Finite checks and scope

For the two cubics $x^3-x-1$ and $x^3+x+1$, the residue-degree lists above $3$ are $(3)$ and $(1,2)$. At $p=3$, $j=2$, $n=3$, the four-index comparison before division by $\log 3$ is therefore $0$ and $2\log 3$, respectively. Their difference is $-2\log 3$. This differs from the single coefficient difference $B_{-23}(3)-B_{-31}(3)=-\log 3$ in the companion draft.

The [finite replay](check_local_window_v01.py) runs from the repository root with Python 3.10 or later and the standard library. It imports the two independent coefficient computations in [the earlier replay](check_coefficients.py).

~~~sh
python -B -S paper/equivalence/check_local_window_v01.py
~~~

Expected output

~~~text
D=-23: four-term=449, endpoints=2694, blocks=66, p=n=3 ratio=1, finite rounding misses (N,p)=[(4, 2)]
D=-31: four-term=449, endpoints=2694, blocks=66, p=n=3 ratio=9, finite rounding misses (N,p)=[(4, 2)]
local pattern/prime tests=264
interval containment tests=2224
~~~

For each field the program checks (9) in exponentiated form for every $p\mid n$ with $p(n+1)\le1024$. It compares the finite sums at matched cutoffs on both sides of integer endpoints, and checks the block decomposition in (11) by exact rational products. The block tests also substitute $C(k)-C(l)$ for $Q_K(k,l)$ in (10). At $N=4$, $p=2$ the finite average gives the wrong rounded degree-one count in both fields. The other 65 tested blocks per field give the expected count. This illustrates why a sufficiently long block is required even without contour errors.

Separate tests verify divisor inversion and the degree-one correction for all nonempty multisets of degrees of total at most seven at six primes. The containment tests use $T=t^8$, $W=t^6$, $X=t^5$ at five integer values of $t$. These tests concern finite identities. They do not evaluate high zeros, prove the analytic estimates or establish a usable starting height.

**Lean scope.** In [LocalWindow.lean](../../LocalWindow.lean) and [LocalWindowMean.lean](../../LocalWindowMean.lean), the height unit is $2\pi$, so the moment at $t$ is $\Re M_k(2\pi t)$ and the window parameters there are $T/(2\pi),W/(2\pi)$. Given a uniform error bound covering the remainder of (3) and $k|D_K(k)|$, the coefficient identities and the required finite inequalities, `LocalWindow.Estimate.error` and `LocalWindow.Estimate.recover` handle the two-twist estimate and the higher degrees. The second file's `Estimate.defectAt_exact` verifies the block corrections. Its `Estimate.recover_all` includes the degree-one count given a finite bound on the block mean difference in (11). For $p\le P$ and $p^J\le X$, the index budget $40X$ covers both $6pN$ and $p(N+1)+2p^J$ used in these finite reductions.

The integer selected by Lean may lie in $(N,N+2p^{j-1}]$ instead of $[N,N+2p^{j-1})$. Both choices give the same count and the same open-left, closed-right height window. The largest necessary twist is still bounded by $p(N+1)+2p^j$. The theorem `window_recovery` supplies simultaneous recovery under the moment and average hypotheses. Theorems `degree_recovery`, `eventual_separation` and `ordinate_bound` give the maximum rule (given an unramified prime and the degree formula), eventual distinction and the lower bound on the number of distinct ordinates given the stated weight and multiplicity bounds. [LocalWindowScales.lean](../../LocalWindowScales.lean) turns (1) and the assumed error estimate into the needed limits. Run `lake build` at the root to include the [axiom audit](../../LocalWindowAudit.lean).

The analytic estimates (3) and (12), the arithmetic interpretation of the coefficients and the Galois arguments are paper proofs. OpenAI Codex assisted with the argument, literature comparisons, implementation and writing. The draft has not been externally refereed.
