# How to check the oscillation argument

Review of the manuscript dated 15 December 2026. The original two-field paper and calculation guide are at [commit 5d6b35f](https://github.com/sugish/cubic-lattice-oscillations/tree/5d6b35f3547364d2855a13f9716dad0f672fc952). This note records mathematical and computational cross-checks carried out in separate Codex runs. They share underlying mathematical inputs. External peer review and formal verification remain open.

## 1. Which remainder is measured?

All fields are fixed. Write $H_K=-\zeta'_K/\zeta_K$ and $F_K(n)=\log N(\mathfrak f_K(n))$. A direct increment check gives
$$
 F_K(m)-F_K(m-1)=\sum_{(N\mathfrak p)^j\mid m}\log N\mathfrak p=B_K(m).
$$
Thus $0\le B_K(m)\le d\log m$ and the Mellin transform of the step function is $\zeta(s)H_K(s)/s$. Multiply the three expansions at $1$. Their first terms are $1/(s-1)+\gamma$, $1/(s-1)-\gamma_K$ and $1-(s-1)$. Hence the coefficient of the simple pole is $\gamma-\gamma_K-1$.

At a zero $\rho$ of multiplicity $m_\rho$ the logarithmic derivative has only a simple pole. Its contribution is $r_\rho=-m_\rho\zeta(\rho)/\rho$. A single Riemann zeta zero erases it. For a real zero $0<\beta<1$ this residue is **positive**. Subtract $R_K(x)=\sum_\beta r_\beta x^\beta$ from $F_K(\lfloor x\rfloor)-P_K(x)$ to obtain $E_K(x)$. Without information on real zeros to the right of $1/2$, the uncorrected negative conclusion does not follow by this argument. A central zero costs $O_K(\sqrt x)$.

A useful test is $K=\mathbb Q$. Then $\zeta H_K=-\zeta'$ and $F_K(n)=\log(n!)$. All nontrivial poles disappear and the coefficient predicted by the moment is zero.

## 2. Reconstructing the complex moment (Proposition 2.1)

Use the **opposite** logarithmic derivative for the moment. The residues of $\zeta(s)\zeta'_K(s)/\zeta_K(s)$ above the real axis are $+m_\rho\zeta(\rho)$. An equivalent way to check the left-edge sign is to reflect the completed logarithmic derivative first and then reverse the contour orientation. The result on the upward parameterization, with $a=1+\delta$, is
$$
 \chi(1-a+it)\sum_{m\ge1}\frac{d\log(t/2\pi)+\log\Delta-B_K(m)}{m^{a-it}}
$$
up to an integrated $O_{K,\delta}(U^{a-1/2})$ error. Here $\Delta=|\operatorname{disc}K|$. The real places each give $\log(t/2)$, the complex places $2\log t$, and twice the logarithm of the archimedean constant restores the factor $2\pi$.

* The sign in the exponent matters. Conjugating the integral gives $\Gamma(w)(2\pi)^{-w}(e^{-\pi iw/2}+e^{\pi iw/2})$ at $w=a+it$. The first exponential gives phase $e^{-2\pi i m}=1$ at the saddle $2\pi m$. The other decays exponentially. Apply [Gonek, Lemma 5](https://people.math.rochester.edu/faculty/gonek/papers/5-MVZDrvs.pdf#page=9) in the [form after (18)](https://link.springer.com/article/10.1007/s40315-020-00316-x#Sec3). The coefficients $1$ and $B_K(m)$ satisfy the required subpower bound.
* Integration by parts for the log-weight inserts the value at the saddle at each jump. Both finite sums are real. The factorial term therefore drops out of the imaginary part **before** evaluating its asymptotic. Replacing it prematurely by $X\log X+O_K(X)$ in a complex estimate would lose the power saving needed below.
* The completed zeta logarithmic derivative at $2+it$ bounds the number of ordinates in a unit interval by $O_K(\log(2+|t|))$, including multiplicities. Avoid intervals of radius $c_K/\log(2T)$ around nearby ordinates to find $U\in[T,T+1]$. The top integral and the return to $T$ cost $O_{K,\delta}(T^{1/2+2\delta}\log(2T))$. On the right $B_K(1)=0$, so integration uses the absolutely convergent series with divisor $\log m$ for $m\ge2$.

With $X=T/(2\pi)$ the arithmetic answer is $d\log(\lfloor X\rfloor!)+\lfloor X\rfloor\log\Delta-F_K(\lfloor X\rfloor)$. The coefficient of $X\log X$ is $d-1$. In particular
$$
 \Re M_K(T)=\frac{d-1}{2\pi}T\log T+O_K(T),\qquad
 \Im M_K(T)=O_{K,\epsilon}(T^{1/2+\epsilon}).
$$
This adapts a known contour method, see [Li, §6](https://www.math.ucdavis.edu/~junxian/paper/LargeAutoL.pdf#page=11). It does not invoke a large-value conclusion for an individual zero. Nor does it assume that $\zeta_K/\zeta$ is entire in general.

## 3. Splitting the proof at (1.2)

If an uncancelled nonreal pole $\sigma_0+i\tau$ has $\sigma_0>1/2$, assume either sign is eventually bounded by $Cx^{\sigma_0}$ with $0<C<|r_\rho|$. The nonnegative difference has a Mellin transform convergent to the right of $\sigma_0$ by Landau's argument, since the real axis there has no pole. Compare its modulus at $\sigma+i\tau$ with its value at $\sigma$. After multiplication by $\sigma-\sigma_0$ the limits give $|r_\rho|\le C$. Repeating with the other sign proves both excursions. This gives no control on their separation. A rightmost pole is unnecessary.

In the complementary case the functional equations reflect every off-line cancellation to the other side of the line. Real zeros have already been removed, including $\beta=1/2$. Only positive critical-line ordinates remain in $M_K$. The condition applies to each distinct zero, even when it is multiple. RH for $\zeta_K$ suffices.

## 4. Recovering an ordered pair (Lemmas 4.1 and 4.2)

1. Fix $y,T$ first, smooth the step function with a compactly supported nonnegative even kernel of mass one, then move the contour through good heights. The double pole at $1$ differentiates the kernel as well as the exponential. This exactly matches the smoothed $P_K$. At $0$ the pole has order at most two. At $\Re s=-1/4$ the absolute integrand is bounded for $|t|\ge2$ by a constant times $e^{-3y/4}|t|^{-1/4}\log(2+|t|)(1+|t|/T)^{-M}$. This gives the claimed $T^{3/4}\log(2T)$ factor.
2. Evaluate the **absolutely convergent zero series** at $\pm1/T$. The smoothed arithmetic identity is used only later at $Y\pm1/T$. Replacing $-1/\rho$ by $i/\gamma'$ costs a bounded sum. With $U=\sum m_\rho\zeta(\rho)$ the real part of $i e^{i\sigma u}\,dU$ is $-\sigma\sin u\,d\Re U-\cos u\,d\Im U$. The cosine weight after division by height has derivative $O(t^{-2})$. Use $\Im U=O_K(t^{3/4})$, integrating from below the first positive ordinate. The $O_K(t)$ real error costs $O(1)$ after division by $T$ and partial integration against $g(t/T)$.
3. For a second normalization check insert $e^{-\lambda u}$ into $\int_0^\infty\widehat k(u)\sin(u)\,du/u$. Pairing the frequencies $1\pm v$ gives the average of $\arctan((1\pm v)/\lambda)$. Both approach $\pi/2$ uniformly for $|v|\le1/2$. Removing the damping gives $\pi/2$. Thus the two shifts have main terms $-\sigma(d-1)\log T/2$, including the conjugate-zero factor two.
4. Fix $0<b<c=(d-1)/2$ and $0<\theta<1$ before taking $\eta>0$ with $b(1+\eta)<c$, $\theta(1+\eta)<1$, $\eta<1/2$. Truncate at $R=T^{1+\eta}$ and approximate all phases by the **same** $Y=Tj_0$, with $1\le j_0\le\lceil T^2\rceil^l$ and $l\ll_K R\log R$. The phase loss is $O_K(T^{-2}R^{3/8}\log(2R))$. Rapid decay controls the tail once $M>3(1+\eta)/(8\eta)$. The translated smooth averages, positive first and negative second, have disjoint supports separated by $1/T$ on the log scale.
5. Positivity gives points in the two supports. The floors remain distinct since the gap is $\gg e^Y/T$. The centering change is $O_K(\log n)$ before normalization. The two points obey $\log_2 n_\pm\ll_K T^{1+\eta}(\log T)^2$ and $n_--n_+\ll n_+/T$. This proves both strict signed inequalities on the same sequence of pairs and the exponent $\theta$. It gives neither the endpoint $\theta=1$ nor a pair in every prescribed interval.

## 5. Local transfer and real-axis checks

For Proposition 5.1, exclude every prime dividing the polynomial discriminant. The second generator lies at least as deep as the first at degree-one primes. It is a unit at all higher-degree primes outside the excluded set. Removing the high-degree floors leaves **positive** fractional parts. The predicted shift in the centered lattice error is $-\kappa_K\zeta(1/\ell)n^{1/\ell}$, positive since $0<1/\ell<1$. Here $\ell$ is the least prime divisor of the normal closure degree. Chebotarev is used for a fixed extension and a conjugacy-invariant weight. The contribution with exponent at least $\ell+1$ is $O_K(n^{1/(\ell+1)})$. On $[\varepsilon,B]$, the test function $\{u^{-\ell}\}$ has finitely many jumps and its two tails cost $O(\varepsilon+B^{1-\ell})$ after normalization.

The coefficient counts shift-invariant $G$-orbits on ordered $\ell$-tuples of distinct embeddings. For $S_3$ the three transpositions give $2\cdot3/6=1$. For $C_3$ the two nontrivial elements give $3\cdot2/3=2$. For the paired result choose $b<b'<c$ before absorbing the $O_{K,S}(\sqrt n)$ difference.

For discriminants $-23,-31,-108$, [Shankar, Södergren and Templier, Proposition 3.1](https://doi.org/10.1007/s00222-025-01373-6) supplies the cubic completion. In the first two cases $z=e^{-2\pi t/\sqrt q}<1/3$ for $t\ge1$. The normalized theta series is at least $1-1/3-\sum_{m\ge3}m3^{1-m}=1/12$. For $-108$, total ramification at $2,3$ and splitting type $(1,2)$ at $5$ erase terms $2$ through $6$. With $z<11/20$, the remaining relative tail is below $0.51$. For $-4,8,40$ use alternation or pair the two half-blocks as in Corollary 5.3. These are real nonvanishing arguments, independent of finite sign tables.

## 6. Scope

No defect changing the stated conclusions was identified in these checks. They rely on the cited analytic inputs, in particular the stationary-phase estimate and functional equations. They do not prove the absence of earlier equivalent results, optimality of the constants, or convergence of Lamoureux's unsmoothed integral. The code in [REPRODUCE.md](REPRODUCE.md) checks only the examples.
