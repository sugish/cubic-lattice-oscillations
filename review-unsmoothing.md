# From the smoothed zero sum to integer excursions

Fix either field of discriminant $`-23`$ or $`-31`$. For the factorial index and for the least-common-multiple lattice with any fixed $`h>0`$, the phase, sign and rounding arguments preserve the claimed coefficient $`1`$ in the two one-sided bounds on the $`\sqrt n\log\log\log n`$ scale. This AI-assisted proof check takes the two mixed first moments and the respective smoothed Perron formulas as inputs. The calculation below makes explicit the dependence on the cutoff and the order of limits. [Factorial theorem](main-theorem.en.md) · [Fixed-shift proof](weight-shift-rate.md) · [Mixed-moment check](review-mixed-moment.md)

## Signs of the smoothed sums

Let $`A(u)=e^{-u/2}b(e^u)`$ in the factorial case, where $`b`$ is the centered floor sum in the factorial theorem. For the shift take $`A(u)=e^{-u/2}S_h^{\Psi^*}(e^u)`$, where $`\Psi^*`$ uses the log-derivative coefficients at prime powers. In the branch where only critical-line poles contribute, put $`\rho=1/2+i\gamma`$. The numerators $`w_\gamma`$ are respectively $`\zeta(\rho)`$ and $`L^*(\rho+h)`$. Sum once per distinct positive ordinate, giving it multiplicity $`m_\gamma`$. With $`k`$ smooth, even, nonnegative, of mass one and supported on $`[-1,1]`$, set $`\widehat k(t)=\int k(v)e^{itv}\,dv`$ and

```math
Z_T(y)=2\Re\sum_{\gamma>0}\frac{-m_\gamma w_\gamma}{\rho}
                         \widehat k(\gamma/T)e^{i\gamma y}.
```

Write $`U(t)=\sum_{0<\gamma\le t}m_\gamma w_\gamma`$. The input $`\Re U(t)=t\log t/\pi+O(t)`$ gives the coefficient and sign. Replacing $`-1/\rho`$ by $`i/\gamma`$ costs $`O(1)`$ in the sum. Indeed $`|w_\gamma|\ll(1+\gamma)^a`$ with $`a=1/4+\varepsilon`$ for the factorial statistic by convexity, and $`a=\varepsilon`$ for the fixed shift under the individual GRH. In both cases choose $`0<a<1`$. The number of ordinates per unit interval, counted with multiplicity, is $`O(\log(2+t))`$ by the fixed-conductor zero-counting formula. [Lagarias, Theorem 2.1(4)](https://arxiv.org/html/math/0404394#S2) · [Shifted growth estimate](weight-shift.md)

For $`y=\pm1/T`$ the real part of $`U`$ is integrated against $`\mp2g(t/T)/T`$, where $`g(v)=\widehat k(v)\sin(v)/v`$. Integration by parts against the $`O(t)`$ error costs $`O(1)`$ since $`\int_0^\infty v|g'(v)|\,dv<\infty`$. In the main term the substitution $`t=Tv`$ gives $`\mp(2/\pi)\log T\int_0^\infty g(v)\,dv+O(1)`$. Inserting an Abel factor $`e^{-sv}`$, interchanging the integrals, and evaluating the inner integral gives the mean of $`\arctan((1+x)/s)`$ and $`\arctan((1-x)/s)`$ at $`x\in[-1,1]`$. For $`|x|<1`$ this tends to $`\pi/2`$, and the endpoints have zero $`k(x)\,dx`$ mass. Thus $`\int g=\pi/2`$.

The imaginary part of $`U`$ is integrated against $`-2\widehat k(t/T)\cos(t/T)/t`$. Above a fixed positive height below the first ordinate its derivative is $`O(t^{-2})`$, uniformly in $`T`$. The manuscript's $`\int_2^\infty|\Im U(t)|t^{-2}\,dt<\infty`$ therefore gives $`Z_T(\pm1/T)=\mp\log T+O(1)`$. Even $`\Im U(t)=o(t)`$ would suffice for a leading coefficient of one. Up to $`T`$ the integral of the error is then $`o(\log T)`$, and beyond $`T`$ the derivative is $`O(t^{-2}(t/T)^{-2})`$ by rapid decay. Both signed estimates survive this weaker error.

## Reproducing both signs at large times

Fix $`0<\eta<1/2`$, set $`R=T^{1+\eta}`$ and $`Q=\lceil T^2\rceil`$. For the $`\ell\ll R\log(2R)`$ distinct ordinates up to $`R`$, place the multiples $`j(T\gamma/(2\pi))_{\gamma\le R}`$, $`0\le j\le Q^\ell`$, in $`Q^\ell`$ equal boxes modulo one. The difference of two points in one box gives a single $`Y=Tj`$ satisfying

```math
T\le Y\le TQ^\ell,\qquad
\max_{\gamma\le R}|e^{i\gamma Y}-1|\le 2\pi/Q .
```

The shift error from these ordinates is $`O(Q^{-1}R^a\log(2R))`$. At any phase the absolute tail beyond $`R`$ is $`O_M(T^MR^{a-M}\log(2R))`$. These follow by summing the unit-interval bound against $`t^{a-1}`$ in the first range and $`t^{a-1}(t/T)^{-M}`$ in the second. Choose $`\varepsilon`$ small and then $`M>(1+\eta)a/\eta`$. Both errors tend to zero. The time bound holds regardless of rational relations among the ordinates.

Evaluate the Perron formula for $`J_T(y)=\int k(v)A(y+v/T)\,dv`$ at $`y=Y\pm1/T`$. Its stated remainder tends to zero since $`Y\ge T`$. The factorial error is $`O((1+y)e^{-y/2}+e^{-3y/4}T^{3/4}\log(2T))`$. The shifted error is $`O_{h,\varepsilon,k}(e^{-ry}T^\varepsilon\log(2T))`$, where $`r=\min(h/2,1/4)>0`$ is fixed. Consequently $`J_T(Y-1/T)\ge\log T-O(1)`$ and $`J_T(Y+1/T)\le-\log T+O(1)`$. The small phases used above are evaluations of the convergent series $`Z_T`$. [Factorial smoothed formula](factorial-oscillation-rate.md) · [Shifted smoothed formula](weight-shift-rate.md)

The support of $`k`$ confines the first average to $`[Y-2/T,Y]`$ and the second to $`[Y,Y+2/T]`$. A probability average bounded below by $`B`$ has some value at least $`B-1`$, and the reversed inequality follows by negating the function. This argument also works at jumps without requiring an extremum to be attained. There are thus points $`u_+,u_-`$ in these respective intervals with $`\pm A(u_\pm)\ge\log T-O(1)`$.

## Returning to the integer lattice

For either point write $`x=e^u`$, $`n=\lfloor x\rfloor`$. Then $`n\to\infty`$ with $`T`$ and, for sufficiently large $`T`$,

```math
0<\log_3 n=\log\log\log n\le\log\log(Y+2)
 \le(1+\eta)\log T+O_\eta(\log\log T).
```

The last inequality follows from $`\log Y\le\log T+\ell\log Q`$. In the shifted case every term of the sum changes only at a product of integers, so $`S_h^{\Psi^*}(x)=S_h^{\Psi^*}(n)`$. For $`b(x)`$, every floor is constant on $`[n,n+1)`$ and $`b(n)-b(x)=G(1)(x-n)=O(1)`$. In either one-sided inequality the signed witness is positive after multiplication by its chosen sign. Changing its normalization from $`\sqrt x`$ to $`\sqrt n`$ multiplies it by $`\sqrt{x/n}\ge1`$.

For the factorial lattice, $`D_n-c_qn=b(n)+O_q(\sqrt n)`$. For the weighted lattice, $`S_h^{\Psi^*}(n)-S_h(n)=L^*(1/2+h)\sqrt n+o_{q,h}(\sqrt n)`$. Thus both replacements cost $`O_{q,h}(1)`$ after division by $`\sqrt n`$. Each sign gives a limsup of at least $`1/(1+\eta)`$ for the corresponding signed sequence divided by $`\sqrt n\log_3 n`$. First take the limsup at fixed $`\eta`$, and then send $`\eta`$ to zero. This proves the two inequalities for every fixed $`h>0`$ and separately in each field. The time and the constants in the error may depend on $`h`$. [Factorial correction](main-theorem.en.md) · [Prime-power convolution correction](weight-main-term.md)

## Other zero configurations and the endpoint

The factorial argument above covers the case in which $`\zeta`$ cancels every pole from a zero of $`L`$ to the right of $`1/2`$ and hence also its reflection on the left. For the fixed shift it covers the individual GRH branch. Otherwise a nonreal pole at $`\beta+i\gamma`$, $`\beta>1/2`$, survives in the relevant transform. For the shift, advance along a chain of zeros in increments of $`h`$ until the translated numerator is nonzero. If $`C`$ is smaller than the modulus of the surviving residue, eventual nonnegativity of $`Cx^\beta\mp b(x)`$ or of the analogous shifted quantity contradicts the residue bound for its Mellin transform. Real-axis regularity above $`\beta`$ is needed here and is checked for both fields. The floor and $`O(\sqrt n)`$ estimates above transfer these larger excursions to integers as well. [Landau argument](index-landau.md) · [Shifted poles and real-axis positivity](weight-shift-unbounded.md)

At $`h=0`$, the convolution identity $`L^*(-(L^*)'/L^*)=-(L^*)'`$ gives $`S_0^{\Psi^*}(n)=\sum_{d\le n}a(d)\log d=O_q(n^{1/3}\log(2n))`$. The prime-power correction has sign $`S_0^{\Psi^*}(n)-S_0(n)\sim L^*(1/2)\sqrt n`$. Replaying the central-value enclosures gave $`0.1377<L^*_{23}(1/2)<0.1378`$ and $`0.1786<L^*_{31}(1/2)<0.1787`$. The negative limit for $`S_0(n)/\sqrt n`$ follows separately in each field. [Convolution estimates (1)–(3)](weight-main-term.md) · [Central-value calculation](weight_shift.py)
