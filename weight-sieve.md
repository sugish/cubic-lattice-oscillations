# 平方因子を除いたテータ係数と最小公倍数格子

$`q=23,31`$ とし、$`K`$ はそれぞれ $`x^3-x-1,\ x^3+x+1`$ の三次体、$`a(n)`$ は $`q`$ 上を除いた標準表現のテータ係数、$`P(y)`$ は一つの三次最小公倍数格子の対数差とする。実数の引数では床を取る。$`P`$ は素数冪ごとに一次の Frobenius 跡を繰り返す。累積した対数微分係数を $`\Psi`$ とする。以下では二つの固定体に同じ証明が通る。[判別式 −23 の格子](index-inversion.md)・[判別式 −31 の格子](index-second-field.md)

素数の集合 $`D`$ と $`k\ge2`$ に対し、重みは
```math
 w_{k,D}(n)=a(n)\,\mathbf1_{p^k\nmid n\ \forall p}\,
                     \mathbf1_{p\nmid n\ \forall p\in D},\qquad
 S_{k,D}(X)=\sum_{d\le X}w_{k,D}(d)P(X/d).
```
$`k=\infty`$ は冪の制限を課さない場合とする。

| 篩 | 無条件の上界 | 使う分布評価 |
|---|---|---|
| $`3\le k\le\infty,\ D=\varnothing`$ | $`O_q(\sqrt X)`$、$`k`$ に一様 | 楕円の格子点と Chebyshev 上界 |
| $`k=2,\ D=\varnothing`$ | $`O_q(\sqrt X\log(2X))`$ | 同上と三次体の全イデアル計数 |
| 上の二行で任意の有限集合 $`D`$ を除く | 上界を $`\prod_{p\in D}(1+p^{-1/2})^2`$ 倍 | 同上 |
| $`k=2,\ D=\{p\le(\log X)^b\},\ 0<b<1`$ 固定 | $`O_{q,b}(\sqrt X\exp(-c_{q,b}\sqrt{\log X}))`$ | 固定数体の古典的無零領域と固定法の素数定理 |

最後の評価は $`D=\varnothing`$ や、同じ上限以下の任意の部分集合にも通る。一方、固定した $`3\le k\le\infty`$ と有限 $`D`$ の場合には負の非零主項 $`-c_{k,D}\sqrt X`$ が残る。いずれも個々の素数で三次式を解く操作や GRH を必要としない。

## 楕円の誤差を使って対数を一つ外す

両体の $`A(y)=\sum_{n\le y}a(n)`$ は同じ面積の二つの楕円の格子点数の差と、$`q`$ 上を除く有限補正から得られる。各固定楕円の面積誤差は $`O_q(y^{1/3})`$。実際、半径 $`R=\sqrt y`$ の楕円を半径 $`\epsilon`$ の単位質量の滑らかな関数で畳み込み、半径 $`R\pm C\epsilon`$ で元の指示関数を上下から挟む。零周波数の誤差は $`O(R\epsilon)`$。円板の Fourier 変換は $`J_1(2\pi|\xi|)/|\xi|`$ で、楕円への線形変換と Bessel 関数の減衰から非零周波数 $`\ell`$ の寄与は $`O_M(R^{1/2}|\ell|^{-3/2}(1+\epsilon|\ell|)^{-M})`$。Poisson 和の非零項の合計は $`O(R^{1/2}\epsilon^{-1/2})`$ となる。 $`\epsilon=R^{-1/3}`$ を選ぶ。よって $`A(y)\ll_q y^{1/3}`$。[Guillemin–Sternberg, The lattice point problem](https://math.mit.edu/~vwg/semiclassGuilleminSternberg.pdf)

$`\Delta(y)=\Psi(y)-P(y)`$ は単調非減少で $`\Delta(y)\ll\sqrt y`$。元の畳み込み恒等式により
```math
 \sum_{d\le X}a(d)\Psi(X/d)=\sum_{n\le X}a(n)\log n
 \ll_q X^{1/3}\log(2X).
```
また $`\sum_d a(d)\Delta(X/d)=\sum_m (\Delta(m)-\Delta(m-1)) A(X/m)`$ に部分和分すると $`O_q(X^{1/3}\cdot X^{1/6})`$。従って篩をかける前の $`S_{\infty,\varnothing}(X)\ll_q\sqrt X`$ が従う。[畳み込みと正の補正](index-cancellation.md)

## 篩の局所因子と一様な初等上界

$`p\ne q`$ で $`t=p^{-s}`$、$`a_j=a(p^j)`$、$`\tau=a(p)`$、$`\chi=(p/q)`$ とする。元の局所因子は $`(1-\tau t+\chi t^2)^{-1}`$。篩の重みは $`w=a*h`$ で、補正 $`h`$ の局所因子は
```math
 \begin{cases}
 (1-\tau t+\chi t^2)\sum_{j<k}a_jt^j
   =1-a_k t^k+\chi a_{k-1}t^{k+1},&p\notin D,\\
 1-\tau t+\chi t^2,&p\in D .
 \end{cases}                                                    \tag{1}
```
$`k=\infty,\ p\notin D`$ では 1 とする。$`p=q`$ は常に 1。固有値の絶対値が 1 なので $`|a_j|\le j+1`$。したがって $`k\ge3`$ のよい素数の $`s=1/2`$ における絶対係数ノルムの積は
```math
 \prod_p(1+4p^{-3/2}+3p^{-2})<\infty
```
で一様に抑えられる。各 $`p\ge2`$ で $`(k+1)p^{-k/2}`$ と $`k p^{-(k+1)/2}`$ は $`k\ge3`$ で減少する。有限集合 $`D`$ の局所ノルムは高々 $`\prod_{p\in D}(1+p^{-1/2})^2`$。厳密な有限恒等式
```math
 S_{k,D}(X)=\sum_{r\le X}h(r)S_{\infty,\varnothing}(X/r)            \tag{2}
```
を使うと表の一行目とその有限篩版を得る。特に $`\sum_{p\in D}p^{-1/2}<\infty`$ を満たす無限の固定集合にも同じ証明が通る。

$`k=2,\ D=\varnothing`$ では $`a_2=\tau^2-\chi=1+\tau`$ が三点置換表現の跡になり、各共役類で $`3,1,0`$ を取る。 $`|h|`$ の局所因子は $`1+(1+\tau)t^2+|\tau|t^3`$。従って、$`q`$ 上を除く三次体のゼータ関数を $`\zeta_K^*`$ と書くと
```math
 \sum |h(n)|n^{-s}=\zeta_K^*(2s)\,V(s),\qquad
 V(s)=\sum v(n)n^{-s}\quad(\text{係数の絶対収束は }\Re s>1/3).
 \tag{3}
```
実際、局所多項式に $`\det(1-\mathrm{perm}(g_p)t^2)`$ を掛けると二次項が消え、三次以上の係数は一様有界である。 $`V(1/2)>0`$ は正の局所因子の絶対収束積である。$`C_K(y)=\kappa_*y+O_q(y^{2/3})`$ を $`q`$ を除く整イデアルの計数とする。全イデアルの幾何学的計数から、分岐素数上の有限因子を掛けて得られる。[三次体の計数](index-geometry.md)・[一般のイデアル計数、Sutherland 定理18.9](https://math.mit.edu/classes/18.785/2015fa/LectureNotes18.pdf)

(3) の係数和は $`\sum_{\ell\le x}v(\ell)C_K(\sqrt{x/\ell})`$ なので、任意の $`0<\varepsilon<1/6`$ で
```math
 \sum_{n\le x}|h(n)|=\kappa_*V(1/2)\sqrt x+O_{q,\varepsilon}(x^{1/3+\varepsilon}),
 \qquad
 \sum_{n\le x}\frac{|h(n)|}{\sqrt n}
 =\tfrac12\kappa_*V(1/2)\log x+O_q(1).                              \tag{4}
```
主項の $`\ell>x`$ の尾と誤差項には $`\sum |v(\ell)|\ell^{-1/3-\varepsilon}<\infty`$ を使う。(2) に逐項絶対値を使う方法ではこの対数が実際に生じる。$`p\in D`$ の局所因子を置き換えると、非負の元の局所級数の定数項が 1 なので、切断した絶対ノルムは高々 $`\prod_{p\in D}(1+p^{-1/2})^2`$ 倍である。これで表の二・三行目を得る。また、格子の $`P`$ を $`\Psi`$ に替えた平方自由重みの和には $`O_q(\sqrt X)`$ が通る。(4) と $`\sum a(n)\log n=O_q(X^{1/3}\log(2X))`$ を (2) に入れ、部分和分すればよい。

初等上界だけで、各固定 $`d>1`$ の重みを最終的にゼロにできる。例えば $`k=3,\ D_X=\{p\le\log\log(16X)\}`$ を取ると、$`\prod_{p\in D_X}(1+p^{-1/2})^2\le\exp(4\sqrt{\log\log(16X)})=(\log X)^{o(1)}`$。この可変篩の和は $`O_q(\sqrt X\exp(4\sqrt{\log\log(16X)}))`$ を満たす。各整数 $`d>1`$ の最小素因数がいずれ $`D_X`$ に入る一方、$`w(1)=1`$ である。

## 平方自由篩に対する符号付き評価

平方自由の場合、(1) の符号を保ったまま二次項を比較すると
```math
 \sum h_D(n)n^{-s}=\frac{G_D(s)}{\zeta_K^*(2s)} .                 \tag{5}
```
ここで $`G_D`$ の各局所因子は (1) に $`\det(1-\mathrm{perm}(g_p)t^2)^{-1}`$ を掛けたもの。$`p\notin D`$ で差は三次から始まり、局所分母の根の絶対値は 1 である。固定 $`1/3<\theta<1/2`$ に対して絶対係数ノルムは
```math
 \|G_D\|_\theta:=\sum |g_D(n)|n^{-\theta}
 \le C_{q,\theta}\exp\!\left(C_\theta\sum_{p\in D}p^{-\theta}\right).
 \tag{6}
```
良い因子のノルム $`1+O_\theta(p^{-3\theta})`$ と、除いた因子のノルム $`1+O_\theta(p^{-\theta})`$ を掛ければよい。

$`u(m)`$ を $`1/\zeta_K^*(s)`$ の係数とする。以下で $`E_c(y)=\exp(-c\sqrt{\log(2y)})`$ とし、定数 $`c>0`$ は不等式ごとに小さくしてよい。固定数体の古典的な無零領域から
```math
 \sum_{m\le y}u(m)\ll_q yE_c(y),\qquad
 \sum_{m\le y}|u(m)|\ll_q y,\qquad
 \sum_{m\le y}u(m)/m\ll_q E_c(y).
 \tag{7}
```
二式目はイデアル数による上界である。一式目は $`b=1+1/\log y,\ T=\exp(\sqrt{\log y})`$ の切断 Perron 公式で、極のない $`1/\zeta_K^*(s)`$ を $`\Re s=1-c/\log T`$ へ移して得る。狭めた無零領域では $`|1/\zeta_K(s)|\ll_q\log(2+|\Im s|)`$ である。高さ $`T`$ での近接区間の係数の絶対値は幅 $`O(y/\sqrt T)`$ のイデアル数で抑えられ、$`O_q(y/\sqrt T+y^{2/3})`$。固定した $`q`$ の局所因子はこの領域で有界である。三式目は一式目の部分和分と $`1/\zeta_K^*(1)=0`$ による。[Fujisawa, §3、補題3.3と固定数体の無零領域](https://www.impan.pl/shop/en/publication/transaction/download/product/92224)

二乗の位置に来る補正の係数を $`b(p^j)=(1-\chi(p))\log p`$（$`p\ne q`$）、他を 0 とする。法 $`q`$ の素数定理と、$`j\ge2`$ の Chebyshev 上界から $`\sum_{m\le y} b(m)=y+O_q(yE_c(y))`$、$`b\ge0`$。他方、三乗の位置に来る補正の係数を $`d(p^j)=(1+\chi(p)-\tau(p))\log p`$（$`p\ne q`$）、他を 0 とする。これも非負で $`\sum_{m\le y}d(m)\ll y`$。従って $`\Delta(y)=\sum_{m^2\le y} b(m)+\sum_{m^3\le y}d(m)`$。[二乗・三乗の有限補正](index-inversion.md)・[二つの法の素数定理を使う箇所](index-second-field.md)

$`v=u*b`$ とおく。(7) と $`b`$ の評価から
```math
 \sum_{m\le y}v(m)\ll_q y E_{c'}(y),\qquad
 \sum_{m\le y}|v(m)|\ll_q y\log(2y).                              \tag{8}
```
最初の式では $`u(i)b(j),\,ij\le y`$ を $`i\le\sqrt y`$ と $`i>\sqrt y`$ に割る。前半の主項は $`y\sum_{i\le\sqrt y}u(i)/i`$、誤差は $`O(yE_c(\sqrt y)\sum_{i\le\sqrt y}|u(i)|/i)`$。後半は $`j\le\sqrt y`$ ごとに $`u`$ の部分和の差をとり、$`O(yE_c(\sqrt y)\log(2y))`$ になる。二式目は絶対値を取った畳み込みから得る。

次の評価で平方根スケールの主項が消える。$`c(m)`$ が (8) の二評価を満たし、別の列 $`r(j)`$ が $`\sum_{j\le t}r(j)\ll t^\theta,\ \sum_{j\le t}|r(j)|\ll t\log(2t)`$ を満たすとき、
```math
 \sum_{m^2j\le X}c(m)r(j)\ll \sqrt X E_{c''}(X).                    \tag{9}
```
$`Z=\exp(\eta\sqrt{\log X})`$、$`\eta>0`$ を十分小さくする。$`j\le Z`$ 部分の和は (8) から $`O(\sqrt X E_{c'}(\sqrt{X/Z})\sqrt Z\log(2Z))`$。$`j>Z`$ 部分は先に $`j`$ を足すと $`O(X^\theta\sum_{m\le\sqrt{X/Z}}|c(m)|m^{-2\theta})=O(\sqrt X Z^{-(1/2-\theta)}\log(2X))`$。どちらも (9) の上界に入る。

(5) の $`G_D`$ をいったん取り除くと、篩をかけた $`P`$ の和は次の三つの (9) の組の和差になる。

| 部分 | $`c(m)`$ | $`r(j)`$ |
|---|---|---|
| $`\Psi`$ | $`u(m)`$ | $`a(j)\log j`$ |
| $`\Delta`$ の二乗 | $`(u*b)(m)`$ | $`a(j)`$ |
| $`\Delta`$ の三乗 | $`u(m)`$ | $`\sum_{\ell^3 n=j}d(\ell)a(n)`$ |

一行目は $`L^*(-(L^*)'/L^*)=-(L^*)'`$ を使った。三行目では $`\sum d(\ell)\ell^{-3\theta}<\infty`$ と $`A(t)\ll t^{1/3}`$ から必要な符号付き上界を得る。三行とも $`\sum_{j\le t}|a(j)|\ll t`$ が使える。これは二つの楕円の格子点数の和で抑えればよい。従って三行の各 $`r`$ には (9) の絶対値上界も適用できる。

最後に $`g_D(\ell)`$ を畳み込み、$`\ell\le\sqrt X`$ と $`\ell>\sqrt X`$ に分ける。前者には (9) を適用し、後者には $`\sum_{\ell>\sqrt X}|g_D(\ell)|/\sqrt\ell\le X^{-(1/2-\theta)/2}\|G_D\|_\theta`$ を適用する。結果は
```math
 |S_{2,D}(X)|\ll_{q,\theta}
 \sqrt X\,E_c(X)\exp\!\left(C_\theta\sum_{p\in D}p^{-\theta}\right).
 \tag{10}
```
任意の $`0<b<1`$ で $`b(1-\theta)<1/2`$ となる $`\theta\in(1/3,1/2)`$ を選べる。 $`D\subseteq\{p\le(\log X)^b\}`$ なら $`\sum_{p\in D}p^{-\theta}\ll_\theta(\log X)^{b(1-\theta)}=o(\sqrt{\log X})`$。これで表の最後の評価が従う。平方自由重みが除く二次項の指標 $`1+\tau`$ に対応する $`1/\zeta_K^*(2s)`$ の零が、この改善を可能にする。

特に $`D`$ を $`(\log X)^b`$ 以下の全素数とすると、$`d=1`$ の項は常に $`P(X)`$ で、各固定 $`d>1`$ の項はやがて消える。$`X`$ とともに動く $`d>(\log X)^b`$ の項の合計は (10) だけでは評価できない。$`P(X)`$ 自体は両側に振動し、$`\lvert P(X)\rvert/\sqrt X`$ は無条件に非有界である。すべての $`\varepsilon>0`$ で $`P(X)=O_\varepsilon(X^{1/2+\varepsilon})`$ が成立するかは、この体の $`L_\tau`$ の GRH と同値で、未解決である。[無重み和の振動](weight-oscillation-rate.md)・[同値性](index-inversion.md)

## 三乗因子以上だけを除いた場合に残る主項

固定した $`3\le k\le\infty`$、有限集合 $`D`$ に対し、$`H_{k,D}(s)=\sum h(n)n^{-s}`$ を (1) の積とする。ある $`c>0`$ について
```math
 S_{k,D}(X)=-L^*(1/2)\,H_{k,D}(1/2)\sqrt X+
 O_{q,k,D}\big(\sqrt X E_c(X)\big),\qquad L^*(1/2)H_{k,D}(1/2)>0. \tag{11}
```
まず $`k=\infty,D=\varnothing`$ とする。固定法の素数定理による $`\Delta(y)=\sqrt y+O_q(\sqrt y E_c(y))`$ と $`A(y)\ll y^{1/3}`$ を用いる。$`Z=\exp(\eta\sqrt{\log X})`$ として $`d\le Z`$ の補正は
```math
 \sum_{d\le Z}a(d)\Delta(X/d)
 =\sqrt X\sum_{d\le Z}a(d)/\sqrt d+
   O_q\big(\sqrt X E_c(X/Z)\sqrt Z\big).
```
主項の有限和は部分和分により $`L^*(1/2)+O(Z^{-1/6})`$。この点での Dirichlet 級数の収束は $`A(y)\ll y^{1/3}`$ による。$`d>Z`$ の寄与は $`\delta(m)=\Delta(m)-\Delta(m-1)\ge0`$ として、先に $`d`$ を足すと $`O(X^{1/3}\sum_{m\le X/Z}\delta(m)m^{-1/3})=O(\sqrt X Z^{-1/6})`$。十分小さい $`\eta>0`$ を選び、$`\Psi`$ の寄与 $`O(X^{1/3}\log(2X))`$ から補正を引くと主張を得る。一般の $`k,D`$ では $`1/3<\theta<1/2`$ で (1) の $`\sum|h(n)|n^{-\theta}`$ が有限なので、(2) を $`r\le\sqrt X`$ と $`r>\sqrt X`$ に分け、(10) と同じ計算で (11) を得る。

正の定数も両体で確かめられる。実数 $`0<t<1`$ で元の局所分母は正である。三つの共役類に対し $`a_j`$ は順に $`j+1`$、$`1,0`$ の反復、$`1,-1,0`$ の反復なので、どの長さの $`\sum_{j<k} a_j t^j`$ も正である。従って絶対収束する積 $`H_{k,D}(1/2)`$ は正である。

$`q`$ 上を含む元のテータ係数を $`a_0(j)`$、形式を $`f`$ とする。両体で $`a_0(1)=1,\ a_0(2)=-1,\ |a_0(j)|\le\tau_0(j)\le j`$。$`y\ge1/\sqrt q`$ なら $`z=e^{-2\pi y}\le e^{-2\pi/\sqrt{31}}<1/3`$。従って
```math
 f(iy)\ \ge\ z\left(1-z-\sum_{j\ge3}jz^{j-1}\right)
 \ \ge\ z\left(1-\tfrac13-\tfrac7{12}\right)>0 .
```
二次形式 $`Q`$ の整数 Gram 行列 $`B`$ は $`\det B=q`$、$`\operatorname{adj}(B)`$ は 90 度の回転で $`B`$ に整同値である。Poisson 和による $`\Theta_Q(i/(qy))=\sqrt q\,y\,\Theta_Q(iy)`$ は両形式の差にも通る。従って $`f(iy)>0`$ はすべての $`y>0`$ で成り立つ。$`L_0(1/2)`$ の Mellin 積分は正であり、$`L^*(1/2)=(1-q^{-1/2})L_0(1/2)>0`$ となる。$`L^*(1/2)`$ の値は $`q=23,31`$ の順に $`0.1377472442413996\ldots,\ 0.1786405137010836\ldots`$ である。[二つの中心値の区間証跡](weight-main-term.md)・[篩の有限例と再計算](weight-examples.md)
