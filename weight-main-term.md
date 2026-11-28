# テータ係数で重み付けした格子指数の平方根主項

$q=23,31$ について、三次体 $K_q$ の標準表現の $L$ 関数から $q$ の局所因子を除き、$L^*(s)=(1-q^{-s})L_{\tau_q}(s)=\sum a(n)n^{-s}$ とする。$P(y)$ は最小公倍数格子で実現した和 $\sum_{p^k\le y,\,p\ne q}\tau(g_p)\log p$ とする。各固定体で、ある $c>0$ について無条件に
```math
 \boxed{\displaystyle
 S(X)=\sum_{d\le X}a(d)P(X/d)
   =-L^*(1/2)\sqrt X+O\!\left(\sqrt X e^{-c\sqrt{\log X}}\right).}
```
平方自由の法で実現した素数だけの和 $P_{\rm pr}(y)=\sum_{p\le y,\,p\ne q}\tau(g_p)\log p$ を使っても同じ主項となる。いずれも十分大きい全ての $X$ で負である。一方、テータ係数に $\mu^2(d)$ を掛けると、どちらの法でも平方根項の係数は 0 となる。[格子指数と有限和の対応](index-inversion.md)・[判別式 −31 の対応](index-second-field.md)

| 三次体の判別式 | $L^*(1/2)$ の包含区間 |
|---:|---:|
| −23 | $0.137747244241399620096323757497100359\ \pm 2.8\cdot10^{-37}$ |
| −31 | $0.1786405137010836369879664142109\ \pm 3.4\cdot10^{-32}$ |

## 二つの楕円の誤差

$a_0(n)$ を $q$ の因子を含む係数とする。これは判別式 $-q$ の主形式と非主形式の表現数の差の半分である。どちらの楕円でも $Q\le y$ の点数は
```math
  \#\{v\in\mathbf Z^2:Q(v)\le y\}
       =\frac{2\pi}{\sqrt q}\,y+O_q(y^{1/3})\qquad(y\ge1)
```
となる。実際、$R=\sqrt y,\ E=\{Q\le1\}$ とし、単位円板に支えを持つ非負の滑らかな積分 1 の核を半径 $\epsilon$ に縮める。$RE$ の指示関数は $(R\pm C_E\epsilon)E$ の指示関数をその核で平滑化した二つの関数で上下から挟める。円板の Fourier 変換は $J_1(2\pi|\xi|)/|\xi|$ 型で、$|J_1(t)|\ll t^{-1/2}$ と線形変換から $|\widehat{\mathbf1}_E(\xi)|\ll_E(1+|\xi|)^{-3/2}$。Poisson 和公式の非零周波数は
```math
 \ll R^{1/2}\sum_{0\ne k\in\mathbf Z^2}|k|^{-3/2}(1+\epsilon |k|)^{-3}
 \ll R^{1/2}\epsilon^{-1/2}.
```
面積の増減は $O(R\epsilon)$ なので $\epsilon=R^{-1/3}$ で結論を得る。二つの面積は等しく、$a(n)=a_0(n)-[q\mid n]a_0(n/q)$ を適用して
```math
 A(y)=\sum_{n\le y}a(n)\ll_q y^{1/3},\qquad
 \sum_{n\le y}|a(n)|\ll_q y,\qquad
 \sum_{n\le y}a(n)\log n\ll_q y^{1/3}\log(2y).
 \tag{1}
```
絶対値和は二つの楕円の点数の和、最後の式は部分和分による。従って $\sum a(n)n^{-1/2}$ が通常の順序で $L^*(1/2)$ に収束する。[二次形式とテータ係数](index-cancellation.md)・[Fourier 変換による平面格子点評価](https://arxiv.org/abs/1909.03439)

## 補正を畳み込む

$\Psi(y)=\sum_{p^k\le y,\,p\ne q}\tau(g_p^k)\log p$ とする。$H(y)=\Psi(y)-P(y)$ について、平方素数冪の主成分は $2\sum_{p\le\sqrt y,\,\chi_q(p)=-1}\log p$。固定法の素数定理と三次以上の冪の評価により
```math
 H(y)=\sqrt y+O_q(\sqrt y\,e^{-b\sqrt{\log(2y)}}),\qquad
 \sum_{m\le y}|\Delta H(m)|\ll_q\sqrt y\quad (y\ge1).
 \tag{2}
```
素数だけの法でも (2) が成立する。実際 $P-P_{\rm pr}$ の平方項は $\sum_{p\le\sqrt y}\tau(g_p)\log p$。三次体と有理数体の素イデアル定理の差および高い冪の除去により、これは $O_q(\sqrt y\,e^{-b'\sqrt{\log(2y)}})$。残る三次以上の冪は $O(y^{1/3}\log(2y))$。符号付きの $H=\Psi-P_{\rm pr}$ の全変動も、二次以上の素数冪の絶対値を足せば $O(\sqrt y)$ となる。[補正の主項](index-inversion.md)・[二体の固定体素数定理の適用](index-second-field.md)

使う畳み込み評価を示す。$u(n)$ が $\sum_{n\le y}u(n)\ll y^\theta$（ある $\theta<1/2$）、$\sum_{n\le y}|u(n)|\ll y\log^B(2y)$ を満たすとする。$H(y)=k\sqrt y+O(\sqrt y\,e^{-b\sqrt{\log(2y)}})$、$\sum_{m\le y}|\Delta H(m)|\ll\sqrt y\log^D(2y)$ ならば、ある $b_1>0$ に対し
```math
 \sum_{n\le X}u(n)H(X/n)
 =k\sqrt X\sum_{n\ge1}\frac{u(n)}{\sqrt n}
      +O\!\left(\sqrt X\,e^{-b_1\sqrt{\log X}}\right).
 \tag{3}
```
実際、$Y=\exp(\eta\sqrt{\log X})$ とし、$n\le Y$ では $H(X/n)$ を展開する。誤差は $\ll\sqrt X\,Y^{1/2}\log^B(2Y)e^{-b\sqrt{\log(2X/Y)}}$、主項の $n>Y$ の打切り誤差は $\ll\sqrt X\,Y^{\theta-1/2}$。元の和の $n>Y$ 部分では先に $m\le X/Y$ を固定し、$Y<n\le X/m$ の和を $O((X/m)^\theta)$ で抑える（ここで $0\le\theta<1/2$ を取れる）。$|\Delta H|$ の部分和分から、この寄与は $\ll\sqrt X\,Y^{\theta-1/2}\log^D(2X)$。十分小さい $\eta>0$ で三つの誤差を吸収できる。

$L^*(-(L^*)'/L^*)=-(L^*)'$ より、有限恒等式 $\sum_{n\le X}a(n)\Psi(X/n)=\sum_{n\le X}a(n)\log n$ が成り立つ。(1)–(3) が冒頭の主項を与える。留数でも係数を検算できる。$P$ の増分の Dirichlet 級数を $V$、$H$ の増分のものを $J$ とすれば $L^*V=-(L^*)'-L^*J$。$J(s)=G_1(2s)-G_\chi(2s)+E(s)$ で $G_h=-(L_h^*)'/L_h^*$、$E$ は $\Re s>1/3$ で絶対収束する。素数平方の係数が $1-\chi(g_p)$ で一致し、それ以外の差は三次以上の冪に支えを持つためである。従って $L^*V$ の $s=1/2$ における留数は $-L^*(1/2)/2$、部分和の Perron 核 $1/s$ を含めた留数は $-L^*(1/2)$。部分和の漸近式には (3) の誤差評価を使った。

## 重みを平方自由の整数に制限した場合

$B(s)=\sum\mu^2(n)a(n)n^{-s}$、$r(u)=1/\zeta_{K_q}^*(u)$ とすると
```math
 B(s)=L^*(s)Z(s)r(2s)
```
となり、$Z$ は $\Re s>1/3$ で絶対収束する Dirichlet 級数である。実際、$t=p^{-s}$, $a_p=\tau(g_p)$ とおくと、非分岐な $B/L^*$ の各因子は
```math
 (1+a_pt)(1-a_pt+\chi(g_p)t^2)=1-(1+a_p)t^2+a_p\chi(g_p)t^3
```
である。ここで $a_p^2-\chi(g_p)=1+a_p$ は三つの共役類で成り立つ。$\zeta_{K_q,p}(2s)$ の $t^2$ の係数は $1+a_p$ であり、それを掛けた $Z_p$ の定数以外の項は三次から始まる。$r(2s)$ は $s=1/2$ に単純零点を持ち、上記の極を消す。

この消去を通常の部分和にも移せる。$r(u)$ の係数和は $O(y e^{-b\sqrt{\log(2y)}})$ である。これは固定した数体のイデアルのメビウス和の定理による。例外実零点 $\beta<1$ の項があっても固定体では誤差に吸収でき、$q$ 上の因子の除去で掛かる級数は $\Re u>0$ で絶対収束する。係数絶対値の和はイデアルの計数から $O_q(y)$。$r'(u)$ の係数和にも部分和分により同じ形の指数減衰がある。[Fujisawa–Minamide, Theorem 1.2](https://arxiv.org/abs/1212.4348)

$G_K=G_1+G_\tau$ なので $r(G_1-G_\chi)=r'-r(G_\tau+G_\chi)$。素数だけの法では $\tau(g_p^2)=1-\chi(g_p)+\tau(g_p)$ により $G_\tau(2s)$ が $J(s)$ に追加され、ここは $r'-rG_\chi$ となる。$G_\tau,G_\chi$ の係数和はそれぞれ固定数体の素イデアル定理、固定法の素数定理により $O(y e^{-b\sqrt{\log(2y)}})$ で、絶対値和は $O(y)$。そのような二列の畳み込みの係数和も $O(y e^{-b_2\sqrt{\log(2y)}})$。実際、積が $y$ 以下の組を一方が $\sqrt y$ 以下である二領域に分け、相手側の部分和を用いると失うのは $\sum_{n\le\sqrt y}|b(n)|/n=O(\log(2y))$ の因子だけである。交差する正方形は二つの部分和の積となる。

したがって $r(2s)$、$r(2s)J(s)$ の双方の係数和は $O(\sqrt y\,e^{-b_3\sqrt{\log(2y)}})$、絶対値和は $O(\sqrt y\log^D(2y))$ である。平方に支えを持つ級数では直前の $y$ を $\sqrt y$ に置き換え、$E(s)$ や $Z(s)$ を掛ける際には絶対収束を使う。詳しくは $\Re s=\sigma_0\in(1/3,1/2)$ で絶対収束する因子の添字を $\sqrt y$ で分割すれば、それより先の係数の $n^{-1/2}$ 重み和は $O(y^{-(1/2-\sigma_0)/2})$ である。最後に
$B V= -Z r(2s)(L^*)'-L^*Z r(2s)J(s)$ の各積へ (3) を $k=0$、$u(n)=a(n)\log n$ または $a(n)$ として適用する。(1) から両方で例えば $\theta=3/8$ が使える。これで $\sum_{d\le X}\mu^2(d)a(d)P(X/d)=O(\sqrt X e^{-c'\sqrt{\log X}})$ および $P_{\rm pr}$ の同じ評価が得られる。

## 中心値の区間検算

$h=2\pi/\sqrt q$ とすると、二次形式のテータ変換で Mellin 積分を $1$ で折り返すことにより
```math
 L^*(1/2)=2(1-q^{-1/2})\sum_{n\ge1}
       \frac{a_0(n)}{\sqrt n}\operatorname{erfc}(\sqrt{hn})
```
となる。テータ変換は各二次形式への Poisson 和公式による。判別式が $-q$ なので行列式は $q/4$ となり、随伴形式は整数の変数交換 $(u,v)\mapsto(-v,u)$ で元の形式と同値である。公開した検算コードは 192 ビット精度の Arb で $1\le n\le90$ の項を加算する。$|a_0(n)|\le d(n)\le n$ と $\operatorname{erfc}(z)\le e^{-z^2}/(\sqrt\pi z)$ より、係数 $1-q^{-1/2}$ を掛ける前の打切り誤差は $2e^{-91h}/(\sqrt{\pi h}(1-e^{-h}))$ 以下である。[中心値の区間検算](weight_shift.py)・[−23 の完全係数](cm/check_cm.py)・[−31 の完全係数](index_second_field.py)
