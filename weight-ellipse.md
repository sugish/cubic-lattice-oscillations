# 楕円の格子点誤差とテータ係数付き素数和

$`L^*(s)=(1-23^{-s})L_\tau(s)=\sum a(n)n^{-s}`$ とし、$`L_\tau`$ は重さ 1 のエータ積 $`\eta(z)\eta(23z)`$ の $`L`$ 関数とする。$`p\ne23`$ の Frobenius を $`g_p`$、$`S_3`$ の標準指標を $`\tau`$ とする。実数 $`x\ge1`$ で
```math
 P(x)=\sum_{p^k\le x,\ p\ne23}\tau(g_p)\log p,\qquad
 \Psi(x)=\sum_{p^k\le x,\ p\ne23}\tau(g_p^k)\log p,\qquad
 S_H(X)=\sum_{n\le X}a(n)H(X/n).
```
従って $`P(x)`$ は元の最小公倍数格子の単独の対数差である。[算術的な定義と格子との一致](index-inversion.md)

無条件に、固定したある $`b>0`$ について
```math
 S_\Psi(X)=O(X^{1/3}\log(2X)),\qquad
 S_P(X)=-L^*(1/2)\sqrt X+O\!\left(\sqrt X e^{-b\sqrt{\log X}}\right).
 \tag{1}
```
主項の係数 $`L^*(1/2)=0.137747244241399620\ldots`$ は正なので、$`S_P(X)`$ は十分大きい全 $`X`$ で負になる。平方冪の列を厳密に引き離すと、次の三次根項も無条件に得られる。具体的に
```math
 D_2(y)=2\sum_{\substack{p^{2j}\le y,\ j\ge1\\g_p\text{ は互換}}}\log p,
 \qquad
 S_P(X)+S_{D_2}(X)
   =-L^*(1/3)X^{1/3}
       +O\!\left(X^{1/3}e^{-b\sqrt{\log X}}\right)
 \tag{2}
```
で、$`L^*(1/3)=0.071708999581160737\ldots`$。以下の素数和はすべて 23 を除く。$`D_2`$ を計算するには二次指標 $`\chi(p)=(p/23)=-1`$ を検査すればよい。

## 楕円を平滑化して境界の誤差を減らす

$`Q_0(u,v)=u^2+uv+6v^2,\ Q_1(u,v)=2u^2+uv+3v^2`$。各 $`E_j=\{Q_j\le1\}`$ の面積は $`2\pi/\sqrt{23}`$。$`a_0(n)`$ を完全な $`L_\tau`$ の係数とすると、$`a_0(n)`$ は二つの形式による表現数の差の半分で、$`A(x)=\sum_{n\le x}a(n)=A_0(x)-A_0(x/23)`$、$`A_0(x)=\sum_{n\le x}a_0(n)`$ である。[Serre, §5.3](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf)

固定楕円 $`E`$ で $`\#(R E\cap\mathbb Z^2)=|E|R^2+O(R^{2/3})`$ を示す。滑らかな積分 1 の非負関数を半径 $`h`$ の円板に支えを持つよう縮小して $`\phi_h`$ とする。楕円ノルムの三角不等式より、$`\mathbf1_{(R-Ch)E}*\phi_h`$ と $`\mathbf1_{(R+Ch)E}*\phi_h`$ が $`\mathbf1_{RE}`$ を上下から挟む。Poisson 和公式の零周波数による面積誤差は $`O(Rh)`$。円板の Fourier 変換は定数と変数の規格化を除き $`J_1(v)/v`$ であり、$`J_1(v)=O(v^{-1/2})`$ と線形変換から $`\widehat{\mathbf1_E}(\xi)=O_E((1+|\xi|)^{-3/2})`$。従って非零周波数の総和は
```math
 \ll R^{1/2}\sum_{m\in\mathbb Z^2\setminus\{0\}}
          |m|^{-3/2}(1+h|m|)^{-3}
 \ll R^{1/2}h^{-1/2}.
```
$`h=R^{-1/3}`$ とすれば両誤差が釣り合う。$`R=\sqrt x`$ とし二つの面積項を引けば $`A(x)=O(x^{1/3})`$。さらに滑らかな正曲率の二つの固定楕円に Huxley の定理を適用すると $`A(x)=O_\epsilon(x^{131/416+\epsilon})`$。以下で (2) に必要なのは、ある固定 $`\theta<1/3`$ に対する $`A(x)\ll x^\theta`$ である。[Huxley, *Exponential Sums and Lattice Points III*](https://doi.org/10.1112/S0024611503014485)

楕円自体への Bochner–Riesz 平均も同じ Fourier 計算で評価できる。重み $`(1-Q(u,v)/X)_+^\kappa`$ の円板での変換は、定数を除き $`J_{1+\kappa}(2\pi|\xi|)/|\xi|^{1+\kappa}`$。$`\kappa>1/2`$ なら非零格子周波数は絶対総和でき、面積項の差を取った後に
$`\sum_{n\le X}a(n)(1-n/X)^\kappa=O_\kappa(X^{1/4-\kappa/2})`$ を得る。ここで平滑化したのは二次形式の半径である。

## 高冪補正と平方根・三次根の係数

$`D_3(y)=3\sum_{p^{3j}\le y,\ g_p\text{ は3サイクル}}\log p`$ とする。共役類別に見ると $`\Psi=P+D_2+D_3`$ である。また対数微分の畳み込みにより
```math
 S_\Psi(X)=\sum_{n\le X}a(n)\log n
      =A(X)\log X-\int_1^X A(t)\,\frac{dt}{t}.
```
これで (1) の第一式が従い、Huxley の評価を使えば $`S_\Psi(X)=O(X^\theta\log(2X))`$ にもなる。[有限和の恒等式](index-cancellation.md)

初等的な Chebyshev 上界により $`D_j(y)\ll y^{1/j}`$ で、その増分は非負。$`A(x)\ll x^{1/3}`$ と和の順序交換から
```math
 |S_{D_2}(X)+S_{D_3}(X)|
 \ll X^{1/3}\int_{1^-}^X t^{-1/3}\,d(D_2+D_3)(t)
 \ll \sqrt X .
```
この段階で $`S_P(X)=O(\sqrt X)`$ が得られ、素数定理は不要である。

主項の決定には、固定法 23 の素数定理から $`D_2(y)=y^{1/2}(1+O(e^{-c\sqrt{\log y}}))`$。同様に固定した分解体の Chebotarev の素数定理から $`D_3(y)=y^{1/3}(1+O(e^{-c\sqrt{\log y}}))`$。互換と 3 サイクルの密度は $`1/2,1/3`$ で、それぞれの重み 2 と 3 が主係数を 1 にする。$`j`$ 番目の列で二番目以後の冪は $`\ll y^{1/(2j)}\log(2y)`$。固定体で可能な例外的実零点の項も、十分大きい $`y`$ では表示した剰余に吸収される。[Lagarias–Odlyzko, *Effective Versions of the Chebotarev Density Theorem*](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf)

一般に $`D(y)=y^\beta(1+O(e^{-c\sqrt{\log y}}))`$ が非負の増分をもち、$`A(y)\ll y^\theta`$, $`\theta<\beta<1`$ とする。$`Y=\exp(\eta\sqrt{\log X})`$ で $`n`$ を切る。$`n\le Y`$ の誤差は
```math
 \ll X^\beta e^{-c\sqrt{\log(X/Y)}}
             \sum_{n\le Y}\frac{|a(n)|}{n^\beta}
 \ll X^\beta e^{-c\sqrt{\log(X/Y)}}Y^{1-\beta}\log(2Y)
```
である。局所因子から $`|a(n)|\le d(n)`$ を使った。$`n>Y`$ の全寄与は、和を入れ替え、$`dD\ge0`$ を用いると
```math
 \left|\int_{1^-}^{X/Y}\big(A(X/t)-A(Y)\big)\,dD(t)\right|
 \ll X^\theta\int_{1^-}^{X/Y}t^{-\theta}\,dD(t)+Y^\theta D(X/Y)
 \ll X^\beta Y^{\theta-\beta}.
```
部分和分から $`\sum_{n>Y}a(n)n^{-\beta}=O(Y^{\theta-\beta})`$ で、全級数は解析接続値 $`L^*(\beta)`$ に等しい。十分小さい $`\eta>0`$ を選べば
```math
 S_D(X)=L^*(\beta)X^\beta+O(X^\beta e^{-b\sqrt{\log X}}).
 \tag{3}
```
(1) の平方根主項は $`D=D_2+D_3,\ \beta=1/2,\ \theta=1/3`$ として得られる。この適用では $`D_3(y)\ll y^{1/3}`$ で足りる。(2) には $`D=D_3,\ \beta=1/3,\ \theta<1/3`$ を用いる。

$`u=2\pi/\sqrt{23}`$ とし、エータ積の Fricke 対称性で Mellin 積分を $`t=1`$ で折り返すと、実 $`s>0`$ では $`\Gamma(s)u^{-s}L_\tau(s)>0`$。上の係数値には $`s=1/2,1/3`$ で $`\sum_{n\le48}a_0(n)[(nu)^{-s}\Gamma(s,nu)+(nu)^{s-1}\Gamma(1-s,nu)]`$ を使った。折り返した積分の重み $`t^{s-1},t^{-s}`$ は $`t\ge1`$ で 1 以下、$`|a_0(n)|\le n`$ より切断誤差は $`2e^{-49u}/[u(1-e^{-u})]`$ 以下。これに $`(1-23^{-s})u^s/\Gamma(s)`$ を掛けた Arb の包含区間の中心は順に $`0.137747244241399620096323757,\ 0.071708999581160737144455257`$、両半径は $`7\cdot10^{-28}`$ 以下だった。[折り返し積分](index-landau.md)

## 平方根を引いた後に残る実極

$`G_j(s)=-(L_j^*)'/L_j^*(s)`$、$`j=1,\chi,\tau`$ とする。$`C(s)`$ を $`D_2+D_3`$ の増分の級数とすると
```math
 C(s)=(G_1-G_\chi)(2s)+(G_1+G_\chi-G_\tau)(3s)+H(s),
 \qquad \Re s>1/4 ,
```
ここで $`H`$ は正則。各素数の $`p^{-2s}`$, $`p^{-3s}`$ の係数は $`1-\chi(g_p)`$, $`1+\chi(g_p)-\tau(g_p)`$ で合い、残りの冪は絶対収束する。$`S_P`$ の増分のディリクレ級数は $`F(s)=-(L^*)'(s)-L^*(s)C(s)`$。$`\chi`$ は 1 周期内の前方部分和がすべて非負（最初は 1）なので、部分和分により実数 $`s>0`$ で $`L(s,\chi)>0`$。また $`\zeta(s)`$ には正の実零点がない。従って、実 $`s>1/3`$ で $`F(s)/s`$ の唯一の極は $`s=1/2`$ で、$`s=1/3`$ における留数は $`-L^*(1/3)`$ である。

$`R(x)=S_P(x)+L^*(1/2)\sqrt x`$ の Mellin 変換は $`F(s)/s+L^*(1/2)/(s-1/2)`$。従って
```math
 \liminf_{N\to\infty}\frac{R(N)}{N^{1/3}}
       \le -L^*(1/3)<0.
 \tag{4}
```
実際、この下極限が留数より大きければ、両者の間の $`c_0`$ に対して $`R(x)-c_0x^{1/3}`$ は十分先で非負になる（$`S_P(x)`$ は整数間で一定）。Landau の定理と実軸の正則性から、その尾部の Mellin 積分は実 $`s>1/3`$ で収束するのに、$`s\downarrow1/3`$ での留数 $`-L^*(1/3)-c_0`$ が負になり矛盾する。特に (1) の平方根項を引いた残りは $`o(X^{1/3})`$ にならない。(2) は平方冪の列全体を除いた場合の二次主項である。平方根の定数項だけを引いた $`R`$ では $`2s`$ に現れるゼータ関数・二次指標の非実零点の寄与が残り得る。[非負 Mellin 積分による比較](index-landau.md)

通常の $`\zeta`$ と $`L(s,\chi)`$ の RH を仮定すると、テータ係数を掛けた $`S_P`$ の一次 Riesz 平均には両主項が同時に現れる。
```math
 \frac1X\int_0^X S_P(t)\,dt
 =-\frac23 L^*(1/2)\sqrt X-\frac34 L^*(1/3)X^{1/3}
       +O(X^{1/3}e^{-b'\sqrt{\log X}}).
```
ここでは $`t<1`$ の和を 0 とする。(2) を積分すると三次根項を得る。平方列 $`S_{D_2}`$ の増分級数は $`L^*(s)[(G_1-G_\chi)(2s)+H_2(s)]`$ で、$`H_2`$ は $`\Re s>1/4`$ で絶対収束する。一次 Riesz 積分の核は $`X^s/[s(s+1)]`$。$`0<\epsilon<1/12`$ を固定し $`\Re s=1/4+\epsilon`$ まで移すと、二つの RH から横切る極は $`s=1/2`$ だけで、寄与は $`+(2/3)L^*(1/2)\sqrt X`$。新しい縦線で $`G_1(2s),G_\chi(2s)\ll_\epsilon\log(2+|\Im s|)`$ は対数微分の局所零点和から従う。ガンマ因子一つをもつ $`L_\tau`$ の関数等式、右側の絶対収束と凸性から $`L^*(s)\ll_\epsilon(2+|\Im s|)^{3/4+\epsilon}`$ で、縦積分は絶対収束し $`O_\epsilon(X^{1/4+\epsilon})`$。同じ帯の高い水平辺も消える。最後に平方列を (2) から引く。この条件付き二項式にも $`L_\tau`$ 自体の GRH は不要である。[対数微分の局所評価の導出](index-equivalence.md)

## 単独の $`P(X)`$ に残る零点条件

ディリクレ畳み込みの逆係数 $`\sum b(n)n^{-s}=1/L^*(s)`$ を使うと $`P(X)=\sum_{d\le X}b(d)S_P(X/d)`$。各素数で $`b(p)=-a(p)`$。完全分解する素数で $`|b(p)|=2`$ であり、その密度は $`1/6`$。従って $`\sum_{d\le X}|b(d)|\sqrt{X/d}\gg X/\log X`$ となる。これが (1) の平方根上界を絶対値で逆畳み込みした場合の損失である。逆係数に $`\sum_{d\le X}b(d)=O_\epsilon(X^{1/2+\epsilon})`$ が得られれば、逆数の級数が $`\Re s>1/2`$ で正則になり、すでに $`L_\tau`$ の GRH が従う。

単独の $`P`$ の打切りを固定次数 $`\kappa>0`$ の Riesz 重み $`(1-p^k/X)^\kappa_+`$ で平滑化した和を $`P_{[\kappa]}(X)`$ とする。Mellin 変換は $`\mathrm B(s,\kappa+1)(G_\tau(s)-C(s))`$。Beta 因子は $`\Re s>1/2`$ で零点をもたず、$`C(s)`$ はこの領域で絶対収束する。従って $`P_{[\kappa]}(X)=O_\epsilon(X^{1/2+\epsilon})`$ が全 $`\epsilon>0`$ で成り立てば、$`G_\tau`$ の非実極も排除され、$`L_\tau`$ の GRH が従う。逆向きは GRH による $`P(X)=O(\sqrt X\log^2(2X))`$ と部分和分で従う。楕円の半径についての平滑化では個々のテータ係数を残し、重み付きの $`\Psi`$ では恒等式 $`L^*G_\tau=-(L^*)'`$ が零点の極を消している。単独の $`P`$ やその固定次数の平滑化への移行には、この零点条件の証明が残る。[単独の素数和の同値性](index-inversion.md)
