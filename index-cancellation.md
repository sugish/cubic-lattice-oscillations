# 最小公倍数格子の対数にテータ係数を掛けたときの相殺

$`U(n)`$ を $`\operatorname{lcm}(1,\ldots,n)`$ から 23 の因子を除いた整数とする。三次体 $`K=\mathbf Q(\alpha)`$、$`\alpha^3-\alpha-1=0`$、$`R=\mathbf Z[\alpha]`$、$`J_n=\prod_{j=0}^{n-1}(\alpha-j)`$ に対して
```math
 P(n)=\log\frac{[R:U(n)R+J_nR]}{U(n)}
```
とおく。重み $`a(d)`$ は $`\eta(z)\eta(23z)`$ の第 $`d`$ 係数で、$`23\mid d`$ の場合だけ 0 に置き換える。各 $`X\ge2`$ で同じ打切りの和と絶対値和を
```math
 S(X)=\sum_{d\le X}a(d)P(\lfloor X/d\rfloor),\qquad
 T(X)=\sum_{d\le X}|a(d)P(\lfloor X/d\rfloor)|
```
とする。**全 $`X`$ で $`S(X)=O(\sqrt X\log(2X))`$、十分大きい $`X`$ で $`T(X)\gg X/(\log X)^{2/3}`$ である。** 同じ有限和で両者の比は $`|S(X)|/T(X)\ll X^{-1/2}(\log X)^{5/3}`$ になる。証明には素数定理、Chebotarev の密度定理、零点に関する仮定を使わない。[格子対数の有限公式](index-inversion.md)

## 二つの楕円の面積が消える

$`Q_0(u,v)=u^2+uv+6v^2,\ Q_1(u,v)=2u^2+uv+3v^2`$。23 を除く前の係数 $`a_0(n)`$ は二つの形式の表現数の差の半分である。各楕円 $`Q_j\le y`$ の面積は $`2\pi y/\sqrt{23}`$。境界と交わる単位正方形は $`O(\sqrt y+1)`$ 個なので、二つの楕円の整数点数を引くと面積項は消える。23 の局所因子は $`(1-23^{-s})^{-1}`$ だから $`a(n)=a_0(n)-[23\mid n]a_0(n/23)`$ であり、
```math
  A(y)=\sum_{n\le y}a(n)=O(\sqrt y)\qquad(y\ge1).
  \tag{1}
```
境界の評価は楕円の周を長さ 1 以下の弧に分ければ得られる。[Serre, §5.3 のテータ恒等式と Euler 積](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf)

## 一つの三次格子の対数を評価する

$`L^*(s)=\sum a(n)n^{-s}`$、$`-(L^*)'/L^*=\sum \lambda(n)n^{-s}`$、$`\Psi(y)=\sum_{n\le y}\lambda(n)`$ とする。$`L^*\cdot(-(L^*)'/L^*)=-(L^*)'`$ の係数を比較すると、全 $`X`$ で
```math
  \sum_{d\le X}a(d)\Psi(X/d)=\sum_{n\le X}a(n)\log n
  =A(X)\log X-\int_1^X A(t)\frac{dt}{t}
  =O(\sqrt X\log(2X)).
  \tag{2}
```
$`\Delta(y)=\Psi(y)-P(\lfloor y\rfloor)`$ は単調非減少の階段関数で、$`0\le\Delta(y)\le3\psi(\sqrt y)=O(\sqrt y)`$。互換の偶数冪で差が 2、3 サイクルの 3 の倍数冪で差が 3 となり、他の項は消えることによる。ここでは三つの共役類での恒等式と初等的 Chebyshev 上界だけを使う。[補正の導出、式 (3)–(4)](index-inversion.md)

$`\delta(m)=\Delta(m)-\Delta(m-1)\ge0`$ とすると、和の順序を替えてから (1) を適用できる。
```math
 \left|\sum_{d\le X}a(d)\Delta(X/d)\right|
 =\left|\sum_{m\le X}\delta(m)A(X/m)\right|
 \ll \sqrt X\left(\frac{\Delta(X)}{\sqrt X}
            +\frac12\int_1^X\frac{\Delta(t)}{t^{3/2}}\,dt\right)
 \ll\sqrt X\log(2X).
 \tag{3}
```
(2) と (3) から $`S(X)`$ の上界が従う。重み $`a(d)`$ の選択によって (2) で対数微分の分母が消える。単独の打切り $`P(X)`$ を取り出すには逆数 $`1/L^*(s)`$ の係数を畳み込む必要があり、(1) はその係数の相殺を評価しない。

## 同じ項の絶対値和に対する下界

$`X/3<d\le X/2`$ の全項で $`P(\lfloor X/d\rfloor)=P(2)=-\log2`$。最後の値は $`a(2)=-1`$ というテータ係数からも、$`U(2)=2`$、$`[R:2R+J_2R]=1`$ からも得られる。従ってこの区間の重みの絶対値だけで下界を示せる。

$`\chi=(\cdot/23)`$、$`\zeta^*(s)=(1-23^{-s})\zeta(s)`$、$`\zeta_K^*(s)`$ を 23 上を除いた三次体のゼータ関数とする。$`\Re s>1`$ で
```math
 \sum_{n\ge1}\frac{a(n)^2}{n^s}
 =\frac{\zeta_K^*(s)L(s,\chi)}{\zeta^*(2s)}.
 \tag{4}
```
実際、非分岐素数の標準表現の固有値を $`u,v`$、$`t=p^{-s}`$ とすれば $`a(p^k)=\sum_{j=0}^k u^j v^{k-j}`$。二乗の母関数は $`(1-(uv)^2t^2)/[(1-u^2t)(1-uvt)^2(1-v^2t)]`$ である。$`(uv)^2=1`$、$`\tau\otimes\tau=\mathbf1\oplus\chi\oplus\tau`$、$`\zeta_K^*=\zeta^* L^*`$ を使うと (4) が出る。23 では両辺の局所因子が 1 である。

三次体の固定格子によるイデアル計数から、$`\zeta_K^*`$ の非負係数 $`c(n)`$ は $`C(x)=\sum_{n\le x}c(n)=\kappa_* x+O(x^{2/3})`$ を満たす。23 上には剰余次数 1 の素イデアルが二つあるので、全イデアルの計数を $`C_{\rm all}`$ とすれば $`C(x)=C_{\rm all}(x)-2C_{\rm all}(x/23)+C_{\rm all}(x/23^2)`$。従って $`\kappa_*=(1-1/23)^2\,2\pi\log\alpha/\sqrt{23}`$ となる。[幾何学的なイデアル計数](index-geometry.md)・[分岐素数 23 の分解](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf)

(4) の分子の係数和を $`H(x)=\sum_{dm\le x}\chi(d)c(m)`$ とする。$`\chi`$ の部分和は周期性から $`O(1)`$。$`Y=x^{1/4}`$ として $`d\le Y`$ の部分では $`C(x/d)`$ を展開し、$`d>Y`$ の部分では先に $`d`$ を足す。すると
```math
 \begin{aligned}
  H(x)
  &=\kappa_*x \sum_{d\le Y}\frac{\chi(d)}d
     +O\!\left(x^{2/3}\sum_{d\le Y}d^{-2/3}\right)
     +O\!\left(\sum_{m\le x/Y}c(m)\right)\\
  &=\kappa_* L(1,\chi)x+O(x^{3/4}).
 \end{aligned}
```
主項の級数の $`Y`$ より先は $`O(1/Y)`$。次に $`(k,23)=1`$ の平方数 $`k^2`$ にある逆数 $`1/\zeta^*(2s)`$ の係数 $`\mu(k)`$ を掛ける。誤差には $`\sum k^{-3/2}<\infty`$ が使え、主項の $`k>\sqrt x`$ の尾は $`O(\sqrt x)`$ になる。従って
```math
 \sum_{n\le x}a(n)^2
   =\frac{\kappa_*L(1,\chi)}{\zeta^*(2)}x+O(x^{3/4})
   =\frac{33\log\alpha}{23}\,x+O(x^{3/4}).
 \tag{5}
```
定数には $`L(1,\chi)=3\pi/\sqrt{23}`$ を使った。これは二次体の三つのイデアル類ごとに二次形式の楕円の面積を数え、単数 $`\pm1`$ の分だけ 2 で割った結果である。三類に対応する形式は $`Q_0,Q_1`$ と $`Q_1(u,-v)`$ である。よって $`\zeta_{\mathbf Q(\sqrt{-23})}(s)=\zeta(s)L(s,\chi)`$ の留数は $`3\pi/\sqrt{23}`$ となる。[二次形式と類数 3、Serre §5.3](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf)

(5) により $`\sum_{X/3<d\le X/2}a(d)^2\gg X`$。局所固有値の絶対値が 1 なので、乗法性と通常の約数個数の評価から $`|a(d)|\le\tau_0(d)\ll_\varepsilon X^\varepsilon`$。これだけでも $`T(X)\gg_\varepsilon X^{1-\varepsilon}`$ が従う。次の三乗の評価で対数だけを失う下界が得られる。

$`h(n)=|a(n)|^3`$、$`H_3(\sigma)=\sum h(n)n^{-\sigma}`$、$`\sigma>1`$ は実数とする。$`\tau`$ の三つの値 $`2,0,-1`$ を代入すると、指標の恒等式 $`|\tau|^3=\frac53(\mathbf1+\chi)+\frac73\tau`$ が成り立つ。各 Euler 積の対数の一次項を比較すれば、$`\sigma\downarrow1`$ で
```math
  \log H_3(\sigma)
  =\tfrac53\log\zeta^*(\sigma)+\tfrac53\log L(\sigma,\chi)
    +\tfrac73\log L^*(\sigma)+O(1).
```
$`h(p^k)\le(k+1)^3`$ なので各素数の二次以降の誤差は一様に $`O(p^{-2\sigma})`$ である。上の格子点計数から $`L(1,\chi)>0`$、また $`L^*(\sigma)=\zeta_K^*(\sigma)/\zeta^*(\sigma)`$ も $`\sigma\downarrow1`$ で有限正値に収束する。従って $`H_3(1+1/\log X)\ll(\log X)^{5/3}`$ であり、$`\sum_{n\le X}h(n)/n\le eH_3(1+1/\log X)`$ を得る。

これを通常の和に移すときに対数一つを節約できる。実際、$`\sum_{p^k\le y}k(\log p)h(p^k)\ll y`$ が成り立つ。$`k=1`$ は初等的 Chebyshev 上界、$`2\le k\le\log_2 y`$ の寄与は $`O(\sqrt y\log^5(2y))=O(y)`$ である。$`n`$ を正確に割る各 $`p^k`$ に $`\log n`$ を分配し、残りの整数を $`m`$ とすれば、乗法性と $`h\ge0`$ により
```math
  \sum_{n\le X}h(n)\log n
  \le \sum_{m\le X}h(m)\sum_{p^k\le X/m}k(\log p)h(p^k)
  \ll X\sum_{m\le X}h(m)/m .
```
$`\sqrt X<n\le X`$ では $`\log n\ge(\log X)/2`$、$`n\le\sqrt X`$ では $`\sum h(n)\le\sqrt X\sum_{n\le\sqrt X}h(n)/n`$。合わせると $`\sum_{n\le X}|a(n)|^3\ll X(\log X)^{2/3}`$。区間 $`I=(X/3,X/2]`$ で Cauchy–Schwarz を使えば
```math
 T(X)\ \ge\ (\log 2)\sum_{d\in I}|a(d)|
 \ \ge\ (\log 2)\frac{(\sum_{d\in I}a(d)^2)^2}{\sum_{d\in I}|a(d)|^3}
 \ \gg\ \frac{X}{(\log X)^{2/3}} .
```
素数の各分解型の密度は使っていない。

## 再計算

整数格子から各 $`\exp P(n)`$ と $`\exp\Psi(n)`$ を求め、(2) の指数を取った等式を有理数で照合した。$`\exp S(X)`$ も、通常の整数素数をふるい、エータ積の $`a(p)`$ を使って作った積 $`\prod_{p^k\le X}p^{a(p)A(X/p^k)}`$ と厳密に一致した。また、楕円の格子点による $`a(n)`$ とエータ積の係数、および (4) の両辺の整数係数が $`1\le n\le4096`$ で一致した。表の対数値は丸め値である。[検算コード](index_cancellation.py)

| $`X`$ | $`S(X)`$ | $`T(X)`$ | $`\sum_{d\le X}a(d)^2`$ |
|---:|---:|---:|---:|
| 118 | 4.220288 | 91.699691 | 46 |
| 512 | −8.451392 | 378.158984 | 209 |
| 1000 | 23.139260 | 644.424259 | 410 |
| 2048 | 10.129146 | 1301.202335 | 827 |
| 4096 | −25.754951 | 2547.293134 | 1653 |

~~~powershell
uv run --no-project python -B index_cancellation.py 1 2 118 512 1000 2048 4096
~~~
