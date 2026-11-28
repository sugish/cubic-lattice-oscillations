# テータ係数の分数冪で重みを連続的に変える

$`L(s)=L_\tau^*(s)=(1-23^{-s})L_\tau(s)`$ とし、$`0<z<1`$ を固定した実数とする。$`\Re s>1`$ で、オイラー積の対数が実軸の $`+\infty`$ で 0 に収束する枝を使い
```math
 F_z(s)=\exp(z\log L(s))=\sum_{n\ge1}a_z(n)n^{-s},
 \qquad A_z(x)=\sum_{n\le x}a_z(n)
```
とおく。$`\Psi(x)=\sum_{m\le x}\lambda(m)`$ は $`-L'/L`$ の係数和、$`P(n)`$ は $`1,\ldots,n`$ の最小公倍数から作る単独の三次格子の対数差である。重み付き和を
```math
 W_z(x)=\sum_{d\le x}a_z(d)\Psi(x/d),\qquad
 S_z(x)=\sum_{d\le x}a_z(d)P(\lfloor x/d\rfloor)
```
と定める。[最小公倍数格子と $`\Psi`$ の定義](index-inversion.md)

**定理。** $`B=A_z,W_z,S_z`$ のどれについても、全ての $`\varepsilon>0`$ で $`B(x)=O_{z,\varepsilon}(x^{1/2+\varepsilon})`$ が成り立つための必要十分条件は
```math
  \Re\rho>1/2,\quad L_\tau(\rho)=0
       \quad\Longrightarrow\quad z\,\operatorname{ord}_{\rho}L_\tau\in\mathbf Z_{>0}.
 \tag{1}
```
条件 (1) の下ではさらに
```math
 A_z(x)\ll\sqrt{x}\log^{1+z/2}(2x),\qquad
 |W_z(x)|+|S_z(x)|\ll_z\sqrt{x}\log^{2+z/2}(2x).
 \tag{2}
```

- $`z=p/q`$ が既約分数なら、実部 $`1/2`$ より右の全零点の重複度が $`q`$ の倍数であることが条件になる。
- $`z`$ が無理数なら条件は、この半平面に零点が存在しないこと、すなわち $`L_\tau`$ の GRH である。左側は関数等式で従う。
- 分母が非有界な既約分数の族でそれぞれ平方根評価を証明することも、GRH と同値である。一つの零点の有限な重複度が族の全分母で割り切れることはない。各 $`z`$ に対する定数の一様性はこの推論に要らない。

## 係数と零点の分岐

非分岐素数での局所固有値 $`u,v`$ は絶対値 1 である。$`(1-uX)^{-z}`$ の $`j`$ 次係数は $`(z)_ju^j/j!`$ であり、$`0<z\le1`$ でその絶対値は 1 以下である。従って $`|a_z(p^k)|\le k+1,\ |a_z(n)|\le d(n)`$。各固定 $`n`$ の係数は $`z`$ の多項式で、$`a_0(n)=\mathbf1_{n=1}`$、$`a_1(n)=a(n)`$ は23の因子を除いたテータ係数である。有限の $`x`$ では $`W_z(x)\to\Psi(x),\ S_z(x)\to P(\lfloor x\rfloor)`$ が $`z\to0`$ で成り立つ。

$`\Delta(y)=\Psi(y)-P(\lfloor y\rfloor)`$、$`u(m)=\Delta(m)-\Delta(m-1)`$ とおく。既知の局所式で $`u(m)\ge0,\ \sum_{m\le y}u(m)\ll\sqrt y`$ なので $`H(s)=\sum u(m)m^{-s}`$ は $`\Re s>1/2`$ で絶対収束する。$`W_z,S_z`$ の増分のディリクレ級数は順に
```math
 F_z(s)G(s)=-F_z'(s)/z,\qquad F_z(s)(G(s)-H(s)),\qquad
 G(s)=-L'(s)/L(s).
 \tag{3}
```
とりわけ $`W_z(x)=z^{-1}\sum_{n\le x}a_z(n)\log n`$ が有限和として厳密である。[格子と素数冪の差](index-cancellation.md)

三つの和のどれかが全ての $`\varepsilon>0`$ について所要の上界を満たせば、部分和分 $`s\int_1^\infty B(x)x^{-s-1}dx`$ により、その増分の級数は $`\Re s>1/2`$ に一価正則に続く。次数 $`m`$ の零点 $`\rho`$ に対し、他の零点を避けて右から近づき、切り込みを入れた小円板で $`L(s)=(s-\rho)^mU(s)`$、$`U(\rho)\ne0`$ と書く。$`F_z`$ の局所形は $`(s-\rho)^{zm}`$ と非零正則因子の積で、(3) の二つは $`(s-\rho)^{zm-1}`$ と非零正則因子の積である。後者では $`G=-m/(s-\rho)+O(1)`$、$`H`$ は正則なので先頭項は消えない。円を一周したときの因子 $`e^{2\pi i zm}`$ が 1 となる必要があり、(1) が従う。

逆に (1) の下では、零点を除いた半平面の閉曲線で $`z\int L'/L`$ は $`2\pi i`$ の整数倍である。これは留数定理を各零点での巻数付きで適用すれば従う。したがって $`F_z`$ は一価に続き、各零点に整数次数 $`zm`$ の零点を持つ正則関数として延長できる。実数 $`z`$ なので全半平面で
```math
             |F_z(s)|=|L(s)|^z . \tag{4}
```
以下で、正則性に加えて必要となる縦方向の大きさを評価する。

## エータ積の無条件二乗平均

$`f(\tau)=\eta(\tau)\eta(23\tau)`$、$`K(v)=f(iv/\sqrt{23})`$ とする。$`\Re v>0`$ で $`K(v)=v^{-1}K(1/v)`$。また $`|K(v)|\ll(\Re v)^{-1/2}`$、$`\Re v\ge1`$ で $`|K(v)|\ll e^{-c\Re v}`$ である。前者は重さ 1 のカスプ形式に対する $`(\Im\tau)^{1/2}|f(\tau)|`$ の有界性による。この量は合同部分群で不変で、基本領域の各カスプでは $`f`$ のカスプ展開の指数減衰がある。後者は無限遠の Fourier 展開から従う。[Serre、レベル23の重さ1の形式](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf)

$`U\ge4,\ t\in[U,2U],\ 1/2\le\sigma\le2,\ s=\sigma+it,\ \theta=\pi/2-1/U`$ とする。正の実軸上の Mellin 積分を角 $`\theta`$ の半直線に回転すると
```math
 (\sqrt{23}/(2\pi))^s\Gamma(s)L_\tau(s)
    =e^{i\theta s}\int_0^\infty K(e^{i\theta}y)y^{s}\frac{dy}{y}.
```
回転は有限の $`U`$ ごとに行う。両端の円弧は $`K`$ とその反転の指数減衰で消える。Stirling の公式より $`|e^{i\theta s}/\Gamma(s)|\ll U^{1/2-\sigma}`$。ここで $`\cos\theta\asymp1/U`$ だから、$`1/U\le y\le U`$ では $`|K(e^{i\theta}y)|\ll (U/y)^{1/2}`$、$`y\ge U`$ で $`\ll e^{-c' y/U}`$、$`y\le1/U`$ で $`\ll y^{-1} e^{-c'/(Uy)}`$ となる。従って
```math
 \int_0^\infty |K(e^{i\theta}y)|^j y^{j\sigma}\frac{dy}{y}
              \ll U^{j\sigma}\log(2U)\qquad(j=1,2)
```
が $`\sigma`$ に一様である。$`j=2`$ では上の Mellin 積分に変数 $`\log y`$ で Plancherel の定理を使う。$`j=1`$ ではそのまま絶対値を取る。23 の補正は有界なので、(4) に使う $`L=L_\tau^*`$ にも
```math
 \int_U^{2U}|L(\sigma+it)|^2dt\ll U\log(2U),\qquad
 \sup_{U\le t\le2U}|L(\sigma+it)|\ll\sqrt U\log(2U) \tag{5}
```
が得られる。負の高さは複素共役で従う。この導出は零点条件を使わない。

## 整数での打切り

$`x=N+1/2,\ T=x^4,\ b=1+1/\log x,\ \sigma_0=1/2+1/\log x`$ とし、大きな $`N`$ を考える。切断 Perron 公式を $`\Re s=b`$ で $`F_z(s)x^s/s`$ に使う。打切り誤差は $`\ll (x\log^2 x+x^{5/4}\log x)/T`$。実際、$`x/2<n<2x`$ では $`d(n)\ll n^{1/4}`$ と $`\sum|x-n|^{-1}\ll\log x`$ を使い、外側は $`\sum d(n)n^{-b}=\zeta(b)^2\ll\log^2 x`$ を使う。

(1) の下で積分路を $`\Re s=\sigma_0`$ へ移すと、途中に極はない。水平辺は (4)、(5) により $`O(x^b T^{-1+z/2}\log^z(2T))`$。縦辺は (5) と Hölder から各 $`U\le |t|\le2U`$ で $`\int|F_z|dt\ll U\log^{z/2}(2U)`$、有界な高さでは (4) から有界である。倍ずつの区間を足すと $`A_z(N)\ll\sqrt N\log^{1+z/2}(2N)`$ となる。

(3) の有限恒等式を部分和分すれば $`W_z`$ に対する (2) が従う。また
```math
 W_z(x)-S_z(x)=\sum_{m\le x}u(m)A_z(x/m),\qquad
 \sum_{m\le x}u(m)m^{-1/2}\ll\log(2x).
```
後者は $`\Delta(y)\ll\sqrt y`$ を部分和分した結果であり、これで $`S_z`$ についても (2) が出る。端点 $`z=1`$ では楕円格子から既に強い $`O(\sqrt x\log(2x))`$ が得られている。端点 $`z=0`$ の $`W_0=\Psi`$ と $`S_0=P`$ の平方根評価は $`L_\tau`$ の GRH と同値である。係数和はこの端点で $`A_0(x)=1`$ となる。[端点の幾何学的評価](index-cancellation.md)・[無重みの同値性](index-inversion.md)
