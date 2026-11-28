# 先頭の係数を消す有限反転と、その平方根コスト

$`P(x)=P_\tau(\lfloor x\rfloor)=\sum_{p^k\le x,\ p\ne23}\tau(g_p)\log p`$ を元の素数冪和とする。$`L^*(s)=(1-23^{-s})L_\tau(s)=\sum a(n)n^{-s}`$、$`1/L^*(s)=\sum\mu_\tau(n)n^{-s}`$ と置く。$`a`$ は 23 の倍数で 0 とした $`\eta(z)\eta(23z)`$ の係数。逆係数は $`\mu_\tau(1)=1,\ \mu_\tau(n)=-\sum_{d\mid n,\ d>1}a(d)\mu_\tau(n/d)`$ で求まる。これらの重みと $`P(x)`$ の格子表示は素数ごとの三次合同式の根数を入力としない。[格子による $`P`$ の復元](index-inversion.md)・[テータ係数と格子対数の畳み込み](index-cancellation.md)

## 打切り $`Y`$ に一様な評価

整数 $`X\ge2,\ 1\le Y\le X`$ とし、$`w_Y=a*(\mu_\tau\mathbf1_{[1,Y]})`$、$`L=\min(Y,\lfloor X/2\rfloor)`$、
```math
 S(x)=\sum_d a(d)P(x/d),\qquad S_Y(X)=\sum_d w_Y(d)P(X/d)
```
と置く。$`w_Y(1)=1,\ w_Y(d)=0\ (2\le d\le Y)`$。また $`P(x)=0\ (x<2)`$ なので
```math
 S_Y(X)=P(X)+\sum_{Y<d\le X/2}w_Y(d)P(X/d)
       =\sum_{e\le L}\mu_\tau(e)S(X/e).                         \tag{1}
```
有限重みに対して、すべての $`X,Y`$ に一様に、ある $`b>0`$ で
```math
 S_Y(X)=\kappa\sqrt X\sum_{e\le L}\frac{\mu_\tau(e)}{\sqrt e}
     +O\!\left(\frac{\sqrt{XL}}{\log(2L)^{1/3}}\,
                e^{-b\sqrt{\log(2X/L)}}\right),
 \qquad \kappa=-L^*(1/2).                                       \tag{2}
```
以下の $`\log(2z)^\nu`$ は $`(\log(2z))^\nu`$ を表す。

楕円の格子点評価と法 23 の素数定理から $`S(x)=\kappa\sqrt x+O(\sqrt x e^{-b\sqrt{\log(2x)}})`$ が無条件に成り立つ。(1) に代入すると、$`e\le L`$ に対し指数減衰因子は $`e^{-b\sqrt{\log(2X/L)}}`$ 以下であり、下記の絶対コストから (2) が出る。[平方根主項の導出](weight-main-term.md)

## 逆係数の費用と、元の絶対値和

二つの量について次の無条件評価が成り立つ。
```math
 K(Y):=\sum_{e\le Y}\frac{|\mu_\tau(e)|}{\sqrt e}
       \asymp\frac{\sqrt Y}{\log(2Y)^{1/3}},\qquad
 \sum_d|w_Y(d)P(X/d)|
 \gg\frac{X}{\log(2X)^{1/3}\log(2Y)^{2/3}}
 \quad (X\ {\rm sufficiently\ large},\ 1\le Y\le X/3).          \tag{3}
```
従って平方根の点ごとの誤差を絶対値で伝播させるときの演算子の費用 $`K(Y)`$ は両側から決まる。実際の符号付き誤差に対する下界は別問題である。

$`f(n)=|\mu_\tau(n)|`$ は乗法的で、$`p\ne23`$ では $`f(p)=|a(p)|,\ f(p^2)=1,\ f(p^j)=0\ (j>2)`$。$`p=23`$ ではすべての正冪で 0。指標恒等式 $`|\tau|=\frac23(1+\chi)+\frac13\tau`$ から、$`h\downarrow0`$ で
$`\sum_p |a(p)|p^{-1-h}=\frac23\log(1/h)+O(1)`$。これは三つの Euler 積の対数の一次項を比較し、$`L(1,\chi)>0,\ L^*(1)>0`$ を使えば得られる。Chebyshev の上界による部分和分で $`h=1/\log z`$ の和と $`\sum_{p\le z}|a(p)|/p`$ の差は $`O(1)`$。従って
```math
  \prod_{p\le z}(1+|a(p)|/p)\asymp(\log(2z))^{2/3},\qquad
  \sum_{n\le z} f(n)/n\ll(\log(2z))^{2/3}.
```
$`\sum_{p^j\le z} j f(p^j)\log p\ll z`$ なので、$`\log n`$ を各素数冪に分けて足すと
$`\sum_{n\le z} f(n)\log n\ll z\sum_{m\le z}f(m)/m`$。$`n\le\sqrt z`$ の部分を別に抑えれば $`\sum_{n\le z}f(n)\ll z/\log(2z)^{1/3}`$ となり、部分和分が $`K`$ の上界を与える。

絶対値和の下界には、平方自由で全素因子が $`Y`$ を超える $`d\in(X/3,X/2]`$ を使う。ここでは $`w_Y(d)=a(d)`$、$`P(X/d)=P(2)=-\log2`$。$`Z=X^\delta`$ とし、十分小さい固定 $`\delta>0`$ を取る。$`Y\le Z`$ の場合、$`Y<\ell\le Z`$ の素数の平方自由な積 $`m`$ に $`|a(m)|/m`$ の重みを与えると、全重みは上の積の比になる。正規化した平均 $`\log m`$ は $`\sum_{\ell\le Z}|a(\ell)|\log\ell/\ell\ll\log Z`$。従って重みの半分以上を $`m\le X^{1/4}`$ に取れる。各 $`m`$ に $`X/(3m)<p\le X/(2m)`$ で $`\chi(p)=1`$ の素数を掛ける。固定法 23 の素数定理によりこの選択は一様に $`\gg X/(m\log X)`$ 個あり、偶置換では $`|a(p)|\ge1`$。$`p>\sqrt X`$ なので異なる選択が同じ $`d=mp`$ を与えることはない。これで (3) の第2式を得る。$`Z<Y\le X/3`$ では $`m=1`$ だけで足りる。また同じ証明で $`Y=1`$ とし、変数 $`X`$ を大きくすると、選んだ平方自由数で $`f(d)=|a(d)|`$ だから $`\sum_{X/3<d\le X/2}f(d)\gg X/\log(2X)^{1/3}`$。これが $`K`$ の下界になる。[法23の素数定理の利用](INDEX.md)

逆方向には
```math
 T_Y(X):=\sum_d|w_Y(d)P(X/d)|
 \ll X\,\frac{(\log(2L))^{2/3}}{(\log(2X/L))^{1/3}}
```
が成り立つ。まず $`|a(p^j)|\le j+1`$ により $`f`$ と同じ議論で $`\sum_{n\le z}|a(n)|\ll z/(\log(2z))^{1/3}`$。固定体の素イデアル定理による $`|P(y)|\ll y e^{-c\sqrt{\log(2y)}}`$ を使う。$`T_1(x)`$ の $`d\le\sqrt x`$ では指数減衰を取り出せる。$`d>\sqrt x`$ では $`2^k\le x/d<2^{k+1}`$ ごとに上の $`|a|`$ の和を使うと、各区間の寄与は $`O(x e^{-c'\sqrt k}/(\log(2x))^{1/3})`$。ゆえに $`T_1(x)\ll x/(\log(2x))^{1/3}`$。$`T_Y(X)\le\sum_{e\le L}f(e)T_1(X/e)`$ に代入すればよい。特に各固定 $`Y`$ では $`T_Y(X)\asymp_Y X/(\log X)^{1/3}`$。[固定体の素数冪和の評価](index-second-field.md)

## 整数係数のまま平方根の主項を消す

各 $`e\le Y`$ に $`k_e=1+\lfloor\sqrt{Y/e}\rfloor`$ を取り、逆重みの Dirichlet 多項式を
```math
 B_Y(s)=\sum_{e\le Y}\frac{\mu_\tau(e)}{e^s}
           \left(1-\frac{k_e}{(k_e^2)^s}\right)
       =\sum_{j\le4Y}b_Y(j)j^{-s}
```
とする。追加係数の場所は $`Y<e k_e^2\le4Y`$ で、$`B_Y(1/2)=0`$ が項別に成り立つ。すべて整数係数で $`\sum_j |b_Y(j)|/\sqrt j\le2K(Y)`$。$`v_Y=a*b_Y`$ も $`v_Y(1)=1,\ v_Y(2)=\cdots=v_Y(Y)=0`$ を満たす。一般に $`a*b`$ の先頭 $`Y`$ 項が $`(1,0,\ldots,0)`$ ならば、逆係数の一意性により $`b(e)=\mu_\tau(e)\ (e\le Y)`$。従って平方根の絶対コストは少なくとも $`K(Y)`$ で、この補正はその 2 倍以内に収まる。追加した各 $`e k_e^2`$ は平方因子を持つので、平方自由な整数上は $`v_Y=w_Y`$ となり、(3) の絶対値和の下界を引き継ぐ。

$`X\ge8Y`$ では、全係数に $`S(X/j)`$ の漸近式を使え、主項が消えるので
```math
 \left|\sum_d v_Y(d)P(X/d)\right|
   \ll \frac{\sqrt{XY}}{\log(2Y)^{1/3}}\,
            e^{-b\sqrt{\log(2X/(4Y))}} .                         \tag{4}
```
特に $`Y=\lfloor\exp(\eta\sqrt{\log X})\rfloor`$ で $`0<\eta<2b`$ を固定すれば、元の $`P(X)`$ を係数 1 で含み、$`2\le d\le Y`$ の全項を除いた整数重み付き和が $`O(\sqrt X e^{-b'\sqrt{\log X}})`$ となる（ある $`b'>0`$）。例えば $`Y=4`$ の逆係数はすべて 1 で、$`B_4`$ の追加項は $`-2/8^s-3/9^s-2/12^s-2/16^s`$ である。

## 元の $`P(X)`$ に戻るとき

標準の $`w_Y`$ では $`Y\ge\lfloor X/2\rfloor`$ で (1) は正確に $`S_Y(X)=P(X)`$ となるが、(2) を絶対値で評価する費用は $`O(X/\log(2X)^{1/3})`$ に達する。最後の区間の誤差はさらに具体的である。$`X/3\le Y\le X/2`$、$`M_\tau(t)=\sum_{n\le t}\mu_\tau(n)`$ とすると、$`(Y,X/2]`$ にある $`d`$ の真の約数はすべて $`Y`$ 以下で $`w_Y(d)=-\mu_\tau(d)`$。ゆえに
```math
        S_Y(X)-P(X)=\log2\,\big(M_\tau(X/2)-M_\tau(Y)\big).        \tag{5}
```
平方根の誤差で元の和を見分けるには、このような符号付きの残差が問題になる。固定 $`Y`$ では $`w_Y`$ の Dirichlet 級数は $`L^*(s)\sum_{j\le Y}\mu_\tau(j)j^{-s}`$、$`v_Y`$ の級数は $`L^*(s)B_Y(s)`$ で、いずれも $`L^*`$ の零点を保つ。$`d`$ を一つずつ固定して $`Y\to\infty`$ とすれば両重みは単位畳み込みに戻るが、(3) と (4) の同時評価が示す通り、$`d>Y`$ に残る絶対値和は大きい。従ってこの係数ごとの極限を $`X`$ に一様な $`P(X)`$ の平方根評価に移すには別の相殺評価が要る。その平方根評価は $`L_\tau`$ の GRH と同値である。[元の素数和と GRH の同値性](index-inversion.md)
