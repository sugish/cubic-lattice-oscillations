# 格子指数の平方根誤差はどの零点を検出するか

$`\alpha^3-\alpha-1=0,\ \alpha>1,\ R=\mathbf Z[\alpha]`$ とし、
$`J_N=\prod_{j=0}^{N-1}(\alpha-j)`$、$`M_N=N!/23^{v_{23}(N!)}`$、
$`D_N=\log[R:M_NR+J_NR]-\log M_N`$ とする。$`L_\tau`$ は三つの根への置換表現から自明成分を除いた二次元表現の Artin $`L`$ 関数で、重さ 1 の形式 $`\eta(z)\eta(23z)`$ の $`L`$ 関数に等しい。[Serre, §5.3](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf)

**定理。** [線形係数の式](INDEX.md)で定めた $`c`$ について、次の三条件は同値である。

1. 全ての $`\varepsilon>0`$ について $`D_N-cN=O_\varepsilon(N^{1/2+\varepsilon})`$。
2. $`\Re\rho>1/2`$ かつ $`L_\tau(\rho)=0`$ ならば $`\zeta(\rho)=0`$。
3. $`D_N-cN=O(\sqrt N\,\log^3(2N))`$。

同値性は無条件である。条件 2 の真偽は未解決である。$`L_\tau`$ に対する GRH を仮定すれば条件 2 が成り立つ。通常のリーマン予想を仮定すれば右半平面に $`\zeta`$ の零点がないので、条件 2 は $`L_\tau`$ の GRH と同値になる。左半分の零点には $`L_\tau`$ の関数等式を使う。

## 増分のディリクレ級数

素イデアル $`\mathfrak p`$ の絶対ノルムを $`q`$、剰余次数を $`f_{\mathfrak p}`$ とする。数体階乗との比較量と線形係数を

```math
\begin{aligned}
 F_N&=\sum_{\mathfrak p\nmid23}\log q
              \sum_{k\ge1}\lfloor N/q^k\rfloor, &
 A_N&=F_N-\log M_N,\\
 \delta&=\sum_{\mathfrak p\nmid23,\ f_{\mathfrak p}\ge2}
                   \frac{\log q}{q-1},&
 G(s)&=-\frac{(L_\tau^*)'(s)}{L_\tau^*(s)},\qquad
 L_\tau^*(s)=(1-23^{-s})L_\tau(s)
\end{aligned}
```

とおく。既知の局所比較は $`D_N=A_N-\delta N+E_N`$、$`0\le E_N\le24(\log2)\sqrt N`$ を与える。また $`c=G(1)-\delta`$ である。従って $`A_N-G(1)N`$ に三条件の判定を移せる。[平方根規模の比較誤差](index-geometry.md)

$`A_0=0,\ a(n)=A_n-A_{n-1}`$ とおく。$`p\ne23`$ のフロベニウスを $`g_p`$ とし、$`\tau`$ はその指標も表す。置換表現のオイラー因子で数体階乗と有理数体の階乗の増分を引くと

```math
 a(n)=\sum_{\substack{p^k\mid n\\p\ne23,\ k\ge1}}
                   \tau(g_p^k)\log p,\qquad
 |a(n)|\le2\log n,\qquad
 P(s):=\sum_{n=1}^\infty \frac{a(n)}{n^s}=\zeta(s)G(s)
                   \quad(\Re s>1).
 \tag{1}
```

最後の $`\zeta`$ は全ての倍数を数える因子で、23 の因子も含む。$`L_\tau(1)\ne0`$ は $`\zeta_K=\zeta L_\tau`$ と両ゼータ関数の $`s=1`$ での単純極から従う。$`P`$ の $`s=1`$ での留数は $`G(1)`$。それ以外の $`\Re s>1/2`$ で、極が生じうるのは $`L_\tau`$ の零点だけである。23 の補正の極は $`\Re s=0`$ にある。

## 誤差評価から零点包含へ

$`A(x)=A_{\lfloor x\rfloor}`$ とする。条件 1 の下では $`A(x)=G(1)x+O_\varepsilon(x^{1/2+\varepsilon})`$。部分和分から

```math
 P(s)-\frac{sG(1)}{s-1}
   =s\int_1^\infty\big(A(x)-G(1)x\big)x^{-s-1}\,dx
 \tag{2}
```

が $`\Re s>1/2`$ まで正則に続く。$`L_\tau`$ の重複度 $`m`$ の零点 $`\rho`$ で $`G(s)=-m/(s-\rho)+O(1)`$ だから、$`\rho`$ における $`P`$ の留数は $`-m\zeta(\rho)`$。これが消えるには $`\zeta(\rho)=0`$ が必要である。$`\zeta`$ の単純零点で $`m`$ がいくつでも極は消える。このため条件 2 は重複度を比較しない。

## 零点包含から積の平均評価へ

以下では条件 2 を仮定する。$`L_\tau`$ の非自明零点を $`\rho=\beta+i\gamma`$ とし、和と個数では重複度を数える。$`1/2\le\sigma\le2,\ |t|\ge8,\ s=\sigma+it`$ で

```math
 \#\{\rho:|\gamma-t|\le1\}\ll\log(2+|t|),\qquad
 G(s)=-\sum_{|\gamma-t|\le1}\frac{1}{s-\rho}
                         +O(\log(2+|t|)).
 \tag{3}
```

これらの評価には零点位置の仮定が要らない。実際、完備関数
$`\Lambda_\tau(s)=(\sqrt{23}/(2\pi))^s\Gamma(s)L_\tau(s)`$ は位数 1 の整関数である。エータ積の Mellin 積分を $`1`$ で折り返すと $`|s|\le r`$ の増大度が $`\exp(O(r\log(2+r)))`$ となる。オイラー積と関数等式により完備関数の零点は $`0\le\beta\le1`$ にあり、$`\Lambda_\tau(0)=\Lambda_\tau(1)\ne0`$ である。Hadamard 積の対数微分の $`2+it`$ における実部をとると

```math
 \sum_\rho\frac{2-\beta}{(2-\beta)^2+(t-\gamma)^2}
          \ll\log(2+|t|).
 \tag{4}
```

Hadamard 積の定数と $`\sum_\rho\Re(1/\rho)`$ は有限であり、ガンマ因子の寄与は Stirling の公式、$`L'_\tau/L_\tau(2+it)`$ は絶対収束で抑えられる。(4) が単位区間の零点数を与える。$`s`$ と $`2+it`$ の対数微分の差をとると、$`|t-\gamma|>1`$ の各差は $`O((1+(t-\gamma)^2)^{-1})`$ である。再び (4) を使い、有界な23の補正を戻すと (3) を得る。

通常のゼータ関数には $`U\ge8,\ 1/2\le u\le3`$ で無条件かつ一様な評価

```math
 \int_U^{2U}|\zeta(u+it)|^2dt\ll U\log(2U),
 \qquad |\zeta(u+it)|\ll\sqrt U\quad(U\le |t|\le2U)
 \tag{5}
```

を使う。実際、$`s=u+it,\ Y=\lceil4U\rceil`$ とすれば
$`\zeta(s)=\sum_{n\le Y}n^{-s}+Y^{1-s}/(s-1)+O(Y^{-u})`$ である。
これを直接見るには、Euler の和公式の余項に現れる周期関数 $`\{v\}-1/2`$ を Fourier 展開する。$`k\ne0`$ の項の係数は $`O(1/|k|)`$ であり、積分の位相 $`2\pi kv-t\log v`$ の導関数は $`v\ge Y`$ で絶対値が $`\gg|k|`$。
部分積分を一回行うと $`\int_Y^\infty v^{-u-1}e^{i(2\pi kv-t\log v)}\,dv\ll Y^{-u-1}/|k|`$ となる。Fourier 級数を最初に Abel 総和しておけば項別積分ができ、得られた $`k^{-2}`$ 上界と $`|s|\ll Y`$ から一様な余項を得る。Euler の和公式の端点項も $`O(Y^{-u})`$ である。[Hardy–Littlewood の近似関数等式](https://doi.org/10.1112/plms/s2-21.1.39)

ここで $`Y^{1-s}/(s-1)=O(1)`$。有限和で絶対値をとれば (5) の点ごとの評価が出る。二乗積分の対角和は $`O(U\log(2U))`$。非対角の $`m<n`$ は、$`m\le n/2`$ で $`(mn)^{-1/2}/\log(n/m)\ll(mn)^{-1/2}`$、$`n/2<m<n`$ で同じ量が $`O(1/(n-m))`$ なので、和は $`O(Y\log(2Y))`$ となる。

$`0<d\le1/4,\ \sigma_0=1/2+d,\ s=\sigma_0+it`$ とし、
$`M(t)=\sup_{|z-s|\le d/2}|\zeta(z)|`$ とおく。$`U\ge10`$ に対し

```math
 \int_U^{2U}M(t)^2\,dt\ll U\log(2U)
 \tag{6}
```

が $`d`$ に一様である。実際、$`|\zeta|^2`$ の円板での劣平均性から
$`M(t)^2\ll d^{-2}\int_{|z-s|\le d}|\zeta(z)|^2\,dA(z)`$。これを $`t`$ について積分すると、各 $`z`$ の現れる高さの幅は $`2d`$ 以下で、実部の積分幅も $`2d`$ である。(5) を高さ $`[U-1,2U+1]`$ で使うと (6) を得る。

$`|s-\rho|<d/4`$ のとき $`\Re\rho>1/2`$ なので $`\zeta(\rho)=0`$。線分 $`[\rho,s]`$ 上の導関数に半径 $`d/4`$ の Cauchy 評価を使うと $`|\zeta(s)/(s-\rho)|\le4M(t)/d`$ となる。残る零点では分母を直接抑えられる。従って両方の場合に

```math
 \left|\frac{\zeta(s)}{s-\rho}\right|
        \ll \frac{M(t)}{\max(d,|t-\gamma|)} .
 \tag{7}
```

零点上では左辺に正則延長値を使う。$`U\le t\le2U`$ において

```math
 H(t)=\log(2U)+\sum_{|\gamma-t|\le1}
                 \frac{1}{\max(d,|t-\gamma|)}
 \quad\Longrightarrow\quad
 \int_U^{2U}H(t)^2\,dt\ll d^{-1}U\log^2(2U).
 \tag{8}
```

実際、Cauchy–Schwarz で二乗和の前に掛かる項数は (3) から $`O(\log(2U))`$。$`[U-1,2U+1]`$ の零点は計 $`O(U\log(2U))`$ 個で、一零点の二乗カーネルの積分は $`\int_{-1}^{1}\max(d,|v|)^{-2}\,dv\le4/d`$ である。(3)、(7) より $`|P(s)|\ll M(t)H(t)`$。従って (6)、(8) が

```math
 \int_U^{2U}|P(\sigma_0+it)|\,dt
       \ll d^{-1/2}U\log^{3/2}(2U)
 \tag{9}
```

を与える。係数は実数なので負の高さでも同じ評価である。

## Perron の積分を整数で打ち切る

$`x=N+1/2,\ d=1/\log x,\ b=1+d,\ T=x^2`$ とする。$`x\ge e^4`$ を考えればよい。(1) の係数評価を使う切断 Perron 公式は

```math
 A_N=\frac{1}{2\pi i}\int_{b-iT}^{b+iT}
          P(s)\frac{x^s}{s}\,ds+O(x\log^2 x/T)
 \tag{10}
```

となる。実際、各係数に掛かる打切り誤差は
$`\ll(x/n)^b\min(1,1/(T|\log(x/n)|))`$。
$`x/2<n<2x`$ では $`|\log(x/n)|\gg|n-x|/x`$ で、$`x`$ が半整数なので $`\sum|n-x|^{-1}\ll\log x`$。
残りには $`\sum_{n\ge2}(\log n)n^{-b}\ll(b-1)^{-2}`$ を使う。

積分を $`\Re s=\sigma_0`$ まで移すと、条件 2 により留数の寄与は $`G(1)x`$ のみである。水平辺では $`\sigma_0\le\Re s\le b`$ のどの点にも (7) と同じ円板の議論が使え、(5) から円板上の $`|\zeta|`$ は $`O(\sqrt T)`$。従って $`|P(s)|\ll d^{-1}\sqrt T\log(2T)`$ で、二つの水平積分は合わせて $`O(x^b d^{-1}\log(2T)/\sqrt T)=O(\log^2x)`$ である。共通零点の高さを避ける必要はない。

縦辺の $`|t|\le10`$ では $`|P(s)|\ll1/d`$。実際、$`1/2\le\Re s\le3/4,\ |t|\le10`$ の近傍の極は有限個で、条件 2 の下でこの帯に残りうる極は左境界上の単純極だけである。残りの高さは (9) を長さが倍ずつの区間で足すと

```math
 \int_{10\le |t|\le T}\left|\frac{P(\sigma_0+it)}{\sigma_0+it}\right|\,dt
       \ll d^{-1/2}\log^{5/2}(2T).
```

$`x^{\sigma_0}=e\sqrt x`$、$`d^{-1/2}=(\log x)^{1/2}`$ なので、(10) は
$`A_N=G(1)N+O(\sqrt N\log^3(2N))`$ を与える。$`x-N=1/2`$ の差は定数に吸収した。局所比較を戻せば条件 3 が従う。条件 3 は条件 1 を含意するので証明が完了する。
