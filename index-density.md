# 平方根誤差が閾値を越える整数の下対数密度

[三次体の格子指数](INDEX.md)の誤差を $`W_n=(D_n-cn)/\sqrt n`$ とする。整数集合 $`E`$ の下対数密度を
```math
 \underline\delta_{\log}(E)=
 \liminf_{X\to\infty}\frac1{\log X}\sum_{\substack{n\le X\\n\in E}}\frac1n
```
と定める。次の仮定を用いる。

**零点条件。** $`\Re\rho>1/2,\ L_\tau(\rho)=0`$ ならば $`\zeta(\rho)=0`$。

**定理。** 零点条件の下で
```math
 \underline\delta_{\log}\{n:W_n<-1.823\}>0,\qquad
 \underline\delta_{\log}\{n:W_n>4.546\}>0 .
```
従って $`D_n<cn`$ と $`D_n>cn`$ の整数集合はいずれも正の下対数密度を持つ。$`L_\tau`$ に対する GRH は零点条件を含意する。通常のリーマン予想も、零点の虚部の線形独立性も使わない。密度の数値はこの定理では決定していない。

## アーベル平均での二乗評価

$`g=G(1)`$、$`G=-(L_\tau^*)'/L_\tau^*`$、$`d=-\zeta(1/2)`$ とし、数体階乗の対数 $`F_n`$ から作る関数を
```math
 h(u)=e^{-u/2}\big(F_{\lfloor e^u\rfloor}-\log M_{\lfloor e^u\rfloor}-g e^u\big),
 \qquad w(u)=W_{\lfloor e^u\rfloor}
```
とおく。高い剰余次数の局所項の評価より $`w(u)=h(u)+d+o(1)`$。
零点条件から $`h(u)=O((1+u)^3)`$ となり、$`\Re z>0`$ でラプラス積分が絶対収束する。その値は
```math
 \int_0^\infty e^{-zu}h(u)\,du
 =\mathcal B(1/2+z),\qquad
 \mathcal B(s)=\frac{\zeta(s)G(s)}s-\frac g{s-1}.
```
$`s=1`$ は可除点である。実軸の $`s=1/2`$ はエータ積の正の Mellin 積分で $`L_\tau(1/2)>0`$ となるので正則である。[数体階乗との比較と変換](index-landau.md)・[零点条件と誤差評価の同値性](index-equivalence.md)

$`0<a\le1/4,\ s=1/2+a+it,\ U\ge10`$ とする。共通零点では $`\zeta`$ の消去を用いると、[零点の局所和の評価 (7)、(8)](index-equivalence.md) は $`U\le t\le2U`$ で
```math
 |\zeta(s)G(s)|\ll \sup_{|v-s|\le a/2}|\zeta(v)|\,H_a(t),\qquad
 \int_U^{2U}H_a(t)^2\,dt\ll a^{-1}U\log^2(2U)
```
を与える。ゼータ関数の関数等式と Stirling の公式から $`\Re v=-1/8`$ で $`\zeta(v)\ll U^{5/8}`$、絶対収束から $`\Re v=9/8`$ で $`\zeta(v)\ll1`$。極を $`(v-1)/(v+1)`$ で除いて Phragmén–Lindelöf の凸性評価を使うと、$`1/2\le\Re v\le1,\ |\Im v|\asymp U`$ で $`\zeta(v)\ll U^{5/16}`$ となる。従って
```math
 a\int_U^{2U}|\mathcal B(1/2+a+it)|^2\,dt
      \ll U^{-3/8}\log^2(2U).
```
倍ずつの高さについて右辺は加算でき、負の高さも同様である。$`|t|\le10`$ では閉帯域の近傍で有限個の単純極の主要部を除けば有界である。零点条件により残った各極は $`\Re\rho\le1/2`$ にあり、$`a\int_{\mathbb R}|1/2+a+it-\rho|^{-2}dt\le\pi`$。よって $`a\int_{\mathbb R}|\mathcal B(1/2+a+it)|^2\,dt\ll1`$ である。

$`\epsilon=2a`$ として $`e^{-au}h(u)`$（$`u<0`$ で 0）の Fourier 変換に Plancherel の定理を使うと、$`\epsilon\int_0^\infty |h(u)|^2 e^{-\epsilon u}du\ll1`$ が従う。$`w-h`$ は有界なので、確率平均 $`\mathcal A_\epsilon f=\epsilon\int_0^\infty e^{-\epsilon u}f(u)\,du`$ について
```math
 \sup_{0<\epsilon\le1/2}\mathcal A_\epsilon(w^2)<\infty . \tag{1}
```

## 高さ 400 で検証した閾値を密度へ移す

$`Y=400,\ m_Y(\lambda)=\max(1-|\lambda|/Y,0)`$ とする。高さ $`|\gamma|<Y,\ \gamma\ne0`$ の零点に対し $`r_\gamma=\operatorname{Res}_{s=1/2+i\gamma}\mathcal B(s)`$ と定め、正則点の留数は 0 とする。有限三角多項式
```math
 B(v)=d+\sum_{0<|\gamma|<Y}m_Y(\gamma)r_\gamma e^{i\gamma v}
```
は実数値を取る。正負の高さを合わせた同じ多項式について $`B(2699.8302)<-1.823,\ B(2302.4416)>4.546`$ が区間演算で検証されている。[高さ 400 までの零点と有限和の検算](index-landau.md)

有限三角多項式 $`p`$ の定数係数を $`\langle p\rangle`$ とする。$`k_Y(v)=\dfrac{Y}{2\pi}\bigl(\dfrac{\sin(Yv/2)}{Yv/2}\bigr)^2`$ は非負、積分 1、Fourier 乗数 $`m_Y`$ の核である。非負の実三角多項式 $`p`$ に $`Q=k_Y*p`$ を対応させると $`0\le Q\le\|p\|_\infty`$ であり、$`Q`$ の各周波数 $`\lambda`$ の係数は $`m_Y(\lambda)\widehat p(\lambda)`$ となる。任意の実数 $`b`$ について
```math
 \lim_{\epsilon\downarrow0}\mathcal A_\epsilon[(w-b)Q]
       =\langle (B-b)p\rangle . \tag{2}
```
実際、$`|\lambda|<Y`$ における $`\mathcal A_\epsilon[h(u)e^{i\lambda u}]=\epsilon\mathcal B(1/2+\epsilon-i\lambda)`$ の極限は $`r_{-\lambda}`$ である。定数周波数では $`w-h\to d`$ が寄与する。同じ実周波数となる項をすべて足せば (2) の両辺は一致する。

$`B(v_0)>b`$ とする。このとき $`\langle(B-b)p\rangle>0`$ となる非負三角多項式 $`p`$ がある。実際、$`B`$ に現れる有限個の位相の流 $`v\mapsto(e^{i\gamma v})_\gamma`$ の閉包はコンパクト群であり、流の平均はその群の Haar 平均である。これは各指標を積分してから有限線形結合と一様近似を取れば従う。Haar 測度は全ての非空開集合に正の質量を与えるので、$`(B-b)_+^2`$ の平均が正になる。$`B`$ の値域上で $`t\mapsto\sqrt{(t-b)_+}`$ を実多項式 $`q(t)`$ で一様近似し、$`p=q(B)^2`$ とすればよい。

従って (2) と $`0\le Q\le\|p\|_\infty`$ により $`\liminf_{\epsilon\downarrow0}\mathcal A_\epsilon[(w-b)_+]>0`$。一方 Cauchy–Schwarz は
```math
 \big(\mathcal A_\epsilon[(w-b)_+]\big)^2
       \le\mathcal A_\epsilon[(w-b)^2]\,
                    \mathcal A_\epsilon[\mathbf1_{\{w>b\}}]
```
を与える。(1) により $`\mathbf1_{\{w>b\}}`$ のアーベル平均の下極限も正である。$`B(v_0)<b`$ のときは $`-w,-B,-b`$ に適用する。

特に元の閾値 $`b=0`$ では、15 個の零点によるリース積が直接 $`\liminf_{\epsilon\downarrow0}\mathcal A_\epsilon(w_-) >0.00000806`$ を与える。この数値は負の偏差の大きさの平均に対する下界であり、指示関数の下界を得る際には (1) による二乗平均も使っている。[リース積の位相と留数の検算](index-riesz.md)

最後に、対数座標での集合 $`E\subseteq[0,\infty)`$ と $`k>0,\ U>0`$ について
```math
 \mathcal A_{k/U}\mathbf1_E\le k\,|E\cap[0,U]|/U+e^{-k}
```
となる。アーベル平均の下極限を $`\delta>0`$ とし、$`e^{-k}<\delta`$ を取れば、$`\liminf_{U\to\infty}|E\cap[0,U]|/U\ge(\delta-e^{-k})/k>0`$ である。$`w`$ は各 $`[\log n,\log(n+1))`$ 上でちょうど $`W_n`$ に等しい。その区間長と $`1/n`$ の差は $`O(n^{-2})`$ なので、この下極限は対応する整数集合の下対数密度に等しい。上記の二つの $`v_0,b`$ に適用すれば定理が従う。
