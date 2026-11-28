# 三次体のイデアルを数えて格子指数を評価する

$`\alpha>1`$ を $`X^3-X-1`$ の実根、$`K=\mathbf Q(\alpha)`$、$`R=\mathbf Z[\alpha]`$ とする。$`J_N=\prod_{j=0}^{N-1}(\alpha-j)`$、$`M_N=N!/23^{v_{23}(N!)}`$、$`I_N=[R:M_NR+J_NR]`$ とおく。対数は自然対数とする。

**定理。** $`N\ge2`$ について、無条件に
```math
  \log I_N=N\log N+O_K(N),\qquad D_N=\log I_N-\log M_N=O_K(N).
```
証明に使う分布評価は、全整イデアルの格子点計数と、有理素数の初等的な Chebyshev 上界である。各素数で三次式の根を数えたり、素イデアル定理や Chebotarev の定理を使ったりする必要はない。

## 1. Minkowski 空間で全イデアルを数える

$`A(x)=\#\{0\ne\mathfrak a\subseteq R:\mathrm N\mathfrak a\le x\}`$ とする。三次式の判別式 $`-23`$ は平方因子を持たず、$`R`$ は整数環である。実素点が一つ、複素素点が一つなので、各イデアル類はノルムが $`(3!/3^3)(4/\pi)\sqrt{23}<2`$ の整イデアルを含む。従ってすべてのイデアルは単項である。[Sutherland, 第14講、定理14.19](https://math.mit.edu/classes/18.785/2019fa/LectureNotes14.pdf)

実埋め込みと一つの複素埋め込みで $`R`$ を $`\mathbf R\times\mathbf C`$ 内の格子 $`L`$ に写す。通常の三次元 Lebesgue 測度に対する共体積は $`\sqrt{23}/2`$ である。非零の主イデアルには実成分 $`u>0`$ の生成元を選べる。複素成分を $`z`$ とし、$`t=(u|z|^2)^{1/3}`$、$`v=u/t`$ とおく。$`\alpha`$ はノルム 1 の単数なので、その乗法は $`t`$ を保ち、$`v`$ を $`\alpha`$ 倍する。従って $`\langle\alpha\rangle`$ による各軌道には $`1\le v<\alpha`$ の代表元がちょうど一つある。

ノルム $`x`$ 以下の代表元は領域 $`x^{1/3}S`$ の格子点であり、$`S`$ は
```math
  (u,z)=(tv,tv^{-1/2}e^{i\theta}),\qquad
  0<t\le1,\quad 1\le v<\alpha,\quad 0\le\theta<2\pi
```
で与えられる。正の単数群における $`\langle\alpha\rangle`$ の指数を $`h`$ とする。ノルム 1 の代表元は有界な $`S`$ の格子点なので $`h`$ は有限であり、各主イデアルの正の生成元はちょうど $`h`$ 軌道をなす。従って $`hA(x)=\#(L\cap x^{1/3}S)`$ である。

体積要素は $`3t^2/(2v)\,dt\,dv\,d\theta`$ なので $`\operatorname{vol}(S)=\pi\log\alpha`$。境界は $`t=1`$ の面と $`v=1,\alpha`$ の二つの円錐面で覆え、各面には有界な導関数をもつパラメータ表示がある。拡大率 $`T\ge1`$ に対して境界と交わる固定格子の基本平行六面体は $`O_K(T^2)`$ 個である。実際、それぞれの面のパラメータ領域を一辺 $`O(1/T)`$ に分けると、拡大後の各小区画の直径が有界になり、交わる格子セル数も一様に有界になる。よって、ある $`\kappa>0`$ について
```math
  A(x)=\kappa x+O_K(x^{2/3}),\qquad
  \kappa=\frac{2\pi\log\alpha}{h\sqrt{23}}\qquad(x\ge1).
  \tag{1}
```
一般の数体でも同じ境界計数を各イデアル類に適用できる。[Sutherland, 第18講、補題18.7・定理18.9](https://math.mit.edu/classes/18.785/2015fa/LectureNotes18.pdf)

この体では $`h=1`$、従って $`\kappa=2\pi\log\alpha/\sqrt{23}`$ である。実際、実成分 $`1<u<\alpha<4/3`$ の正の単数があるとすると、複素共役対の絶対値は $`u^{-1/2}`$ で、そのトレース $`s`$ は $`-1<s<4`$ を満たす整数である。三つの共役の二次基本対称式も整数で、値は $`g_s(u)=1/u+su-u^2`$ となる。$`s\le3`$ と $`2u+u^{-2}>3`$ から $`g_s`$ はこの区間で狭義減少する。また $`g_s(1)=s`$、$`\alpha^{-1}=\alpha^2-1`$ より $`g_s(\alpha)=s\alpha-1\ge s-1`$。よって $`s-1<g_s(u)<s`$ となり矛盾する。各単数軌道の代表元は $`1\le u<\alpha`$ にあるから、正の単数は $`\alpha`$ の冪に尽きる。

## 2. 格子点計数を階乗の対数に移す

素イデアルを $`\mathfrak p`$、その絶対ノルムを $`q`$ と書き、
```math
  b(m)=\sum_{\mathfrak p,k\ge1:\,q^k=m}\log q,\qquad
  G(N)=\sum_{m\le N} b(m)\Big\lfloor\frac Nm\Big\rfloor
```
とおく。ここでは 23 上も含める。同じ有理素数 $`p`$ 上の剰余次数 $`f_{\mathfrak p}`$ と分岐指数 $`e_{\mathfrak p}`$ は $`\sum_{\mathfrak p\mid p} e_{\mathfrak p}f_{\mathfrak p}=3`$ を満たす。従って $`b(m)\le 3\Lambda(m)`$ である。ここで $`\Lambda(p^j)=\log p`$（$`j\ge1`$）、他の整数では $`\Lambda(m)=0`$ である。

初等的な上界 $`\psi(x)=\sum_{m\le x}\Lambda(m)\le4(\log 2)x`$ を使う。実際、各 $`k\ge1`$ で $`n<p^k\le2n`$ なら $`\lfloor 2n/p^k\rfloor-2\lfloor n/p^k\rfloor=1`$ である。従って $`\psi(2n)-\psi(n)\le\log\binom{2n}{n}\le2n\log2`$。2 の冪で足し上げて直上の冪まで拡張すればよい。特に $`B(x)=\sum_{m\le x}b(m)\le12(\log2)x`$。部分和分により
```math
   \sum_{m\le N}\frac{b(m)}{m^{2/3}}
   =\frac{B(N)}{N^{2/3}}+\frac23\int_1^N\frac{B(t)}{t^{5/3}}\,dt
   =O(N^{1/3}).                                             \tag{2}
```

ノルム $`N`$ 以下の全整イデアルの対数ノルム和を $`T(N)`$ とする。(1) と部分和分から
```math
  T(N)=A(N)\log N-\int_1^N A(t)\frac{dt}{t}
      =\kappa(N\log N-N+1)+O_K(N^{2/3}\log(2N)).
```
一方、イデアルの一意分解から $`T(N)=\sum_{m\le N}b(m)A(N/m)`$ が厳密に成り立つ。これは $`\mathfrak p^k`$ で割れるイデアルの数が $`A(N/q^k)`$ に等しいためである。(1) より $`y\ge1`$ で $`\lfloor y\rfloor-A(y)/\kappa=O_K(y^{2/3})`$。従って (2) を使うと
```math
  |G(N)-T(N)/\kappa|
    \ll_K N^{2/3}\sum_{m\le N} b(m)m^{-2/3}\ll_K N .
  \tag{3}
```
これで $`G(N)=N\log N+O_K(N)`$ が出る。

## 3. 23 と高い剰余次数の寄与

23 上を除く数体階乗のノルムの対数を
```math
  F_K(N)=\sum_{\mathfrak p\nmid23}\log q
             \sum_{k\ge1}\Big\lfloor\frac{N}{q^k}\Big\rfloor
```
とする。23 上の和は $`0\le G(N)-F_K(N)\le3N\log(23)/22`$ と抑えられる。実際、$`\sum_k\lfloor N/q^k\rfloor\le N/(q-1)`$、$`q=23^{f_{\mathfrak p}}`$、$`\sum_{\mathfrak p\mid23} f_{\mathfrak p}\le3`$ である。

$`p\ne23`$ 上の剰余次数 1 の完備化は $`\mathbf Z_p`$ である。そこに写った $`\alpha`$ の剰余類には、長さ $`N`$ の整数列 $`0,\ldots,N-1`$ が各 $`p^k`$ につき少なくとも $`\lfloor N/p^k\rfloor`$ 回入る。従って $`v_{\mathfrak p}(J_N)\ge v_p(N!)`$。剰余次数が 2 以上のときは $`R=\mathbf Z[\alpha]`$ より $`\bar\alpha`$ が剰余体を生成し、すべての $`\alpha-j`$ は単元である。$`M_N`$ による切り詰めを適用すると、$`\log I_N`$ は $`F_K(N)`$ のうち剰余次数 1 の項の和に等しい。これが $`\Lambda_N`$ 固有の局所的な入力である。[整数ジェットの局所補題](cm/CM実験.md)

高い剰余次数の項の重みを
```math
 b_{\ge2}(m)=
 \sum_{\substack{\mathfrak p\nmid23,\ f_{\mathfrak p}\ge2,\ k\ge1\\q^k=m}}\log q,
 \qquad B_{\ge2}(x)=\sum_{m\le x}b_{\ge2}(m)
```
とおく。$`p^{f_{\mathfrak p}k}\le x`$ なら $`p^k\le\sqrt{x}`$ なので、各 $`p,k`$ について $`\sum_{\mathfrak p\mid p} f_{\mathfrak p}\le3`$ を使えば
```math
  B_{\ge2}(x)\le3\psi(\sqrt{x})\le 12(\log2)\sqrt{x}.
```
従って
```math
 \beta=\sum_{m\ge1}\frac{b_{\ge2}(m)}m
      =\sum_{\mathfrak p\nmid23,\ f_{\mathfrak p}\ge2}
       \frac{\log q}{q-1}
```
は絶対収束する。床関数の誤差を一方向に評価し、残りを部分和分すると
```math
\begin{aligned}
 0&\le \beta N-\big(F_K(N)-\log I_N\big)\\
  &\le B_{\ge2}(N)+N\sum_{m>N}\frac{b_{\ge2}(m)}m
    =N\int_N^\infty\frac{B_{\ge2}(t)}{t^2}\,dt
    \le24(\log2)\sqrt N .                                    \tag{4}
\end{aligned}
```
これで $`\log I_N=N\log N+O_K(N)`$ が従う。さらに $`\log N!=N\log N-N+O(\log(2N))`$、$`v_{23}(N!)=N/22+O(\log(2N))`$ なので $`D_N=O_K(N)`$ である。

平方根規模まで評価できたのは (4) の剰余次数 2 以上の寄与である。中心化した指数全体で $`D_N=cN+O_\varepsilon(N^{1/2+\varepsilon})`$ を得るには、(3) で $`O_K(N)`$ とした $`G(N)-T(N)/\kappa`$ の線形主項と残差を制御し、$`T(N)`$ 側の格子点計数誤差との関係を評価する必要がある。
