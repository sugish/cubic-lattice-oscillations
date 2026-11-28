# 格子指数の条件付き対数平均と分散

$`W_n=(D_n-cn)/\sqrt n`$、$`d=-\zeta(1/2)`$ とする。$`L_\tau`$ の実部 $`1/2`$ より右の零点がすべて $`\zeta`$ の零点でもあると仮定する。$`L_\tau`$ の GRH はこの仮定を満たす。臨界線上の相異なる正の零点高さを $`\gamma`$、$`\rho_\gamma=1/2+i\gamma`$、$`m_\gamma=\operatorname{ord}_{\rho_\gamma}L_\tau`$ と書く。すると
```math
 \lim_{X\to\infty}\frac1{\log X}\sum_{n\le X}\frac{W_n}{n}=d,\qquad
 \lim_{X\to\infty}\frac1{\log X}\sum_{n\le X}\frac{(W_n-d)^2}{n}
   =V:=2\sum_{\gamma>0}
       \left|m_\gamma\frac{\zeta(\rho_\gamma)}{\rho_\gamma}\right|^2,
       \qquad 0.81345209<V<1.039142 .
```
留数の平方和 $`V`$ の数値上下界は無条件に成立する。零点包含を仮定して、この和を実際の格子指数の分散と同定する。零点の重複度は二乗の内側に入り、$`\zeta`$ との共有零点の寄与は消える。零点間の線形独立性は使わない。別の短い証明でも $`V<1.208394`$ を得る。[有限範囲の集計](index-partial-variance.md)・[ポアソン核による上界](index-tail-poisson.md)・[別の平滑化による上界](index-tail-fixed.md)・[零点包含と誤差評価の同値性](index-equivalence.md)

## 境界のメリン変換

$`A(u)=e^{-u/2}(F_{\lfloor e^u\rfloor}-\log M_{\lfloor e^u\rfloor}-g e^u)`$, $`g=G(1)`$ とおく。零点包含から $`A(u)=O((1+u)^3)`$ が従う。従って正の実部を持つ $`z`$ で Laplace 変換 $`Q(z)`$ が収束し、$`s=1/2+z`$ と書けば
```math
 Q(z)=\frac{\zeta(s)G(s)}{s}-\frac{g}{s-1}.
```
$`\Re z=0`$ に残りうるのは単純極で、$`i\gamma`$ における留数は $`a_\gamma=-m_\gamma\zeta(\rho_\gamma)/\rho_\gamma`$。負の高さには共役の留数があり、原点は正則である。[変換と実軸の正則性](index-landau.md)

$`0<h\le1/4,\ U\ge10,\ U\le|t|\le2U`$ とする。[同値性の証明、式 (7)–(8)](index-equivalence.md) で $`|\zeta(s)G(s)|\ll M_h(t) H_h(t)`$、$`\int_U^{2U} H_h(t)^2dt\ll h^{-1}U\log^2(2U)`$ を得た。ここで $`s=1/2+h+it`$、$`M_h`$ は半径 $`h/2`$ の円板上の $`|\zeta|`$ の上限である。この円板で $`|\zeta|\ll U^{5/16}`$。実際、$`\sigma=-1/8`$ では関数等式と Stirling の公式から $`O(U^{5/8})`$、$`\sigma=9/8`$ では $`O(1)`$。極を $`(s-1)/(s+1)`$ で除き Phragmén–Lindelöf の凸性評価を使うと、$`\sigma\ge1/2`$ の必要な帯で所要の指数を得る。よって
```math
 h\int_{U\le|t|\le2U}|Q(h+it)|^2\,dt
       \ll U^{-3/8}\log^2(2U).
 \tag{1}
```
右辺を倍々の区間で足すと、高さ $`T`$ より先の積分は $`h`$ に一様に $`O(T^{-3/8}\log^2(2T))`$ に収まる。

Plancherel の公式によれば
```math
 2h\int_0^\infty |A(u)|^2e^{-2hu}\,du
      =\frac{h}{\pi}\int_{\mathbb R}|Q(h+it)|^2\,dt .
 \tag{2}
```
高さ $`T`$ を極から外して固定し、$`[-T,T]`$ で各極を交わらない固定区間に囲む。各区間では $`Q(z)=a_\gamma/(z-i\gamma)+O_T(1)`$ で、他の部分は一様有界。$`h\int_{\mathbb R}(h^2+t^2)^{-1}dt=\pi`$ より、各区間の (2) への寄与は $`|a_\gamma|^2`$ に収束する。交差項は $`O_T(h\log(1/h))`$。これと (1) から、まず $`h\downarrow0`$、次に $`T\to\infty`$ として (2) の極限が $`V<\infty`$ となる。

## 指数重みを外して整数に戻す

$`Y\to\infty`$ とし、正測度 $`Y^{-1}e^{-u/Y}|A(u)|^2du`$ を $`v=e^{-u/Y}`$ によって $`[0,1]`$ に移す。(2) で $`2h=(k+1)/Y`$ とすると、第 $`k`$ モーメントは $`V/(k+1)`$ に収束する。多項式近似によりこの測度は $`V\,dv`$ に弱収束する。極限測度が $`v=e^{-1}`$ に原子を持たないので、$`\mathbf1_{[e^{-1},1]}(v)/v`$ を積分すると $`Y^{-1}\int_0^Y |A(u)|^2du\to V`$ を得る。同じ証明で $`A-1`$ を使うと、変換 $`Q(z)-1/z`$ は原点に留数 $`-1`$ をもち、(1) は引き続き成立する。従って $`|A-1|^2`$ の平均は $`V+1`$ となり、差を取れば $`A`$ の平均が 0 になる。

$`n=\lfloor e^u\rfloor`$ とすると、既知の補正と整数への丸めから $`W_n-d=A(u)+o(1)`$ が一様に成り立つ。平均二乗が有界なので Cauchy–Schwarz によりこの差は平均にも分散にも影響しない。各区間の長さ $`\log(1+1/n)`$ を $`1/n`$ に置き換える際の未正規化誤差は $`O(\sum_{n\ge1}n^{-2}\log^6(2n))=O(1)`$ で、末尾の部分区間の寄与も有界である。これで冒頭の二式が従う。[剰余次数の補正](INDEX.md)・[整数化の評価](index-landau.md)

正の零点高さの任意の有限集合 $`J`$ について $`P_J(u)=2\Re\sum_{\gamma\in J}a_\gamma e^{i\gamma u}`$ を差し引くと、その Laplace 変換は対応する共役な極の主要部を正確に消し、高さが十分大きい二倍区間で差し引いた変換は $`O_J(1/U)`$ である。同じ証明と $`|P_J(u)-P_J(\log n)|=O_J(1/n)`$ により、$`(W_n-d-P_J(\log n))^2`$ の対数平均はちょうど $`2\sum_{\gamma\notin J,\,\gamma>0}|a_\gamma|^2`$ に等しい。

高さ 80,000 未満の 255,148 本の寄与は $`0.81345209<V(80000)<0.81345233`$ である。別計算では、比 $`17/16`$ の区間で Riemann–Siegel 和を同じ項数に固定し、五つの素数で対数微分係数の上界を改善した。高さ 80,000 以上の寄与はこの方法で $`0.596431885449`$ 未満となり、独立に $`V<1.409885`$ を得る。[部分分散の検算](index-partial-variance.md)・[短い区間を使った尾部の証明](index-tail-sampling.md)
