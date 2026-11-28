# 三次体の格子指数が大きな閾値を越える頻度

$`q=23,31`$ のいずれかを固定し、判別式 $`-q`$ の三次体の標準表現の原始 $`L`$ 関数を $`L`$、分岐素数を除いた関数を $`L^*(s)=(1-q^{-s})L(s)=\sum a(n)n^{-s}`$ とする。$`W_n=(D_n-cn)/\sqrt n`$ は階乗格子の誤差、$`P(n)`$ は最小公倍数格子の対数差、$`S_h(n)=\sum_{d\le n}a(d)d^{-h}P(\lfloor n/d\rfloor)`$ とする。表の零点条件は、$`\Re\rho>1/2`$ で $`L(\rho)=0`$ なら $`\zeta(\rho)=0`$ という条件である。[階乗格子](INDEX.md)・[最小公倍数格子](index-inversion.md)・[判別式 $`-31`$](index-second-field.md)

| 数列 $`X_n`$ | 仮定 | 対数平均 $`b`$ |
|---|---|---:|
| $`W_n`$ | 零点条件 | $`-\zeta(1/2)`$ |
| $`S_h(n)/\sqrt n`$、固定 $`h>0`$ | この $`L`$ の GRH | $`-L^*(1/2+h)`$ |
| $`P(n)/\sqrt n`$ | この $`L`$ の GRH | $`-1`$ |

**定理。** 表の各数列について、任意の固定した $`\eta>0`$ と十分大きな実数 $`V`$ に対し
```math
 \min\left\{
   \underline\delta_{\log}\{n:X_n>V\},
   \ \underline\delta_{\log}\{n:X_n<-V\}
 \right\}
 \ \ge\ \exp\!\big[-\exp((1+\eta)V)\big].                    \tag{1}
```
$`\underline\delta_{\log}E=\liminf_{x\to\infty}(\log x)^{-1}\sum_{n\le x,\,n\in E}1/n`$ である。$`V`$ の下限は $`q,\eta`$、固定シフトでは $`h`$ にも依存する。

## 極限分布の平滑化

$`\rho=1/2+i\gamma`$ を $`L`$ の臨界線上の相異なる正の零点、$`m_\gamma`$ を重複度とする。$`\omega(u)=(e^{i\gamma u})_{\gamma>0}`$ の像の閉包を $`K`$、その Haar 確率測度を $`\mu`$ とする。表の順に $`U_\gamma=\zeta(\rho),\,L^*(\rho+h),\,1`$ を取り、
```math
 r_\gamma=-m_\gamma U_\gamma/\rho,\qquad
 F(z)=2\Re\sum_{\gamma>0}r_\gamma z_\gamma
       \quad\text{を }L^2(K,\mu)\text{ の極限として定める。}
```
整数列の対数極限分布は $`b+F`$ の分布である。階乗列では数体階乗のメリン変換が $`\zeta(s)(-(L^*)'/L^*)(s)/s`$ と線形主項の差を与え、有限個の留数を引いた後の対数平均二乗は残りの $`2\sum|r_\gamma|^2`$ に等しい。この証明は固定導手と次数に依存し、$`q=31`$ でも同じである。固定シフトは対応する分子を $`L^*(s+h)`$ とした平均二乗近似を持つ。無重みの $`\Psi^*(x)=\sum_{m\le x}[-(L^*)'/L^*]_m`$ では分子を $`1`$ とする同じ Plancherel 証明が使え、$`\Psi^*(x)-P(\lfloor x\rfloor)=\sqrt x+o(\sqrt x)`$ から表の平均が出る。有限三角和の対数分布は軌道閉包の Haar 分布であり、平均二乗近似により有界リプシッツ関数の積分が極限に移る。[階乗列の平均二乗近似](index-variance.md)・[シフト列の Haar 分布](weight-shift-distribution.md)・[両体での補正](index-second-field.md)

非負偶関数 $`k\in C_c^\infty((-1,1))`$ を $`\int k=1`$ に固定する。$`\widehat k(v)=\int k(t)e^{ivt}\,dt`$ とし、
```math
 F_T(z)=\int k(t)F\big(z\,\omega(t/T)\big)\,dt
       =2\Re\sum_{\gamma>0}r_\gamma\,\widehat k(\gamma/T)z_\gamma .
 \tag{2}
```
積分はまず $`L^2(K)`$ で定義する。右辺は各 $`T`$ について絶対一様収束し、有限和に (2) を適用してから極限を取ると、畳み込みの連続な代表を与える。従って以下の特定の軌道点では $`F_T`$ の右辺を評価できる。

三つの列で、中心となる位相の値は
```math
 F_T(\omega(-1/T))=\log T+O(1),\qquad
 F_T(\omega(1/T))=-\log T+O(1).                              \tag{3}
```
これは平滑な**零点和**の値である。実際 $`\sum_{0<\gamma\le t}m_\gamma U_\gamma`$ の実部は $`t\log t/\pi+O(t)`$、虚部は $`O(t^{1-\kappa})`$（ある $`\kappa>0`$）である。階乗列で臨界線外の零点の寄与は、右側は零点条件、左側は両関数の関数等式によって消える。固定シフトでは離散一次モーメント、無重みでは零点計数公式を使う。$`-1/\rho=i/\gamma+O(\gamma^{-2})`$ として部分積分し、$`\int_0^\infty\widehat k(v)\sin(v)\,dv/v=\pi/2`$ を使うと (3) が得られる。[階乗列の中心位相](factorial-oscillation-rate.md)・[固定シフトの中心位相](weight-shift-rate.md)・[無重みの中心位相](weight-oscillation-rate.md)

## 大きな値を保つ位相の確率

$`0<\delta<\min(1,\eta)`$、$`D=T^{1+\delta}`$ とする。全ての列で $`|r_\gamma|\ll m_\gamma\gamma^{-1+1/3}`$ が $`\gamma\ge1`$ で成り立つ。階乗列には $`\zeta(1/2+i\gamma)\ll_\varepsilon(1+\gamma)^{1/4+\varepsilon}`$ の凸性上界、固定シフトには GRH による $`L^*(\rho+h)\ll_{h,\varepsilon}(1+\gamma)^\varepsilon`$ を使う。高さ $`x`$ までの重複度込みの零点数は $`O(x\log(2x))`$。倍ずつの区間で足せば、任意の固定 $`M>1`$ について
```math
 \sum_{\gamma\le D}|r_\gamma|\ll D^{1/3}\log(2D),\qquad
 \sum_{\gamma>D}|r_\gamma\widehat k(\gamma/T)|
     \ll_{M} T^M D^{1/3-M}\log(2D).
```
後者では $`\widehat k`$ の急減少を使った。$`M\delta>(1+\delta)/3`$ を取ると高い周波数の尾は全ての位相で $`o(1)`$ となる。低い周波数の各座標を $`T^{-2}`$ だけ動かすと、(2) の変化は $`O(T^{-2}D^{1/3}\log(2D))+o(1)=o(1)`$。[ゼータ関数の凸性上界](index-density.md)・[シフト値の増大評価](weight-shift-moment.md)

そこで、$`\gamma\le D`$ の相異なる座標数を $`r\ll D\log(2D)`$、$`Q=\lceil2\pi T^2\rceil`$ とおく。各円を等長の $`Q`$ 個の半開弧に分け、射影した $`r`$ 座標の箱を作る。独立に Haar 測度から取った二点が同じ箱に入る確率は、箱の質量 $`p_j`$ で $`\sum_jp_j^2\ge Q^{-r}`$。このとき、二点の商の各低い座標は $`1`$ から $`2\pi/Q\le T^{-2}`$ 以内にある。商の分布も Haar 測度なので、任意の $`z_0\in K`$ について
```math
 \mu\{z:\ |z_\gamma-(z_0)_\gamma|\le T^{-2}
                           \text{ for all }\gamma\le D\}
 \ge Q^{-r}\ge \exp[-C_\delta T^{1+\delta}\log^2(2T)] .      \tag{4}
```
ここで独立に選んだのは $`K`$ の二点であり、零点の座標間にはどのような整数関係があってもよい。

## 整数の閾値へ戻す

$`s=+1,-1`$ の各符号で $`z_0=\omega(-s/T)`$ とする。(3) の誤差と $`|b|`$ を吸収する固定定数 $`C_0`$ を選び $`T=\exp(V+C_0)`$ とおく。十分大きな $`V`$ で (4) の近傍全体に $`s(b+F_T)>V+1`$ が成り立つ。凸関数 $`x\mapsto(sx-V)_+`$ に Jensen の不等式を適用し、Haar 測度の平行移動不変性を使えば
```math
 \int_K (s(b+F)-V)_+\,d\mu
 \ \ge\ \int_K(s(b+F_T)-V)_+\,d\mu\ \ge\ Q^{-r}.
```
さらに $`V\ge0`$ で $`(s(b+F)-V)_+\le |b+F|`$ なので、Cauchy–Schwarz により
```math
 \mu\{s(b+F)>V\}\ \ge\
 \frac{Q^{-2r}}{\displaystyle\int_K|b+F|^2d\mu}.
```
分母は $`q`$ と列、固定シフトでは $`h`$ に依存する有限正値である。$`\delta<\eta`$ と $`T=\exp(V+C_0)`$ を (4) に代入すると、十分大きな $`V`$ でこの下界は (1) の右辺以上になる。

最後に、対数重み $`1/n`$ での弱収束を開集合 $`\{x:sx>V\}`$ に適用すると、整数集合の下対数密度は上の Haar 確率以上である。このため閾値に原子があっても (1) は成り立つ。結論は各体について個別であり、$`h\downarrow0`$ に一様な主張や両側の確率の等しさ、同じ形の上界を与えるものではない。
