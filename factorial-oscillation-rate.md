# 元の階乗格子の両側振動は平方根の三重対数倍に達する

$`q=23,31`$ に対し、それぞれ $`\alpha^3-\alpha-1=0,\ \alpha^3+\alpha+1=0`$ とする。$`R=\mathbf Z[\alpha]`$, $`M_n=n!/q^{v_q(n!)}`$, $`J_n=\prod_{j=0}^{n-1}(\alpha-j)`$ とし、
```math
 I_n=[R:M_nR+J_nR],\qquad D_n=\log I_n-\log M_n.
```
**定理。** 各体について $`\log_3 n=\log\log\log n`$ とすると
```math
 \limsup_{n\to\infty}\frac{D_n-c_qn}{\sqrt n\,\log_3 n}\ge1,\qquad
 \liminf_{n\to\infty}\frac{D_n-c_qn}{\sqrt n\,\log_3 n}\le-1.       \tag{1}
```
これは固定した両体にそれぞれ成立する無条件の下界である。臨界線外の零点や、零点高さの線形独立性に仮定を置かない。従来の有限個の零点による定数倍の振動から、元の階乗格子について振幅が無限に大きくなる速さを示した。$`1`$ は最適定数を主張するものではない。[従来の有限帯域の評価](index-landau.md)・[本稿で使う混合一次モーメント](factorial-zero-moment.md)

## 中心定数と完全な対数微分への移行

$`L=L_{\tau_q}`$ を標準表現の原始 $`L`$ 関数、$`L^*=(1-q^{-s})L(s)`$ とし、$`G=-L'/L,\ G_* = -(L^*)'/L^*`$ とする。$`F_n`$ を $`q`$ 上を除く数体の階乗の対数ノルム、$`\delta_q=\sum_{\mathfrak p\nmid q,\ f_{\mathfrak p}\ge2}(\log\mathrm N\mathfrak p)/(\mathrm N\mathfrak p-1)`$ とする。二つの体で
```math
 c_q=G_*(1)-\delta_q,\qquad
 E_q(n)=\delta_q n-F_n+\log I_n
       =-\zeta(1/2)\sqrt n+o(\sqrt n).
```
従って $`D_n-c_q n=[F_n-\log M_n-G_*(1)n]+E_q(n)`$。$`\sqrt n\log_3 n`$ の尺度では $`E_q`$ の寄与は 0 に収束する。[高剰余次数の格子の評価](INDEX.md)・[−31での証明](index-second-field.md)

原始 $`G(s)=\sum\lambda(m)m^{-s}`$ の係数を使い、
```math
 b(x)=\sum_{m\le x}\lambda(m)\lfloor x/m\rfloor-G(1)x\quad(x\ge1)
```
とする。両体で $`q`$ の局所因子は $`(1-q^{-s})^{-1}`$。$`\sum_{q^j\le n}\log q\lfloor n/q^j\rfloor=(\log q)v_q(n!)`$ と $`G(1)-G_*(1)=\log q/(q-1)`$ だから、$`s_q(n)`$ を $`q`$ 進の各桁の和として
```math
 b(n)=F_n-\log M_n-G_*(1)n-\frac{\log q}{q-1}s_q(n).
```
この最後の項は $`O(\log(2n))`$。$`n=\lfloor x\rfloor`$ で $`b(x)=b(n)+O(1)`$ である。したがって以下では人工的なオイラー因子の零点を持たない $`G`$ を使える。

二つの経路で得た区間はそれぞれ重なる。次表は Epstein ゼータ経路からの区間である。

| $`q`$ | $`G_*(1)`$ | $`\delta_q`$ | $`c_q`$ |
|---:|---:|---:|---:|
| 23 | $`-1.15958719001668514222\pm10^{-20}`$ | $`0.75083394363725757\pm2.62\,10^{-18}`$ | $`-1.91042113365394271\pm4.81\,10^{-18}`$ |
| 31 | $`-1.015204661358414760748\pm10^{-21}`$ | $`0.76782144425608759\pm5.43\,10^{-18}`$ | $`-1.78302610561450235\pm6.17\,10^{-18}`$ |

一方は $`u^2+uv+(q+1)v^2/4`$ と $`2u^2+uv+(q+1)v^2/8`$ の Epstein ゼータを Bessel 級数で計算する。$`q=31`$ に替えると、既存の打切り不等式 $`z>7r`$ の左辺は大きくなり、係数の上界も同じである。もう一方は二つの形式のテータ係数による折返し Mellin 積分、Hurwitz ゼータ、および $`S_3`$ の2冪・3冪補正から計算する。後者の $`c_{31}`$ は $`-1.78302610561450235\pm6.18\,10^{-18}`$。両経路は CM 対応と Arb の区間演算を共有する。[Epstein ゼータ経路](index-independent.py)・[折返し積分経路](index_constant.py)・[積分・級数の打切り評価](INDEX.md)

~~~powershell
uv run --no-project --with python-flint==0.9.0 python -B index-independent.py --q 31
uv run --no-project --with python-flint==0.9.0 python -B index_constant.py --q 31
~~~

## 臨界線外の極の扱い

$`\Re s>1`$ で床関数の Mellin 変換を取ると
```math
 \int_1^\infty b(x)x^{-s-1}dx=\zeta(s)G(s)/s-G(1)/(s-1).
```
$`s=1`$ は可除。両体とも正の実軸上で $`L(\sigma)>0`$ なので、この変換は正の実軸上で正則である。[実軸の正値性](weight-oscillation-rate.md)

$`\Re\rho=\beta>1/2`$ の $`L`$ の零点で $`\zeta(\rho)\ne0`$ なら、非実極の留数は $`-m_\rho\zeta(\rho)/\rho\ne0`$。Landau の非負 Mellin 変換の比較を $`Cx^\beta\pm b(x)`$ に適用すると、$`b(x)/x^\beta`$ の上極限・下極限はそれぞれ $`\pm m_\rho|\zeta(\rho)/\rho|`$ を外側から挟む。従って (1) の両側はそれぞれ $`+\infty,-\infty`$。最右零点の存在は仮定しない。[Landau 比較の詳細](index-landau.md)

残る場合は
```math
 L(\rho)=0,\quad\Re\rho>1/2\quad\Longrightarrow\quad\zeta(\rho)=0. \tag{2}
```
両関数の関数等式と共役対称性により、$`0<\Re\rho<1/2`$ の $`L`$ の零点でも $`\zeta(\rho)=0`$。$`G`$ の極は零点の重複度によらず単純で、したがって各共通零点で $`\zeta G`$ は正則になる。以降の零点和には臨界線上の全零点を重複度つきで入れ、寄与が 0 の項も許す。

## 平滑公式と三重対数

非負で偶、積分1、台が $`[-1,1]`$ の $`C^\infty`$ 関数 $`k`$ を固定し、$`K(z)=\int k(v)e^{zv}dv,\ \widehat k(t)=K(it)`$ とする。$`A(u)=e^{-u/2}b(e^u)`$ とおく。$`T\ge2,\ y\ge2`$ で
```math
 \int k(v)A(y+v/T)\,dv
 = Z_T(y)+O_k\!\left((1+y)e^{-y/2}
               +e^{-3y/4}T^{3/4}\log(2T)\right),
\quad
 Z_T(y)=2\Re\sum_{\gamma>0}
        \frac{-m_\gamma\zeta(\rho)}{\rho}
        \widehat k(\gamma/T)e^{i\gamma y},\quad\rho=1/2+i\gamma .    \tag{3}
```
実部2上の平滑 Perron 積分で、中心化前の被積分関数は $`\zeta(s)G(s)e^{(s-1/2)y}K((s-1/2)/T)/s`$。$`s=1`$ の留数は積分した中心項 $`G(1)e^{y/2}K(1/(2T))`$ と打ち消す。$`s=0`$ は高々二位の極で最初の誤差を与える。実部 $`-1/4`$ の残線では関数等式と絶対収束から $`|\zeta(s)|\ll(1+|\Im s|)^{3/4}`$, $`G(s)\ll\log(2+|\Im s|)`$。$`K`$ は固定縦帯で $`(1+|\Im s|/T)^{-M}`$ より任意次数まで減衰する。水平辺は単位区間で $`L`$ の零点高さから $`\gg1/\log V`$ 離すことができ、その上では $`G(s)\ll\log^2 V`$。これらにより残線と水平辺を処理する。各 $`T`$ の留数和は絶対収束する。[平滑 Perron 反転と高さの選択](weight-oscillation-rate.md)

ここで全零点を数える混合一次モーメントを使う。(2) によって線外項は 0 なので、
```math
 U(t)=\sum_{0<\gamma\le t}m_\gamma\zeta(1/2+i\gamma),\qquad
 \Re U(t)=t\log t/\pi+O_q(t),\quad
 \int_2^\infty |\Im U(t)|\,dt/t^2<\infty.                           \tag{4}
```
最後は一次モーメントの虚部誤差から従う。係数 $`1/\pi`$ は次数2に由来する。[混合一次モーメントの導出](factorial-zero-moment.md)

$`-1/\rho=i/\gamma+O(\gamma^{-2})`$ に替える誤差は有界である。実際、臨界線上の $`\zeta`$ の凸性評価 $`\ll_\varepsilon (1+\gamma)^{1/4+\varepsilon}`$ と、高さ1当たり $`O(\log(2+\gamma))`$ の零点数を使える。(4) に対して部分積分する。虚部に掛かる重み $`\widehat k(t/T)\cos(t/T)/t`$ の微分は $`O_k(t^{-2})`$。実部の重みは $`T^{-1}g(t/T)`$, $`g(v)=\widehat k(v)\sin(v)/v`$。$`\int v|g'(v)|dv<\infty`$ より $`O_q(t)`$ の誤差は $`O_{q,k}(1)`$ に移る。Fourier 反転または Abel 因子を入れた Dirichlet 積分で $`\int_0^\infty g(v)dv=\pi/2`$。よって
```math
                     Z_T(\pm1/T)=\mp\log T+O_{q,k}(1).               \tag{5}
```

任意に小さい固定 $`\eta>0`$ に対し $`R=T^{1+\eta}, Q=\lceil T^2\rceil`$ とする。$`R`$ 以下の相異なる高さが $`l\ll R\log(2R)`$ 個あるとき、$`T\gamma/(2\pi)`$ の同時近似により $`Y=Tj,\ 1\le j\le Q^l`$ で $`|e^{i\gamma Y}-1|\le 2\pi/Q`$ を同時に満たせる。低い帯域からの位相誤差は $`O_\varepsilon(Q^{-1}R^{1/4+\varepsilon}\log(2R))=o(1)`$（例えば $`0<\eta<1/2`$）。高い帯域の絶対和は $`O_{M,\varepsilon}(T^M R^{-M+1/4+\varepsilon}\log(2R))=o(1)`$ であり、先に $`\eta`$ を固定して $`M`$ を大きく取る。従って (5) は $`Y\pm1/T`$ に移り、$`Y\ge T`$ より (3) の残差も消える。非負の核から $`u_+\in[Y-2/T,Y]`$ と $`u_-\in[Y,Y+2/T]`$ に正負の値 $`\pm(\log T-O(1))`$ を外側から挟む $`A`$ の値がある。

$`n_\pm=\lfloor e^{u_\pm}\rfloor`$ は無限に向かい、$`\log_3 n_\pm\le\log\log(Y+2)\le(1+\eta)\log T+O_\eta(\log\log T)`$。$`E_q`$ の $`O(\sqrt n)`$、桁和の $`O(\log(2n))`$、実数 $`x`$ と $`\lfloor x\rfloor`$ の中心の差 $`O(1)`$ は、すべて $`\sqrt n\log_3 n`$ で割ると消える。$`\eta\downarrow0`$ で (1) が従う。

## 判別式 −23 の階乗格子における正負の振れの間隔

$q=23$ の標準 Artin $L$ 関数について GRH を仮定する。$E(n)=D_n-c_{23}n$ とおく。任意の固定した $0<b,\theta<1$ に対し、$n_+\to\infty$ となる整数対 $n_+<n_-$ の列を取り、各対で次の三つを同時に満たせる。

$$
E(n_+)>b\sqrt{n_+}\log_3 n_+,\qquad
E(n_-)<-b\sqrt{n_-}\log_3 n_-,\qquad
n_--n_+\ll_{b,\theta}\frac{n_+}{(\log\log n_+)^\theta}.
$$

両符号で同じ核の台を $[-1/2,1/2]$ に取ると、(5) の主係数が保たれ、床を取っても順序が保たれて $n_--n_+\ll n_+/T$ となる。$0<\eta<\min(1/2,1/b-1,1/\theta-1)$ を先に固定する。再現時刻の上界 $Y\le TQ^l$ から $\log\log n_+\le\log Y\ll_\eta T^{1+\eta}\log^2(2T)$ を得る。$\theta(1+\eta)<1$ は間隔の評価を、$b(1+\eta)<1$ は同じ対での振幅の評価を与える。仮定は (2) まで弱められる。右半平面に相殺されない極が残る場合の近接性は未確定である。[英語の証明](main-theorem.en.md#ordered-excursions-for-the-factorial-lattice)・[重み付き和の間隔評価](weight-shift-rate.md#位相の再現時刻と整数への移行)

## 固定閾値を越える整数の頻度

条件 (2) の下では、任意の固定 $`B>0`$ に対して $`W_n=(D_n-c_qn)/\sqrt n>B`$ の整数集合と $`W_n<-B`$ の整数集合はいずれも正の下対数密度を持つ。ここでは (1) の証人の間隔だけから密度を推定せず、平均二乗と非負核を使う。

実際、残留係数 $`-m_\gamma\zeta(\rho)/\rho`$ に Fejér 乗数 $`(1-\gamma/T)_+`$ を掛けると、(4) の部分積分により $`\pm 1/T`$ の有限和は $`\mp c_F\log T+O_q(1)`$ となる。ここで $`c_F=(2/\pi)\int_0^1(1-v)\sin(v)\,dv/v>0`$。格子補正による定数 $`-\zeta(1/2)`$ を加えても、十分大きい固定 $`T`$ では両閾値を厳密に越える。単位高さの零点数、ゼータの凸性上界、共通零点の消去、中心の $`L(1/2)>0`$ を入力とする平均二乗の議論は $`q=31`$ にも適用できる。有限帯域多項式は位相の流の閉包で連続なので、閾値を越える非空開集合は正の Haar 測度を持つ。非負 Fejér 核を通した平均と Cauchy–Schwarz により、整数の下対数密度に移る。線外の極が残る場合にこの密度の結論は使わない。[平均二乗と閾値を移す証明](index-density.md)・[両体での定量的な頻度](factorial-tail-frequency.md)
