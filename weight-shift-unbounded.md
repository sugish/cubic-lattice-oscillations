# 正のシフトを持つ格子和は平方根の任意の固定倍を両方向に超える

判別式 $`-q=-23,-31`$ の三次体の標準指標に対応する $`L`$ 関数を $`L`$、$`L^*(s)=(1-q^{-s})L(s)=\sum a(d)d^{-s}`$ とする。$`P(x)=\sum_{p^k\le x,\ p\ne q}\tau(g_p)\log p`$ とし、$`S_h(x)=\sum_{d\le x}a(d)d^{-h}P(x/d)`$ とおく。すべての固定した $`h>0`$ について**無条件に**
```math
 \limsup_{n\to\infty}\frac{S_h(n)}{\sqrt n}=+\infty,\qquad
 \liminf_{n\to\infty}\frac{S_h(n)}{\sqrt n}=-\infty .
```
$`P`$ を素数のみの和 $`\theta_\tau`$、または $`\tau(g_p^k)`$ を用いる $`\Psi^*`$ に替えても成立する。端点 $`h=0`$ の $`S_0(n)/\sqrt n`$ は $`-L^*(1/2)`$ に収束する。[シフト和のメリン変換](weight-shift.md)・[端点の漸近式](weight-main-term.md)

## 臨界線の右に零点がある場合

両方の $`q`$ で $`L(\sigma)>0`$ が実軸 $`\sigma>0`$ で成り立つ。実際、自己双対な二次形式のテータ級数の差 $`f`$ に対する Fricke 変換により、完備関数の実点での値は $`t\ge1`$ に限った $`f(it/\sqrt q)(t^{\sigma-1}+t^{-\sigma})`$ の積分である。$`z=e^{-2\pi t/\sqrt q}<1/3`$、$`f=\sum_{n\ge1}a_0(n)z^n`$ と書く。原始係数は $`a_0(1)=1, a_0(2)=\tau(g_2)\ge-1, |a_0(n)|\le d(n)\le n`$ を満たすため、
```math
 f/z\ \ge\ 1-1/3-\sum_{n\ge3}n3^{1-n}=1/12 .
```
$`1-q^{-\sigma}>0`$ なので $`L^*(\sigma)>0`$ も従う。[テータ変換と原始係数](weight-main-term.md)

$`G=-(L^*)'/L^*`$ とすると、メリン変換は $`L^*(s+h)(G(s)-H(s))/s`$。$`H`$ は $`\Re s>1/2`$ で正則である。右零点から始め、$`\rho+h`$ も零点である限り右へ進むと、絶対収束するオイラー積のため有限回で、$`\beta=\Re\rho>1/2`$ かつ $`L^*(\rho+h)\ne0`$ となる零点に達する。ここには非零の留数 $`-m_\rho L^*(\rho+h)/\rho`$ が残る。一方、$`\sigma>1/2`$ の実点はすべて正則である。従って非負の尾部に Landau の定理を適用すると、$`S_h(x)/x^\beta`$ の上極限はこの留数の絶対値以上、下極限はその負値以下である。[Landau の積分比較](index-landau.md)

## すべての非自明零点が臨界線上にある場合

関数等式により、これで残りの可能性を尽くす。$`\rho=1/2+i\gamma`$、$`w_\gamma=L^*(\rho+h)`$ とする。零点高さ $`\gamma>0`$ を一度ずつ取り、多重度 $`m_\gamma`$ を付ける。零点での平均値から
```math
 A_h(t)=\sum_{0<\gamma\le t}m_\gamma w_\gamma
       =N^+(t)+c_h t+o_h(t),\qquad c_h\in\mathbb R .
```
従って $`\Re A_h(t)=t\log t/\pi+O_h(t)`$、$`\Im A_h(t)=o_h(t)`$。ここで $`N^+(t)`$ は原始関数の重複度込みの正の零点数である。[シフト値の零点平均](weight-shift-moment.md)・[Lagarias, Theorem 2.1(4)](https://arxiv.org/pdf/math/0404394)

高さ $`T`$ を零点から外す。非実極の Fejér 和は
```math
 P_T(y)=2\Re\sum_{0<\gamma<T}\left(1-\frac\gamma T\right)
           \frac{-m_\gamma w_\gamma}{\rho}e^{i\gamma y}.
```
$`-1/\rho=i/\gamma+O(\gamma^{-2})`$ と置き換える総誤差は $`O_h(1)`$。実際、GRH 下では $`|w_\gamma|\ll_{h,\varepsilon}(1+\gamma)^\varepsilon`$ が成り立ち、$`N^+(t)\ll t\log(2t)`$ と部分積分すれば誤差は絶対収束する。[シフト点の増大評価](weight-shift.md)

$`k(v)=(1-v)\sin(v)/v`$ を $`v=0`$ で連続に延長し、$`J=\int_0^1 k(v)\,dv>0`$ とする。$`y=\pm1/T`$ で実部の累積和に掛かる正弦重みは符号を除き $`k(t/T)/T`$ で、その導関数は $`O(T^{-2})`$。従って部分積分により $`\Re A_h(t)`$ の $`O_h(t)`$ の寄与は $`O_h(1)`$ である。主項を積分すると
```math
 \frac1\pi\int_0^1 k(v)(\log T+\log v+1)\,dv
       =\frac{J}{\pi}\log T+O(1).
```
一方、虚部に掛かる余弦重みは $`(1/t-1/T)\cos(t/T)`$ で、その導関数の絶対値は $`2/t^2`$ 以下である。最小の正の零点高さより下の固定点から部分積分すると、$`\Im A_h(t)=o_h(t)`$ の寄与は $`o_h(\log T)`$。実際、任意の $`\delta>0`$ に対し、十分大きい $`t`$ では積分を $`2\delta\int dt/t`$ で抑えられる。両重みは上端で消える。これで
```math
 \boxed{P_T(\pm1/T)=\mp\frac{2J}{\pi}\log T+o_h(\log T)}
```
となる。実際、零点平均の冪節約 $`\Im A_h(t)=O_h(t^{1-\kappa_h})`$、$`\kappa_h>0`$ を用いると、余弦項の部分積分は $`\int_1^\infty t^{-1-\kappa_h}dt<\infty`$ により有界で、上式の剰余を **$`O_h(1)`$** にできる。先頭係数の絶対値は $`2J/\pi=0.30964254750185\ldots`$ で、固定した $`h>0`$ および $`q`$ に共通である。これは Fejér 和の帯域 $`T`$ に関する漸近式である。

$`G-H`$ における $`H`$ は、臨界線の非実点で正則である。$`s=1/2`$ での実極が Ingham の多項式に加える定数は $`-L^*(1/2+h)`$ で、素数のみの和でも同じである。$`\Psi^*`$ では $`H=0`$ となり、この定数は 0。各固定 $`T`$ で Ingham の定理と有限三角多項式の再帰性を用いると、$`S_h(x)/\sqrt x`$ の上下極限はこの定数に $`P_T(y)`$ を足した値をはさむ。$`T\to\infty`$ とし、$`S_h(x)=S_h(\lfloor x\rfloor)`$ を使えば結論を得る。零点の単純性や高さの線形独立性は用いない。[境界上の補正](weight-main-term.md)・[Ingham, Theorem 1](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1942.Ingham.pdf)
