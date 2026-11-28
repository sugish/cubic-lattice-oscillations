# 固定シフトの振動に対する三重対数の下界

$`q=23,31`$ のいずれかを固定する。$`L`$ を対応する三次体の標準表現の原始 $`L`$ 関数、$`L^*(s)=(1-q^{-s})L(s)=\sum a(d)d^{-s}`$ とする。
$`P`$ は最小公倍数格子の対数差、$`\theta_\tau`$ は素数だけを数える格子の対数差、$`\Psi^*`$ は $`q`$ を除いた対数微分係数の累積和である。$`h>0`$ を固定し、$`S_h^B(x)=\sum_{d\le x}a(d)d^{-h}B(x/d)`$、$`\log_3 x=\log\log\log x`$ と書く。三者 $`B=P,\theta_\tau,\Psi^*`$ のそれぞれについて無条件に
```math
 \limsup_{n\to\infty}\frac{S_h^B(n)}{\sqrt n\,\log_3 n}\ \ge 1,
 \qquad
 \liminf_{n\to\infty}\frac{S_h^B(n)}{\sqrt n\,\log_3 n}\ \le -1 .
 \tag{1}
```
この定数は両方の体とすべての固定 $`h>0`$ に共通である。証人が現れる高さと誤差定数は $`h`$ に依存する。[和と格子の定義](index-inversion.md)・[固定シフトの平方根評価](weight-shift.md)

$`L`$ に臨界線より右の零点がある場合、ある $`\beta>1/2`$ に対し $`S_h^B(x)/x^\beta`$ が正負両方向で 0 から離れることがすでに分かっている。この場合 (1) の上下極限は $`+\infty,-\infty`$。以下は残る場合、すなわちこの一つの $`L`$ の GRH を仮定して示す。[零点をシフトしたときの留数と Landau の比較](weight-shift-unbounded.md)

## 時間を指定できる平滑明示公式

$`A(u)=e^{-u/2}S_h^{\Psi^*}(e^u)`$ とおき、$`u<0`$ で 0 とする。偶で非負、積分 1 の $`C^\infty`$ 関数 $`k`$ を台 $`[-1,1]`$ に固定し、
```math
 K(z)=\int_{-1}^1 k(v)e^{zv}\,dv,\qquad \widehat k(t)=K(it).
```
特に $`\widehat k`$ は実偶関数。$`G=-(L^*)'/L^*,\ r=\min(h/2,1/4)`$ とおく。$`T\ge2,\ y>1`$ に対して
```math
 \begin{aligned}
 J_T(y)&=\int_{-1}^1 k(v)A(y+v/T)\,dv\\
 &=2\Re\sum_{\gamma>0}
       \frac{-m_\gamma L^*(\rho+h)}{\rho}\,\widehat k(\gamma/T)e^{i\gamma y}
      +O_{h,\varepsilon,k}\!\left(e^{-r y}T^\varepsilon\log(2T)\right),
 \quad \rho=1/2+i\gamma.
 \end{aligned} \tag{2}
```
高さは相異なるものについて足し、$`m_\gamma`$ が重複度である。(2) は各 $`T`$ で零点和が絶対収束する。

実際、初めは $`\Re s=2`$ で、ラプラス反転の被積分関数は
```math
   \frac{L^*(s+h)G(s)}{s}\,e^{(s-1/2)y}K((s-1/2)/T).
```
この式は絶対収束する級数を用いた平滑 Perron 反転からも得られる。階段関数の不連続点は $`v`$ 積分で測度 0 である。部分積分により任意の $`M>0`$ に対し固定縦帯で $`K((s-1/2)/T)\ll_{k,M}(1+|\Im s|/T)^{-M}`$。$`\Re s=1/2-r`$ に移すと、この線は正の実部にあり、$`q`$ の局所因子の零点と $`1/s`$ の極は通らない。中心 $`L^*(1/2)`$ は非零である。左辺では零点まで水平距離 $`r`$ があり、局所対数微分の展開または関数等式から $`G(s)\ll_h\log(2+|\Im s|)`$。また $`\Re(s+h)\ge1/2+h-r>1/2`$ より GRH 下で $`L^*(s+h)\ll_{h,\varepsilon}(2+|\Im s|)^\varepsilon`$ である。水平辺は高さごとの単位区間から零点を $`\gg1/\log(2+|\Im s|)`$ 避けて選ぶ。そこで $`G(s)\ll\log^2(2+|\Im s|)`$ となり、各 $`T,y`$ を固定して辺を無限に送れる。左辺の絶対積分と通過した零点の留数が (2) を与える。[増大評価・局所零点数](weight-shift-moment.md)・[両体の中心の非消失](weight-shift-unbounded.md)

## 中心位相での係数

(2) の右辺の零点和を $`Z_T(y)`$ とする。離散一次モーメントにより $`A_h(t)=\sum_{0<\gamma\le t}m_\gamma L^*(\rho+h)`$ は
```math
 \Re A_h(t)=\frac{t\log t}{\pi}+O_h(t),\qquad
 \Im A_h(t)=O_h(t^{1-\kappa_h}),\qquad \kappa_h>0 .
```
これから
```math
                 Z_T(\pm 1/T)=\mp\log T+O_{h,k}(1).                 \tag{3}
```
矩形積分による一次モーメントの対角項が実数であるため、虚部には $`t`$ より小さい誤差が使える。[一次モーメントの証明](weight-shift-moment.md)

証明では $`-1/\rho=i/\gamma+O(\gamma^{-2})`$ に置き換える。$`L^*(\rho+h)\ll_{h,\varepsilon}(1+\gamma)^\varepsilon`$、重複度込みの単位区間の零点数 $`O(\log(2+\gamma))`$ から、誤差の絶対和は $`O_h(1)`$。実部に掛かる正弦重みは符号を除いて $`g(t/T)/T,\ g(v)=\widehat k(v)\sin(v)/v`$。$`g`$ は 0 で滑らかで急減少し、$`\int_0^\infty v|g'(v)|\,dv<\infty`$。従って $`\Re A_h(t)`$ の $`O_h(t)`$ 項は部分積分で $`O_h(1)`$。虚部に掛かる重みは $`\widehat k(t/T)\cos(t/T)/t`$ で、その導関数は $`O_k(t^{-2})`$ である。最小の正の零点高さより下の固定正数から積分すれば虚部の寄与も $`O_h(1)`$。主項は符号と係数 $`2/\pi`$ を除き $`\log T\int_0^\infty g(v)\,dv+O_k(1)`$ となる。積分は $`\pi/2`$ である。実際、$`e^{-\epsilon v}`$ を入れて順序を交換すると、$`|u|<1`$ で
```math
 \int_0^\infty e^{-\epsilon v}\cos(uv)\frac{\sin v}{v}dv
 =\tfrac12\!\left(\arctan\frac{1+u}{\epsilon}+
                   \arctan\frac{1-u}{\epsilon}\right)\longrightarrow\frac{\pi}{2}.
```
これを $`k(u)`$ に対して積分し、支配収束を使うと (3) の定数が得られる。

## 位相の再現時刻と整数への移行

$`0<\delta<1`$ を任意に固定し、$`R=T^{1+\delta}`$、$`Q=\lceil T^2\rceil`$ とする。高さ $`R`$ までの相異なる正の零点数を $`N_R\ll R\log(2R)`$ とする。実数 $`T\gamma/(2\pi)`$ の同時 Dirichlet 近似で、ある整数 $`1\le j\le Q^{N_R}`$ が全ての $`\gamma\le R`$ で $`\|jT\gamma/(2\pi)\|_{\mathbf R/\mathbf Z}\le Q^{-1}`$ を満たす。$`Y=Tj`$ とすれば
```math
 T\le Y\le TQ^{N_R},\qquad
 \log\log(Y+2)\le(1+\delta)\log T+O_\delta(\log\log T).
 \tag{4}
```
この構成が時刻の下限 $`Y\ge T`$ も同時に保証する。

$`\gamma\le R`$ の位相を $`Y`$ だけ進める誤差は $`O_{h,\varepsilon,k}(Q^{-1}R^\varepsilon\log(2R))`$。$`\gamma>R`$ の尾は全ての位相で
```math
 O_{h,\varepsilon,k,M}\!\left(T^M R^{-M+\varepsilon}\log(2R)\right)
```
である。これは $`|\widehat k(\gamma/T)|\ll_{k,M}(\gamma/T)^{-M}`$ と零点数による。まず $`\varepsilon>0`$ を小さく取り、次に $`M\delta>(1+\delta)\varepsilon`$ とすれば両誤差は $`o(1)`$。従って $`Z_T(Y\pm1/T)=Z_T(\pm1/T)+o(1)`$ である。ここで使う中心位相の値は (3) の零点和で、(2) 自体を小さい時刻で評価する必要はない。(2) を $`y=Y\pm1/T`$ に適用すれば、その残差は $`e^{-r(T-1/T)}T^\varepsilon\log(2T)=o(1)`$ となる。

$`k`$ は非負で質量 1 なので、$`[Y-2/T,Y]`$ 内のある $`u_+`$ で $`A(u_+)\ge\log T-O_{h,k}(1)`$、$`[Y,Y+2/T]`$ 内のある $`u_-`$ で $`A(u_-)\le-\log T+O_{h,k}(1)`$ を得る。$`n_\pm=\lfloor e^{u_\pm}\rfloor`$ は $`T\to\infty`$ とともに無限に向かう。和は整数間で一定で、$`\log_3 n_\pm\le\log\log(Y+2)`$。よって (4) から上下極限はそれぞれ $`1/(1+\delta)`$ 以上、$`-1/(1+\delta)`$ 以下である。任意の固定 $`\delta>0`$ を使えるので $`\delta\downarrow0`$ として $`\Psi^*`$ について (1) を得る。

最後に、両方の $`B=P,\theta_\tau`$ で、各固定 $`h>0`$ について無条件に
```math
 S_h^{\Psi^*}(x)-S_h^B(x)=L^*(1/2+h)\sqrt x+o_h(\sqrt x).
```
これは非シフトの場合の畳み込み補題に $`u(d)=a(d)d^{-h}`$ を適用すればよい。部分和は部分和分で $`O_h(x^{1/3})`$、絶対値和は $`O(x)`$ であり、どちらの高冪補正も全変動 $`O(\sqrt x)`$ と同じ平方根主項を持つ。従って $`\sqrt n\,\log_3 n`$ で割るとこの差は 0 に収束し、両格子に (1) が移る。[畳み込み補題 (2)–(3)](weight-main-term.md)・[シフトした補正](weight-shift-distribution.md)

**GRH の下での証人の間隔。** 上で $`k`$ の台を $`[-1/2,1/2]`$ に選べば (3) の定数は同じで、$`u_+\le Y-1/(2T)<Y+1/(2T)\le u_-`$、$`u_--u_+\le3/T`$ となる。$`e^Y/T\to\infty`$ なので整数に戻しても $`n_+<n_-`$、$`n_-/n_+=1+O(1/T)`$ である。任意の $`0<\epsilon<1`$ に対して (4) の $`\delta>0`$ を十分小さく選べば、$`\log\log n_+\ll_\delta T^{1+\delta}\log^2(2T)`$ から
```math
 \frac{n_-}{n_+}=1+O_\epsilon\!\big((\log\log n_+)^{-1+\epsilon}\big).
```
同時に $`\delta`$ を小さくして、同じ対で三者すべての正負の振幅を $`(1-\epsilon)\sqrt{n_\pm}\log_3 n_\pm`$ 以上にできる。
