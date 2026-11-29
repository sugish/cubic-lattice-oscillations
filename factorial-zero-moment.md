# 階乗格子に現れる混合零点モーメント

判別式 $`-q`$（$`q=23,31`$）の本研究の三次体を $`K`$ とし、原始 Artin $`L`$ 関数
$`L(s)=\zeta_K(s)/\zeta(s)`$ を用いる。$`Q=\sqrt q/(2\pi)`$ とおくと
$`\Lambda_L(s)=Q^s\Gamma(s)L(s)`$ は位数 1 の整関数で、$`s\leftrightarrow 1-s`$ の関数等式をもつ。$`m_\rho`$ を $`L`$ の非自明零点 $`\rho`$ の重複度とする。以下の和では相異なる零点を一度ずつ添字とする。実部について仮定は置かない。

**定理.** $`T\ge 2`$ に対し、ある $`c>0`$ があり
```math
 \begin{aligned}
 M_q(T)&=\sum_{0<\Im\rho\le T}m_\rho\,\zeta(\rho)\\
 &=\frac{T}{\pi}\log\frac{QT}{e}
   +\frac{T}{2\pi}\frac{L'}{L}(1)
   +O_q\!\left(Te^{-c\sqrt{\log(2T)}}\right),\\
 \Im M_q(T)&=O_q(T^{3/4}).
 \end{aligned} \tag{1}
```
特に $`T\log T/\pi`$ に続く $`T`$ の係数は
$`(\log Q-1)/\pi+(L'/L)(1)/(2\pi)`$ で、実数である。
この正規化では正の高さの零点数は
$`N_L^+(T)=(T/\pi)\log(QT/e)+O_q(\log(2T))`$ となる。

## 輪郭の両側

```math
 G(s)=-\frac{L'}{L}(s)=\sum_{d\ge1}\lambda(d)d^{-s},
 \qquad B(n)=\sum_{d\mid n}\lambda(d).
```
オイラー因子から $`|\lambda(d)|\le2\Lambda(d)`$ ゆえ、
$`B(1)=0,\ |B(n)|\le2\log n`$。ここでは分岐素数 $`q`$ の因子
$`(1-q^{-s})^{-1}`$ を含める。研究ノートの $`G_*=-L_*'/L_*`$,
$`L_*=(1-q^{-s})L`$ を使うと $`G(1)=G_*(1)+\log q/(q-1)`$ である。

$`a=9/8`$ とし、零点の高さを避けて $`t_0\in[1,2]`$ を固定する。
以下 $`T`$ は十分大きいとする。単位区間の零点数が重複度込みで $`O_q(\log T)`$ なので、$`U\in[T,T+1]`$ をすべての零点の高さから $`\gg_q1/\log T`$ 離して取れる。
実部 $`1-a,a`$、高さ $`t_0,U`$ の反時計回りの長方形で
$`(2\pi i)^{-1}\int\zeta(s)(L'/L)(s)\,ds`$ をとる。留数は該当する零点の
$`m_\rho\zeta(\rho)`$ で、$`\zeta`$ の極と自明零点はいずれも下辺より下にある。
右辺は $`-\sum_{n\ge2}B(n)n^{-s}`$ を項別積分して
$`\ll\sum_{n\ge2}|B(n)|n^{-a}/\log n=O(1)`$、下辺も $`O_q(1)`$。
上辺では対数微分の局所部分分数展開と $`U`$ の選び方から
$`L'/L\ll_q\log^2 T`$。$`\zeta`$ の関数等式と固定帯での凸性評価は
$`|\zeta(\sigma+iU)|\ll_\varepsilon T^{5/8+\varepsilon}`$
をこの辺全体で与える。従って上辺の積分は $`O_q(T^{3/4})`$。

左辺 $`s=1-a+it`$ では $`\psi=\Gamma'/\Gamma`$ とおくと
```math
 \frac{L'}{L}(s)
   =G(1-s)-2\log Q-\psi(s)-\psi(1-s)
   =G(1-s)-2\log(Qt)+O_q(t^{-1}).
```
$`\zeta(s)=\chi_\zeta(s)\zeta(1-s)`$ を代入し、左辺の積分方向を下向きから上向きに直す。これにより左辺の寄与は
```math
 \frac1{2\pi}\int_{t_0}^U \chi_\zeta(1-a+it)
 \left[2\log(Qt)\zeta(a-it)-(\zeta G)(a-it)\right]dt
 +O_q(U^{5/8}). \tag{2}
```
最後の誤差には $`|\chi_\zeta(1-a+it)|\ll t^{a-1/2}`$ を用いた。

## 停留位相から有限算術和へ

実係数 $`b(n)\ll_\varepsilon n^\varepsilon`$ が絶対収束する級数を定めるとき、ここで使う Gonek の補題は
```math
 \frac1{2\pi}\int_{t_0}^{H}\chi_\zeta(1-a+it)
       \sum_{n\ge1} b(n)n^{-a+it}\,dt
 =\sum_{n\le H/(2\pi)}b(n)+O_{b,\varepsilon}(H^{a-1/2+\varepsilon})
 \quad(H\ge2). \tag{3}
```
これを確認するには、$`w=a+it`$ における
$`\chi_\zeta(1-w)=(2\pi)^{-w}\Gamma(w)(e^{\pi i w/2}+e^{-\pi i w/2})`$
の積分の複素共役を取る。補題で $`m=1`$ とすると負符号の指数による停留位相の係数は $`e^{-2\pi i n}=1`$、もう一方の積分は $`O(1)`$ である。固定した積分下端の変更は $`O(1)`$。[Steuding–Suriajaya, 式 (18) の直後に記載された Gonek の補題](https://link.springer.com/article/10.1007/s40315-020-00316-x#Sec3)

式 (3) を $`b(n)=B(n)`$ に適用する。$`b(n)=1`$ の式には $`2\log(Qt)`$ を掛けて部分積分すると、階段関数の跳び $`t=2\pi n`$ で $`2\log(2\pi Qn)`$ が現れ、誤差は $`O_{q,\varepsilon}(U^{5/8+\varepsilon}\log U)`$。
以上を (2) に代入する。$`U`$ と $`T`$ の間の零点寄与は単位区間の零点数と同じ $`\zeta`$ の凸性評価で $`O_q(T^{3/4})`$。有限和の端点を動かす費用は $`O_q(\log(2T))`$ である。$`X=T/(2\pi)`$ と書けば、結果は
```math
 M_q(T)=2\sum_{n\le X}\log(2\pi Qn)
            -\sum_{n\le X}B(n)+O_q(T^{3/4}). \tag{4}
```
二つの算術和は実数なので、(4) からすでに (1) の虚部評価が従う。
任意の $`\varepsilon>0`$ に対し $`a=1+\min(1/8,\varepsilon/4)`$ を固定すれば、上辺での $`\zeta`$ の評価と (3) の誤差はいずれも
$`O_{q,\varepsilon}(T^{a-1/2+\varepsilon/4})`$。対数因子を吸収すると (4) の誤差および $`\Im M_q(T)`$ は $`O_{q,\varepsilon}(T^{1/2+\varepsilon})`$ となる。

## 算術和と一次項

固定体の素イデアル定理と $`\zeta_K=\zeta L`$ より、ある $`d>0`$ に対し
```math
 \Psi_L(y):=\sum_{n\le y}\lambda(n)=\psi_K(y)-\psi_{\mathbb Q}(y)
 \ll_q y e^{-d\sqrt{\log(2y)}}.
```
固定体の例外実零点に由来する項があっても、この誤差に吸収できる。
また $`\sum_{n\le y}|\lambda(n)|\ll y`$。Abel の部分和公式により
$`\sum_{n\ge1}\lambda(n)/n=G(1)`$ が収束し、その $`Y`$ 以後の尾は
$`\ll_q(1+\sqrt{\log(2Y)})e^{-d\sqrt{\log(2Y)}}`$。
ここで $`G(1)`$ との一致は $`\sigma\downarrow1`$ の Abel 極限から従う。

$`Y=\sqrt X`$ として $`\sum_{n\le X}B(n)=\sum_{dk\le X}\lambda(d)`$ を分ける。
$`d\le Y`$ は $`X\sum_{d\le Y}\lambda(d)/d+O(Y)`$。
$`d>Y`$ の寄与は
```math
 \sum_{k\le X/Y}\bigl(\Psi_L(X/k)-\Psi_L(Y)\bigr)
 \ll_q X\log(2X)e^{-d\sqrt{\log(2Y)}}.
```
従って $`\sum_{n\le X}B(n)=G(1)X+O_q(Xe^{-c\sqrt{\log(2X)}})`$
となる。一方、Stirling の公式より
$`2\sum_{n\le X}\log(2\pi Qn)=2X(\log(2\pi QX)-1)+O_q(\log(2X))`$。
(4) への代入で (1) を得る。

## 先行研究と階乗格子での読み方

Junxian Li の §6、特に Theorem 6.1 は、あるクラスの $`L`$ 関数の零点上で Dirichlet $`L`$ 関数を評価する一次モーメントを扱っている。同節の輪郭計算は本稿の先例である。本稿では原始の標準表現と導手 1 の $`\zeta`$ の組について (2)–(4) を直接導いた。[Li, *Large values of Dirichlet L-functions at zeros of a class of L-functions*, §6](https://www.math.ucdavis.edu/~junxian/paper/LargeAutoL.pdf)

階乗格子の明示式では係数に $`\zeta(\rho)`$ が現れる。右半帯のすべての $`L`$ 零点を $`\zeta`$ が共有する場合、両関数の関数等式と共役対称性から左半帯の非自明零点でも同じ共有が成り立つ。この場合は (1) の和を臨界線上の $`L`$ 零点に限っても値が変わらない。

## 判別式 −23 の有限区間での照合

高さ 80,000 までの既存の認証済み零点表を入力とし、高さ 2,000 までを改めて Arb で加算した。原始の $`G(1)=-1.0170647256562692472\ldots`$ を使い、比較値を $`N_L^+(T)-TG(1)/(2\pi)`$ とする。表は表示桁を丸めた近似である。高さ 2,000 で実部と虚部の和の区間半径はいずれも $`0.0015`$ 未満である。[有限区間検算](factorial_zero_moment.py)・[入力表の認証](index-partial-variance.md)

| 高さ $`T`$ | 零点数 | $`\Re M_q(T)`$ | $`\Im M_q(T)`$ | 実部と比較値の差 |
|---:|---:|---:|---:|---:|
| 400 | 602 | 658.472 | 1.175 | −8.277 |
| 1,000 | 1,794 | 1,962.319 | 0.299 | 6.448 |
| 2,000 | 4,030 | 4,340.229 | −3.442 | −13.513 |

~~~powershell
uv run --no-project --with python-flint==0.9.0 python -B factorial_zero_moment.py
~~~
