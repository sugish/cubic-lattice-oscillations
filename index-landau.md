# 数体階乗と格子指数の平方根規模の振動

三次体 $`K=\mathbf Q(\alpha)`$, $`\alpha^3-\alpha-1=0`$ を考える。$`F_N`$ を 23 上を除く数体階乗の対数ノルム、$`M_N=N!/23^{v_{23}(N!)}`$、$`D_N=\log I_N-\log M_N`$ とする。重さ 1 の形式 $`f(z)=\eta(z)\eta(23z)`$ の $`L`$ 関数を $`L_\tau`$ と書き、
```math
 G(s)=-\frac{(L_\tau^*)'(s)}{L_\tau^*(s)},\qquad L_\tau^*(s)=(1-23^{-s})L_\tau(s),
 \qquad g=G(1),\qquad B_N=F_N-\log M_N-gN
```
と置く。格子指数の線形係数は $`c=g-\delta`$。$`d=-\zeta(1/2)=1.4603545088\ldots`$ に対し、既知の高剰余次数の補正は
```math
     D_N-cN=B_N+d\sqrt N+o(\sqrt N)
     \tag{1}
```
である。[記号と補正の証明](INDEX.md)

有限帯域の Ingham の定理と高さ 400 までの零点検証を組み合わせると、格子指数の線形項を引いた量自体が無条件で両側に振動する。
```math
 \boxed{\displaystyle
 \liminf_{N\to\infty}\frac{D_N-cN}{\sqrt N}< -1.823,\qquad
 \limsup_{N\to\infty}\frac{D_N-cN}{\sqrt N}>4.546 .}
 \tag{A}
```
従って $`D_N<cN-1.823\sqrt N`$ と $`D_N>cN+4.546\sqrt N`$ を満たす整数が、それぞれ無限に存在する。[有限和の再計算](index_ingham.py)

## 零点一つから得られる定量評価

$`\rho=\beta+i\gamma`$, $`\beta\ge1/2,\ \gamma\ne0`$ が $`L_\tau`$ の重複度 $`m`$ の零点で、$`\zeta(\rho)\ne0`$ とする。$`r_\rho=m|\zeta(\rho)/\rho|`$ と書けば
```math
 \limsup_{N\to\infty}\frac{B_N}{N^\beta}\ \ge r_\rho,\qquad
 \liminf_{N\to\infty}\frac{B_N}{N^\beta}\ \le -r_\rho.       \tag{2}
```
臨界線上には $`5.115683328815117598<\gamma<5.115683328815117599`$ に少なくとも一つの零点があり、この区間全体で $`|\zeta(1/2+it)/(1/2+it)|>0.14709869734732879`$。従って (2) は無条件に正の振幅を与える。用いるのは $`m\ge1`$ だけである。[零点と留数の区間検算](index_zero.py)

$`\beta=1/2`$ では (1) から
```math
 \limsup_{N\to\infty}\frac{D_N-cN}{\sqrt N}\ge d+r_\rho,\qquad
 \liminf_{N\to\infty}\frac{D_N-cN}{\sqrt N}\le d-r_\rho.    \tag{3}
```
従って $`D_N-cN-d\sqrt N`$ は正負両方に平方根規模で振動し、任意の実定数 $`a`$ について $`D_N=cN+a\sqrt N+o(\sqrt N)`$ は成立しない。上記の一零点に対する数値下界を (3) に代入すると、上極限は $`1.60745`$ 以上、下極限は $`1.31326`$ 以下となる。下極限が負になるには、(3) だけを使うなら $`r_\rho>d`$ が必要である。

## メリン変換の実軸と非実極

実変数 $`x\ge1`$ に $`b(x)=F_{\lfloor x\rfloor}-\log M_{\lfloor x\rfloor}-gx`$ を取る。数体階乗に現れる $`\lfloor x/q^k\rfloor`$ のメリン変換は $`\zeta(s)q^{-ks}/s`$ である。従って $`\zeta_K^*=\zeta^*L_\tau^*`$ と $`\Re s>1`$ の絶対収束により
```math
 \mathcal B(s)=\int_1^\infty b(x)x^{-s-1}\,dx
       =\frac{\zeta(s)}{s}\,G(s)-\frac{g}{s-1}.               \tag{4}
```
外側の $`\zeta(s)`$ は、床関数が全ての正整数倍を数えることから来る。$`s=1`$ では二つの留数が一致し、特異点が除去される。

$`u=2\pi/\sqrt{23}`$ とすると、エータ積の変換公式と Mellin 積分より
```math
  \Gamma(s)u^{-s}L_\tau(s)
  =\int_1^\infty f(it/\sqrt{23})\big(t^{s-1}+t^{-s}\big)\,dt .
```
右辺は整関数で、実 $`s>0`$ では被積分関数がすべて正である。$`1-23^{-s}>0`$ も成り立つので (4) は正の実軸上の各点で正則である。一方、$`\rho`$ での (4) の留数は $`-m\zeta(\rho)/\rho`$。対数微分の極は $`m`$ によらず単純なので、$`\zeta(\rho)=0`$ の場合は相殺される。[形式の同定](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/23/1/b/a/)

## 非負の尾部での積分比較

$`\limsup_{x\to\infty}b(x)/x^\beta<r_\rho`$ と仮定する。その上極限と $`r_\rho`$ の間に $`C>0`$ を選ぶと、ある $`X\ge1`$ から先で $`h(x)=Cx^\beta-b(x)\ge0`$ である。その尾部のメリン変換は初め $`\Re s>1`$ で収束し、
```math
     H(s)=\int_X^\infty h(x)x^{-s-1}\,dx
        =\frac{C}{s-\beta}-\mathcal B(s)
          -\int_1^X (Cx^\beta-b(x))x^{-s-1}\,dx .             \tag{5}
```
右辺の有限区間積分は整関数である。非負関数のメリン積分は、有限な収束座標の実点に特異点を持つ（Landau）。(5) が実数 $`s>\beta`$ で正則なので、積分は $`\Re s>\beta`$ の全域で絶対収束する。この推論は未知の非実零点の位置にも使え、$`\rho`$ が最も右の極であるとの仮定を要しない。[Kaczorowski–Pintz, §1](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1986.Kaczorowski_1.pdf)

$`\sigma>\beta`$ では $`h\ge0`$ から $`|H(\sigma+i\gamma)|\le H(\sigma)`$。$`\sigma-\beta`$ を掛けて $`\sigma\downarrow\beta`$ とすると、(5) の非実点と実点での留数から $`r_\rho\le C`$ となり矛盾する。$`-b`$ に同じ議論を適用すれば下側も従う。$`N=\lfloor x\rfloor`$ とすると $`b(x)=B_N+O(1)`$。$`F_N\le3\log(N!)`$ と $`0\le\log M_N\le\log(N!)`$ により $`|B_N|\ll N\log(2N)`$ だから、$`N\le x<N+1`$ で $`b(x)/x^\beta-B_N/N^\beta=O(N^{-\beta}\log(2N))`$。これで整数列の (2) を得る。

もし $`\beta>1/2`$ に共有されない零点があれば、(1) の平方根項は $`o(N^\beta)`$ なので $`D_N-cN`$ 自体が正負両方に $`N^\beta`$ 規模で振動する。従って $`D_N-cN=O_\varepsilon(N^{1/2+\varepsilon})`$ が全 $`\varepsilon>0`$ で示せれば、そのような零点は排除される。臨界線上の (2) は、この上界と両立する。

## 高さ 400 の有限和で (A) を示す

$`A(u)=e^{-u/2}b(e^u)`$ を $`u\ge0`$ で定めると、その Laplace 変換は $`\mathcal B(1/2+s)`$。$`T=400`$ とし、$`0<\gamma<T`$ にある $`L_\tau`$ の零点を $`\rho_\gamma=1/2+i\gamma`$ とする。後述の検算でこの高さの全 602 零点は単純である。各留数を $`a_\gamma=-\zeta(\rho_\gamma)/\rho_\gamma`$ とし、
```math
 P_T(y)=2\Re\sum_{0<\gamma<T}
       (1-\gamma/T)\,a_\gamma\,e^{\,i\gamma y}
```
とおく。共役な負の高さの項との合算が係数 2 を与える。共有零点があれば $`a_\gamma=0`$。原点の項は (4) の $`s=1/2`$ での正則性により 0 である。高さ $`T`$ は零点と一致せず、端での三角重みも 0 となる。

Ingham の定理 1 は、$`\Re s\ge0,\ |\Im s|\le T`$ において変換からこれらの単純極の主要部を引いたものが正則なら、
```math
  \liminf_{u\to\infty} A(u)\ \le\ P_T(y)\
           \le\ \limsup_{u\to\infty}A(u) \qquad(y\in\mathbf R)
```
を与える。定理が直接比較するのは $`P_T(u)`$ の上下極限である。有限個の周波数への Dirichlet の同時近似により $`t_j\to\infty,\ e^{i\gamma t_j}\to1`$ を全 $`\gamma`$ で同時に取れるので、$`P_T(y+t_j)\to P_T(y)`$ となる。周波数間の線形独立性は使わない。定理の片側の証明では、下極限が有限なら定数を加えて十分先で非負にし、Landau の定理と非負の Fejér 核で下から比較する。下極限が $`-\infty`$ ならその不等式は直ちに成り立つ。上側は $`-A`$ への同じ適用でよい。必要な有限の高さ範囲の正則性は零点総数の検証と (4) から従い、範囲外の零点には条件を課さない。[Ingham, *On Two Conjectures in the Theory of Numbers*, Theorem 1, pp. 314–316](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1942.Ingham.pdf)

零点は回転したテータ積分から新たに計算した。数字 602 は、臨界線上の相異なる 602 区間それぞれの両端の異符号と、偏角原理で得た重複度込みの全零点数 602 の一致による。二次形式の差から得た係数は、使用範囲の全項でエータ積の係数に照合した。区間の計算半径を $`4.1\cdot10^{-9}`$ に拡げて $`\zeta`$、三角重み、位相のすべてに誤差を通すと次の厳密な不等式が成立する。正負両方の計算で $`\exp(+i\gamma y)`$ を使う。[零点検証器](data/zeros23/generator/race-three-high/height.py)・[回転、補間、偏角の誤差評価](data/zeros23/analytic-bounds.ja.md)

| 固定した $`y`$ | $`P_{400}(y)`$ | $`d+P_{400}(y)`$ |
|---:|---:|---:|
| 2699.8302 | $`<-3.2838`$ | $`<-1.823`$ |
| 2302.4416 | $`>3.0856`$ | $`>4.546`$ |

整数と実数の上下極限の一致は (5) の後に示した。これと (1) で (A) が従う。再計算には Python、python-flint 0.9.0、NumPy を使い、過去の零点一覧を入力としない。

~~~powershell
uv run --no-project --with python-flint==0.9.0 --with numpy python -B index_ingham.py
~~~

## 23 を含む数体の階乗

全素イデアルを含む階乗の対数ノルムを $`\widetilde F_N`$ とする。23 での分解は剰余次数 1 の二本（分岐指数 1 と 2）で、$`\widetilde F_N=F_N+2v_{23}(N!)\log23`$。$`s_{23}(N)`$ を 23 進表示の各桁の和とすると Legendre の式により
```math
\widetilde F_N-\log(N!)-\left(g+\frac{\log23}{22}\right)N
  =B_N-\frac{\log23}{22}s_{23}(N)=B_N+O(\log(2N)).
```
従って完全な数体階乗にも同じ (2) が成り立つ。Stirling の式を使えば、ここでの中心項を $`N\log N+(g+\log23/22-1)N`$ としても (2) の両定数は同じである。
