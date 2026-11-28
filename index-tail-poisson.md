# ポアソン核で評価する格子指数の分散和

$`\rho_\gamma=1/2+i\gamma`$ を $`L_\tau`$ の臨界線上の相異なる零点、$`m_\gamma`$ をその重複度とする。正の高さで
```math
 V_{\ge T}=2\sum_{\gamma\ge T}m_\gamma^2
                      \frac{|\zeta(\rho_\gamma)|^2}{1/4+\gamma^2}
```
とおく。零点表を使わず、無条件に
```math
 V_{\ge10000}<1.085045,\qquad V_{\ge80000}<0.225689 .
```
高さ 1 万までの表だけを加えると全級数は $`V<1.893077`$、8 万までの表を加えると $`V<1.039142`$ である。零点包含条件の下で $`V`$ は $`W_n=(D_n-cn)/\sqrt n`$ の対数分散、平均は $`d=-\zeta(1/2)`$ である。Cantelli の片側不等式から $`\{n:W_n>0\}`$ の下対数密度は $`d^2/(d^2+V)`$ 以上で、1 万までで過半数、8 万までで 67% を超える。[有限部分の計算](index-partial-variance.md)・[平均と分散の証明](index-variance.md)・[尾部計算](index_tail_poisson.py)

## 正の零点和と局所平均

$`a=13/20,\ \sigma=1/2+a,\ P_a(v)=a/(a^2+v^2),\ \kappa=1/(2\arctan 2)`$ とする。完成 $`L`$ 関数 $`\Lambda(s)=(\sqrt{23}/(2\pi))^s\Gamma(s)L_\tau(s)`$ の Hadamard 積により
```math
 \sum_{\gamma}m_\gamma P_a(t-\gamma)
 \le \Re\frac{\Lambda'}{\Lambda}(\sigma+it)
 =\log(\sqrt{23}/(2\pi))+\Re\psi(\sigma+it)+\Re(L_\tau'/L_\tau)(\sigma+it).
```
左辺は負の高さも含む。右辺は全零点 $`\beta+i\gamma`$ に対し $`P_{\sigma-\beta}(t-\gamma)`$ を足したもので、各項は正である。Hadamard 積に生じる実定数は $`\Lambda'(1/2)=0,\ \Lambda(1/2)>0`$ と、関数等式による $`\beta+i\gamma,\ 1-\beta+i\gamma`$ の対称性から 0 となる。各項の実部は絶対収束する。[完備関数と零点和](index-equivalence.md)

$`|t|\ge9998`$ では $`\Re\psi(\sigma+it)\le\log(|t|+2)`$。実際、$`\psi`$ の Euler 和公式の $`\log z-1/(2z)`$ に対する余項は $`\frac12\int_0^\infty|u+z|^{-2}du\le\pi/(4|t|)`$ で、$`1<\sigma<2`$ を使えば従う。オイラー係数の絶対値和を $`-2\zeta'/\zeta(\sigma)`$ で抑え、$`p\le10000`$ で余分な重みを差し引く。$`x=p^{-\sigma}`$ とおくと、差し引く量を $`\log p`$ で割った値は

| 素数または $`\eta(z)\eta(23z)`$ の $`p`$ 番目の係数 | 差し引く重み |
|---|---|
| $`p=23`$ | $`x/(1-x)`$ |
| $`a_p=-1`$（3 サイクル） | $`(x+x^2)/(1-x^3)`$ |
| $`a_p=0`$（互換） | $`2x/(1-x^2)`$ |
| $`a_p=2`$（恒等置換） | $`0`$ |

これは各冪の $`2-|\operatorname{tr}(g_p^k)|`$ を足した式で、分岐素数では局所固有値は 1 が一つである。係数は Euler の五角数公式から整数で求めた。ガンマ因子の前に付く $`\log(\sqrt{23}/(2\pi))`$ を加えた定数の上界を $`C`$ とすると、計算値は $`6.021413534`$ 未満である。従って区間 $`I=[U,V)`$、$`U\ge10000`$ で $`J=[U-2a,V+2a]`$、$`Z=\log(V+2a+2)+C`$ とおけば、$`t\in J`$ で $`\sum_\gamma m_\gamma P_a(t-\gamma)\le Z`$。特に $`\gamma\in I`$ で $`m_\gamma\le\lfloor a Z\rfloor`$ となる。

任意の可微分な複素関数 $`H`$ に対し
```math
 \sum_{\gamma\in I}m_\gamma |H(\gamma)|^2
 \le Z\int_J\bigl(\kappa|H(t)|^2+a|H(t)H'(t)|\bigr)\,dt . \tag{1}
```
実際、$`|H(\gamma)|^2`$ を $`|H(\gamma+v)|^2`$ とその間の導関数の積分で表し、$`-2a\le v\le 2a`$ の密度 $`\kappa P_a(v)`$ で平均する。この密度の積分は 1 である。$`|HH'|`$ に掛かる重みは $`2\kappa[\arctan 2-\arctan(|v|/a)]`$ であり $`aP_a(v)`$ 以下である。後者は $`0<x\le2`$ において
$`(1+x^{-2})\arctan x\ge\sqrt{1+x^2}/x\ge\sqrt5/2>\arctan 2`$ から従う。最初の不等号には $`\arctan x\ge x/\sqrt{1+x^2}`$ を使った。最後に全零点の正の核で抑えれば (1) となる。

## リーマン・ジーゲル和を固定する区間

$`n=\lfloor\sqrt{t/(2\pi)}\rfloor`$ が一定の区間 $`[2\pi n^2,2\pi(n+1)^2)`$ と $`[T,\infty)`$ の交わりを $`I=[U,V)`$ とする。$`D(t)=\sum_{k\le n} k^{-1/2+it}`$、$`r=1.48U^{-1/4}+0.127U^{-3/4}`$ とすると $`t\in I`$ で $`|\zeta(1/2+it)|\le 2|D(t)|+r`$。拡張区間 $`J`$ では (1) の右辺で同じ固定多項式を評価する。[Hiary–Patel–Yang、補題 2.1](https://arxiv.org/pdf/2207.02366)

$`L=|J|`$、$`w_k=(L+3\pi(k+1))/k,\ E=\sum_{k\le n}w_k,\ c_0=E^{-1}\sum w_k\log k,\ E'=\sum w_k(\log k-c_0)^2`$ とする。$`H(t)=e^{-ic_0t}D(t)`$ について
$`\int_J|H|^2\le E,\ \int_J|H'|^2\le E'`$。
実際、周波数 $`\log k-c_0`$ の局所間隔は $`\log(1+1/k)\ge 1/(k+1)`$ 以上。Montgomery–Vaughan の重み付き Hilbert 不等式を非対角項の両端点に各一度使うと、各端点の損失は $`(3\pi/2)\sum(k+1)|b_k|^2`$ 以下である。ここで $`b_k=k^{-1/2}`$ または $`i(\log k-c_0)k^{-1/2}`$ を使う。[Montgomery–Vaughan, Theorem 2](https://doi.org/10.1112/jlms/s2-8.1.73)

(1) に Cauchy–Schwarz を適用し、さらに $`H=1`$ にも適用する。重み付き二乗ノルムの三角不等式と $`\gamma\ge U`$ により、この区間の分散寄与の上界は
```math
 \frac{2\lfloor aZ\rfloor Z}{U^2}
 \left(2\sqrt{\kappa E+a\sqrt{EE'}}+r\sqrt{\kappa L}\right)^2 \tag{2}
```
となる。1万または8万で始まる最初の部分区間でもその実際の長さを使う。

## 無限遠を含む検算

$`1\le n<65536`$ の該当する区間について (2) を 120 ビットの Arb 包含演算で足した。各 $`E'`$ は三つの累積和 $`\sum w_k(\log k)^j\ (j=0,1,2)`$ から求める。$`n\ge65536`$ では $`a<1,\ C<8`$、$`\ell=\log n`$ を使うと $`Z\le4\ell,\ L\le13n,\ E\le46n\ell,\ E'\le E\ell^2/4`$ となる。最後の式は重み付き分散を区間 $`[0,\ell]`$ の中点を使って抑えたもの。$`r<1,\ \kappa+a\ell/2\le\ell,\ L\le E`$ なので (2) は $`400\,\ell^4/n^3`$ 以下となる。この減少関数を $`65535`$ から無限大まで積分した上界は $`0.000850315`$ 未満である。切断位置より上で零点の重複度や単純性を仮定していない。

| $`T`$ | $`n<65536`$ の上界 | 無限尾を加えた上界 |
|---:|---:|---:|
| 10,000 | 1.084194512 | 1.085045 |
| 80,000 | 0.224838455 | 0.225689 |

~~~powershell
uv run --no-project --with python-flint==0.9.0 python -B index_tail_poisson.py
~~~
