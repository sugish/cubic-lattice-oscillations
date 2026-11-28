# 高さ 80,000 を超える分散和の上界

重さ 1 の $`L_\tau`$ の臨界線上の相異なる正の零点を $`\rho_\gamma=1/2+i\gamma`$、重複度を $`m_\gamma`$ とする。すると無条件に
```math
 2\sum_{\gamma\ge80000}
   \frac{m_\gamma^2|\zeta(1/2+i\gamma)|^2}{1/4+\gamma^2}
       <0.596432 .
```
高い零点を個別に求める代わりに、幅 1 に収まる零点の重複度と、Riemann–Siegel 公式の有限和の平均二乗を使う。[数値検算](index-tail-sampling.py)・[条件付き分散との関係](index-variance.md)

## 幅 1 における重複度

$`U\ge80000,\ q=17/16,\ \mathcal G=\{\gamma:U\le\gamma<qU\}`$ とおき、$`K=\log(qU+3)+4`$ とする。完備 $`L_\tau`$ の Hadamard 積から、実部 $`3/2`$ で
```math
 \sum_{\rho}\Re\frac1{3/2+it-\rho}
    =\log\frac{\sqrt{23}}{2\pi}
      +\Re\psi(3/2+it)+\Re\frac{L_\tau'}{L_\tau}(3/2+it)
```
を得る。左辺は完備関数の全零点を重複度付きで数える。対数微分の実部の定数は、中心 $`1/2`$ で関数等式と実係数対称性を用いると消える。そこでは完備関数の導関数が 0 で、零点の実部の和は $`\rho\leftrightarrow1-\bar\rho`$ ごとに 0 になる。Binet の公式から $`z=3/2+it`$ に対して $`\Re\psi(z)\le\log|z|+1/(12(3/2)^2)`$。これは積分の分母 $`|(z+iv)(z-iv)|\ge(3/2)^2`$ による。オイラー積の対数微分は絶対値で $`-2\zeta'(3/2)/\zeta(3/2)<3.1`$。従って $`U-1/2\le t\le qU+1/2`$ では右辺は $`K`$ 以下である。[Hadamard 展開と零点の位置](index-equivalence.md)・[Binet の公式](https://dlmf.nist.gov/5.9.E15)

左辺の各項の実部は正である。$`t=\gamma`$ を選べば $`m_\gamma\le K`$。また $`|t-\gamma|\le1/2`$ では臨界線上の各零点の寄与が $`1/(1+(t-\gamma)^2)\ge4/5`$ なので、実数 $`t`$ の全域で
```math
 \sum_{\substack{\gamma\in\mathcal G\\|t-\gamma|\le1/2}}m_\gamma^2
       \le M,\qquad M=\tfrac54 K^2 .
 \tag{1}
```
区間 $`[U-1/2,qU+1/2]`$ の外ではこの和は空である。数値を詰める際は、先ほどの三つの定数をまとめて
$`\log(\sqrt{23}/(2\pi))-2\zeta'(3/2)/\zeta(3/2)+1/27<2.8`$
と確認し、$`K=\log(qU+3)+2.8`$ を使う。

五つの素数の一次係数を用いると (1) をさらに小さくできる。$`\sigma=27/20,\ \alpha=\sigma-1/2=17/20`$ とする。$`f=\eta(z)\eta(23z)=\sum a_n e^{2\pi i nz}`$ の展開から $`p=2,3,5,7,11`$ で $`a_p=-1,-1,0,0,0`$。対数微分の $`p`$ での係数は $`a_p\log p`$ なので、これらの項について上限 $`2\log p`$ を下げられる。他の素数冪では従来どおり $`2\Lambda(n)`$ を使い、$`C`$ の上界を
```math
 C=\log\frac{\sqrt{23}}{2\pi}+\frac1{12\sigma^2}
     -2\frac{\zeta'(\sigma)}{\zeta(\sigma)}
     -\sum_{p\in\{2,3,5,7,11\}}\frac{(2-|a_p|)\log p}{p^\sigma}<3.1
```
と区間演算で確認する。$`\sigma+it`$ での各臨界線零点の Poisson 核は $`\alpha/(\alpha^2+(t-\gamma)^2)`$。$`K_1=\log(qU+3)+3.1`$ と置くと $`m_\gamma\le\alpha K_1`$ であり、長さ 1 の窓の重複度の和は $`(\alpha^2+1/4)K_1/\alpha`$ 以下。よって (1) の $`M`$ を $`(\alpha^2+1/4)K_1^2`$ に置き換えられる。実部 $`\sigma>1`$ なので、臨界線外のすべての零点の寄与も正である。[係数の計算](cm/check_cm.py)

## 連続の平均二乗を零点での和に移す

$`x=\sqrt{U/(2\pi)},\ L=\log x,\ N=\lfloor x\rfloor`$ とする。Riemann–Siegel 公式の明示余項により、$`t\ge80000`$ では $`|\zeta(1/2+it)|`$ は $`2|\sum_{n\le\sqrt{t/(2\pi)}}n^{-1/2-it}|+1.5\,t^{-1/4}`$ 以下である。$`U\le t\le qU`$ で和を $`N`$ 項に固定すると、余分な項数は $`(\sqrt q-1)x+1`$ 以下で、各絶対値は $`1/\sqrt x`$ 以下。従って
```math
 P(t)=e^{itL/2}\sum_{n\le N}n^{-1/2-it},\qquad
 |\zeta(1/2+it)|\le 2|P(t)|+r,\qquad
 r=\frac{2((\sqrt q-1)x+1)}{\sqrt x}+1.5 U^{-1/4}.
```
明示余項 $`1.48t^{-1/4}+0.127t^{-3/4}`$ は、この高さでは $`1.5t^{-1/4}`$ 以下である。[Hiary–Patel–Yang, Lemma 2.1](https://arxiv.org/pdf/2207.02366)

幅 1 の $`I_\gamma=[\gamma-1/2,\gamma+1/2]`$ で $`|P|^2`$ の微分を積分すると
```math
 |P(\gamma)|^2\le\int_{I_\gamma}|P|^2+\int_{I_\gamma}|PP'|.
```
実際、中央点の値と区間平均の差は、$`(|P|^2)'`$ に絶対値が $`1/2`$ 以下の三角形の各片を掛けた積分である。(1) と Cauchy–Schwarz により、$`\sum_{\gamma\in\mathcal G}m_\gamma^2 |P(\gamma)|^2`$ は
$`M(\int |P|^2+\sqrt{\int |P|^2\int |P'|^2})`$ 以下である。積分区間は $`[U-1/2,qU+1/2]`$ で、その長さを $`b=(q-1)U+1`$ とする。また $`\sum_{\mathcal G}m_\gamma^2\le Mb`$。

長さ $`b`$ の区間で係数 $`c_n`$ の多項式 $`\sum_{n\le N}c_n n^{-it}`$ の二乗積分は $`B\sum |c_n|^2,\ B=b+4x(1+L)`$ 以下である。対角項は $`b\sum|c_n|^2`$。非対角項は $`\log(n/m)\ge(n-m)/n`$ と $`2|c_mc_n|\le|c_m|^2+|c_n|^2`$ から $`4N(1+\log N)\sum|c_n|^2`$ 以下となる。共通の位相 $`e^{itL/2}`$ は二乗に影響しない。$`P,P'`$ の係数の二乗和に対し
```math
 S=1+L,\qquad D=L^3/12+L^2/4+4e^{-2-L/2}
```
がそれぞれ上界になる。二番目は $`f(v)=(\log v-L/2)^2/v`$ について $`\sum_{n\le N}f(n)\le f(1)+\int_1^x f(v)dv+\int_1^x(f'(v))_+dv`$ とすればよい。積分は $`L^3/12`$、正の変動は $`4e^{-2-L/2}`$ 以下である。

Montgomery–Vaughan の Hilbert 不等式を使うと $`B=b+2\pi x`$ に改善できる。実際、$`\log n`$ の最小間隔は $`1/N\ge1/x`$ 以上であり、非対角積分は区間の両端に対応する二つの Hilbert 形式の差である。各形式の絶対値は $`\pi x\sum|c_n|^2`$ 以下。これは符号のある二つの和にそれぞれ適用する一様間隔版である。[Montgomery–Vaughan, Theorem 2 (1.6), Corollary 2 (1.8)](https://personal.science.psu.edu/rcv4/personal/Publications/s2-8-1-73.pdf)

以上と重み $`m_\gamma^2`$ の二乗和の三角不等式から、この帯域の倍分散は
```math
 H(U)=\frac{2M}{U^2}
       \left(2\sqrt{B(S+\sqrt{SD})}+r\sqrt b\right)^2
```
以下となる。

## 無限和の打切り

$`U_j=80000q^j`$ とし、$`j=0,\ldots,1999`$ の $`H(U_j)`$ を Arb で加算する。$`j\ge2000`$ では $`v=\log U_j>100`$ である。この範囲で $`M\le2v^2,\ b\le U_j,\ B\le2U_j,\ S\le v,\ D\le v^3,\ r\le U_j^{1/4}`$ が成り立つ。$`v^2\le U_j^{1/4}`$ と合わせると $`H(U_j)\le200U_j^{-1/4}`$。よって残りは $`200U_{2000}^{-1/4}/(1-q^{-1/4})<10^{-9}`$ である。有限和にこの余裕を加えると、五つの一次係数と Hilbert 不等式から $`0.596431885448556827`$ 未満を得る。実部 $`3/2`$ の式でも、Hilbert 不等式と定数 $`2.8`$ なら $`0.737541042406571877`$ 未満、初等的な非対角評価と定数 $`4`$ なら $`1.029664266876758300`$ 未満となる。

~~~powershell
uv run --no-project --with python-flint==0.9.0 python -B index-tail-sampling.py
~~~
