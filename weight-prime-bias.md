# 最小公倍数格子と素数だけの格子の符号

$`P_\tau(n)=\sum_{p^k\le n,\,p\ne23}\tau(g_p)\log p`$、
$`\theta_\tau(n)=\sum_{p\le n,\,p\ne23}\tau(g_p)\log p`$ とする。
それぞれ最小公倍数と素数積を法とする格子の中心化した対数指数である。[格子の定義と有限反転](index-inversion.md)。

**$`L_\tau`$ の GRH の下で、両方が同時に負になる整数の下対数密度は $`0.74626`$ を超え、両方が同時に正になる整数の下対数密度は $`0.0000049237`$ を超える。**
さらに両方が負になり、同時に階乗格子で $`D_n-cn>0`$ となる整数の下対数密度は $`0.4187777`$ を超える。
下対数密度は $`n\le X`$ に重み $`1/n`$ を付けた和を $`\log X`$ で割った下極限である。
仮定はこの重さ1の $`L`$ 関数一つに関するもので、零点の線形独立性は使わない。
両側の振幅については、どちらの和も $`\sqrt n`$ で規格化した上極限が $`+\infty`$、下極限が $`-\infty`$ となることが無条件に従う。[両側振動と任意の閾値](weight-prime-oscillations.md)。

## 平方根項と平均二乗

$`\Psi^*_\tau(x)=\sum_{p^k\le x,\,p\ne23}\tau(g_p^k)\log p`$ とする。無条件に
```math
P_\tau(x)=\Psi^*_\tau(x)-\sqrt x+o(\sqrt x),\qquad
\theta_\tau(x)=\Psi^*_\tau(x)-\sqrt x+o(\sqrt x).
```
最小公倍数格子では平方の補正が $`1-\chi`$ であり、[二格子の恒等式](index-inversion.md)と固定法の素数定理から係数1が出る。
素数だけの和では $`\tau(g^2)`$ を平均する。恒等元・互換・3サイクルでの値は $`2,2,-1`$、その比率は $`1/6,1/2,1/3`$ であり、平均は $`1`$ である。
固定体の Chebotarev の素数定理で平方の寄与が $`\sqrt x+o(\sqrt x)`$ となり、三乗以上は $`O(x^{1/3}\log^2(2x))`$ に収まる。
この平方による移動は一般の Artin 素数競争にも現れる。[Ng, *Limiting distributions and zeros of Artin L-functions*](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf)。

以下では $`L_\tau`$ の GRH を仮定する。どちらの和を $`\sqrt n`$ で割っても、平均は $`-1`$、分散は
```math
V_0=2\sum_{\gamma>0}\frac{m_\gamma^2}{1/4+\gamma^2},
\qquad 0.3394382046<V_0<0.340584 .
```
和は相異なる零点の高さにわたり、$`m_\gamma`$ は $`\rho_\gamma=1/2+i\gamma`$ の重複度である。中心には零点がない。
実際、$`e^{-u/2}\Psi^*_\tau(e^u)`$ のラプラス変換は $`G_\tau(1/2+z)/(1/2+z)`$ であり、虚軸上の留数は $`a_\gamma=-m_\gamma/\rho_\gamma`$。
$`s=1/2+h+it`$, $`0<h\le1/4`$, $`U\ge10`$ とし、[対数微分の局所評価](index-equivalence.md)を使うと
$`h\int_{U\le|t|\le2U}|G_\tau(s)/s|^2dt\ll\log^2(2U)/U`$ である。
各近接零点の項 $`1/(s-\rho)`$ の二乗積分は $`O(1/h)`$、各単位区間の零点数は $`O(\log U)`$ であり、局所展開の剰余 $`O(\log U)`$ もこの評価に入る。
右辺は倍々の区間で可算和を取れる。GRH 下の $`\Psi_\tau^*(x)=O(\sqrt{x}\log^2(2x))`$ と併せて
[Plancherel と正測度を使う平均二乗の証明](index-variance.md)を同じ手順で適用できる。
任意の有限部分和 $`H_Y(u)=-1+2\Re\sum_{0<\gamma<Y}a_\gamma e^{i\gamma u}`$ を引くと残る対数平均二乗は、ちょうど高さ $`Y`$ 以上の級数である。
従って有限三角多項式による平均二乗近似が成り立つ。

## 重複零点を含む尾部

完備関数 $`\Lambda(s)=(\sqrt{23}/(2\pi))^s\Gamma(s)L_\tau(s)`$ の対数微分の実部は零点のポアソン核の和である。
GRH 下で $`s=1`$ と置くと
```math
V_1=2\sum_{\gamma>0}\frac{m_\gamma}{1/4+\gamma^2}
=2\frac{\Lambda'}{\Lambda}(1)=0.3394382046199314968\ \pm 5.30\times10^{-20}.
```
ここで $`L_\tau'/L_\tau(1)=-G_\tau(1)-\log(23)/22`$ として除外していた23の局所項を戻す。
$`V_0\ge V_1`$。高さ $`T=80000`$ 未満の零点は255,148個で全て単純であり、同範囲の両級数の寄与は $`A=0.339342555\pm4.22\times10^{-10}`$。[有限表の偏角原理による検証](index-partial-variance.md)・[実点での対数微分](index_constant.py)。

$`a=13/20`$, $`C=6.021414`$, $`\kappa=1/(2\arctan2)`$ とする。[ポアソン核の局所評価](index-tail-poisson.md)より、$`t\ge T`$ の零点では $`m_t\le a(\log(t+2)+C)`$。
$`I=[U,2U)`$ の零点個数を重複度込みで数えると、同じ評価の式 (1) を定数関数に適用して
$`N(I)\le\kappa(U+4a)(\log(2U+4)+C)`$ となる。
$`B(U)=2\sum_{\gamma\ge U}m_\gamma/(1/4+\gamma^2)`$ とおき、区間 $`[2^jU,2^{j+1}U)`$ を足すと
```math
B(U)\le\frac{4\kappa(1+4a/U)}U\bigl(\log(2U+4)+C+\log2\bigr).
```
$`u=250000`$, $`r=9/2`$ と取ると $`a(\log(u+2)+C)<12`$, $`a\log r<1`$。
従って各 $`\gamma\ge T`$ で $`m_\gamma\le11+\sum_{j\ge0}\mathbf1_{\gamma\ge ur^j}`$。
これを重複度の一方に代入すると
```math
0\le V_0-A\le11(V_1-A)+\sum_{j\ge0}B(ur^j)<0.001241 .
```
最後の和では $`\log(2ur^j+4)\le\log(2u+4)+j\log r`$ として二つの幾何級数を評価した。
$`A`$ を戻した区間計算で上記の $`V_0<0.340584`$ を得る。

## 正の集合と負の集合

$`Z_n`$ を $`P_\tau(n)/\sqrt n`$, $`\theta_\tau(n)/\sqrt n`$ のいずれか、またはこの二つの最大値・最小値とする。
二つの差は $`o(1)`$ なので、全て同じ平均二乗近似・平均・分散を持つ。正部分・負部分の対数平均も存在する。
[8零点の16次多項式](index-frequency.md)の $`Q`$ と分離証明を用いる。そこでの独立一様角の平均を $`Y_0=\tfrac18\sum_j\cos\phi_j`$ と書く。
$`0\le Q\le1`$、$`S_0=\sum_{j=1}^8 1/|\rho_j|`$ とし、選んだ8零点の余弦の位相を $`\arg a_j+\pi`$ とすれば
```math
\operatorname{mean}(Z_n)_+\ \ge -\mathbb E Q(Y_0)-2S_0\mathbb E[Y_0Q(Y_0)]>m=0.00021215 .
```
これは $`Z_+\ge ZQ`$ から従う。留数の符号反転が第二項の負号を与える。
従って負部分の平均は $`1+m`$ より大きい。$`\operatorname{mean}Z_n^2=1+V_0`$ なので、Cauchy–Schwarz により負側の下対数密度は $`(1+m)^2/(1+0.340584)>0.74626`$ となる。

正側では $`Y=10000`$ とする。$`H_Y(u)\le K=24.081`$、既知の分散 $`2\sum_{\gamma<Y}|a_\gamma|^2>v=0.3388054`$ は同じ零点表で確認できる。
正側の下対数密度 $`p`$ に対し、$`Z_n>0`$ の上で $`Z_n\le K+|Z_n-H_Y(\log n)|`$ を使うと
$`m\le Kp+\sqrt{(0.340584-v)p}`$。これを解くと $`p>0.0000049237`$ である。
最大値を負側に、最小値を正側に用いると同時符号についての主張が従う。
階乗格子の [正側の下対数密度](index-frequency.md) は同じ GRH 下で $`0.6725177`$ より大きいので、二事象の共通部分の下対数密度は $`0.74626+0.6725177-1=0.4187777`$ を超える。

[区間計算](weight_prime_bias.py)は次で再現できる。

~~~powershell
uv run --no-project --with python-flint==0.9.0 --with numpy python -B weight_prime_bias.py
~~~
