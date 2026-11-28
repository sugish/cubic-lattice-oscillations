# 判別式 −23 の素数競争と Ng の数表

Nathan Ng の博士論文（UBC, 2000）は、判別式 −23 と −31 の両方で、今回の標準指標に対応する競争の対数密度を計算している。第5章 §5.3.1、印刷頁80–82で、恒等元・互換・3サイクルの共役類を順に $`C_1,C_2,C_3`$ とし、非分岐素数の個数 $`\pi_{C_i}(x)`$ を $`\pi_1=6\pi_{C_1},\ \pi_2=2\pi_{C_2},\ \pi_3=3\pi_{C_3}`$ と正規化している。標準指標の値は $`(2,0,-1)`$ なので、$`\pi_\tau(x)=\sum_{p\le x}\tau(g_p)`$ と書けば、$`\pi_1-\pi_3=3\pi_\tau`$。したがって Ng の $`P_{\ell;3,1}=\{x:\pi_3(x)>\pi_1(x)\}`$ は、まさに $`\pi_\tau(x)<0`$ の側である。[Ng, §5.3.1](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=89)

| 三次多項式 | 判別式 | Ng の $`P_{\ell;3,1}`$ の対数密度の近似 |
|---|---:|---:|
| $`x^3-x-1`$ | −23 | 0.95704 |
| $`x^3+x-1`$ | −31 | 0.94144 |

多項式は §4.3.1 の表、数値は §5.4.4、印刷頁96の無番号表「$`S_3`$ examples」による。第5章は Artin $`L`$ 関数の正則性と GRH を使い、定理5.2.1で正の零点の虚部の有理線形独立性（LI）を用いて極限分布の特性関数を計算する。この二類の差には標準表現の $`L`$ 関数だけが残り、これらの $`S_3`$ 例でその正則性は既知である。表の数値はこの条件付き分布の計算値である。[多項式の表](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=68)・[Ng, 定理5.2.1](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=86)・[Ng, 密度の数表](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=105)

**$`\log p`$ を付けても、この仮定の下では同じ負側密度になる。** 今回の $`\theta_\tau(x)=\sum_{p\le x}\tau(g_p)\log p`$ と Ng の素数個数は有限の $`x`$ で別の和である。$`Y=\log x`$、$`F(v)=e^{-v/2}\theta_\tau(e^v)`$ とすれば、部分和法により
```math
\frac{\log x}{\sqrt x}\pi_\tau(x)-\frac{\theta_\tau(x)}{\sqrt x}
=Y\int_{\log2}^Y e^{-(Y-v)/2}F(v)\frac{dv}{v^2}=o(1).
```
実際、$`L_\tau`$ の GRH 下で $`\int_{\log2}^Y |F(v)|^2dv=O(Y)`$ であり、積分を $`Y/2`$ で分けて Cauchy–Schwarz を使うと後半は $`O(Y^{-1/2})`$、前半は指数的に減少する。LI 下では極限分布が0に原子を持たない。従って −23 での 0.95704 は $`\theta_\tau`$ の負側にも対応する。最小公倍数格子 $`P_\tau`$ も $`P_\tau(x)-\theta_\tau(x)=o(\sqrt x)`$ により同じである。[Ng, §5.2–5.3](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=86)・[本計算の平均二乗と二つの格子の関係](weight-prime-bias.md)

一般の Frobenius 類関数について、Fiorilli–Jouve の命題3.18、式 (69)–(71) は極限分布の平均と分散を与える。GRH 下で標準指標に適用すると、平方の平均に由来する移動 $`-1`$ と、重複度の二乗を含む分散 $`2\sum_{\gamma>0}m_\gamma^2/(1/4+\gamma^2)`$ が得られる。一般の解析的 $`L`$ 関数での同種の定理は Devin の定理2.1にもある。[Fiorilli–Jouve, 命題3.18](https://arxiv.org/pdf/2001.05428#page=32)・[Devin, 定理2.1](https://arxiv.org/abs/1706.06394)

今回の −23 の証明は $`L_\tau`$ 単独の GRH の下で、LI を使わず、$`P_\tau,\theta_\tau`$ が同時に負となる**下対数密度 $`>74.626\%`$** と、階乗格子が正でこの二つが負となる**下対数密度 $`>41.87777\%`$** を与える。別に、$`P_\tau/\sqrt n`$ と $`\theta_\tau/\sqrt n`$ の両側非有界性は無条件に示している。階乗や畳み込みの重みを変更した格子は、その重みによって零点での留数が変わる。これらの個別下界・同時事象・重み付き結果の文献上の初出は未検証である。[同時符号の下界](weight-prime-bias.md)・[無条件の両側振動](weight-prime-oscillations.md)・[重み変更の具体例](weight-examples.md)
