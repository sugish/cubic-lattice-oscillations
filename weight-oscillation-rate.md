# 判別式 −23 と −31 の素数和における三重対数の振動

$`q=23,31`$ のそれぞれについて、$`x^3-x-1`$、$`x^3+x+1`$ の分解体のガロア群 $`S_3`$ の標準指標を $`\tau`$、$`p\ne q`$ のフロベニウスを $`g_p`$ とする。Ng が $`q=31`$ に使う $`x^3+x-1`$ は生成元の符号を交換した同じ体である。追加の畳み込みを施さない次の三つの和を考える。各項の重みは $`\log p`$ である。

```math
\Psi^*(x)=\sum_{\substack{p^j\le x\\p\ne q}}\tau(g_p^j)\log p,\qquad
P(x)=\sum_{\substack{p^j\le x\\p\ne q}}\tau(g_p)\log p,\qquad
\theta(x)=\sum_{\substack{p\le x\\p\ne q}}\tau(g_p)\log p .
```

**定理**　$`\log_3 x=\log\log\log x`$ とする。$`S=\Psi^*,P,\theta`$ の各々について、無条件に

```math
\limsup_{n\to\infty}\frac{S(n)}{\sqrt n\,\log_3 n}\ \ge 1,\qquad
\liminf_{n\to\infty}\frac{S(n)}{\sqrt n\,\log_3 n}\ \le -1 .
\tag{1}
```

すなわち任意の $`0<c<1`$ について、$`S(n)>c\sqrt n\log_3 n`$ と $`S(n)<-c\sqrt n\log_3 n`$ がそれぞれ無限回起こる。各不等式について三つの和に共通する整数列を取れる。二つの判別式については個別の主張である。係数 1 は零点数公式の次数 2 に由来する下界であり、上下極限の最適値は未確定である。

## 使う $`L`$ 関数と実軸

$`L(s)`$ を標準表現の原始 $`L`$ 関数とする。二例とも虚二次体の非自明な類群指標から誘導した、実係数で自己双対な次数 2 の整 $`L`$ 関数である。完備因子は $`Q^s\Gamma(s)`$、$`Q=\sqrt q/(2\pi)`$。良い素数べきでの $`-L'/L`$ の係数は $`\tau(g_p^j)\log p`$ で、分岐素数も含めた係数の部分和を $`\Psi(x)`$ とする。分岐素数の局所因子は $`(1-q^{-s})^{-1}`$ なので $`\Psi-\Psi^*=O(\log(2x))`$。[Serre, §5.3](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf)・[Ng, §4.3](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf)・[−31 の局所因子](index-second-field.md)

実点では $`L(\sigma)>0`$ が $`\sigma>0`$ で成り立つ。実際、Fricke 変換で折り返した完備 $`L`$ の積分は、$`t\ge1`$ で正の重みと級数 $`f(it/\sqrt q)=\sum_{n\ge1}a(n)z^n`$ の積を積分する。ここで $`z=\exp(-2\pi t/\sqrt q)<1/3`$、$`a(1)=1`$、$`a(2)\ge-1`$、$`|a(n)|\le d(n)\le n`$ なので、$`f/z\ge1-1/3-\sum_{n\ge3}n3^{1-n}=1/12`$。[折り返しと係数](weight-shift-unbounded.md)

実部 $`\beta>1/2`$ の非自明零点 $`\rho`$ があれば、量 $`\Psi`$ のメリン変換 $`-L'(s)/(sL(s))`$ はそこで留数 $`-m_\rho/\rho`$ を持ち、実半直線 $`[\,\beta,\infty)`$ で正則である。最終的に非負な関数のメリン変換に対する Landau の定理と、実点・非実点の留数の比較から、$`\limsup\Psi(x)/x^\beta\ge m_\rho/|\rho|`$ と $`\liminf\Psi(x)/x^\beta\le-m_\rho/|\rho|`$ が従う。この場合 (1) の上下極限はそれぞれ $`+\infty,-\infty`$ となる。以下では関数等式により残る場合、すなわちこの $`L`$ の全非自明零点が臨界線上にある場合を扱う。[Landau の適用の詳細](index-landau.md)

## コンパクト台の正核による明示公式

$`k`$ を $`[-1,1]`$ に台を持つ非負で偶な $`C^\infty`$ 関数、$`\int k=1`$ とする。$`\widehat k(w)=\int k(t)e^{-iwt}\,dt`$、$`K_T(z)=\int k(t)e^{zt/T}\,dt`$ と置く。実数 $`w`$ で $`\widehat k(w)`$ は実数、$`K_T(i\gamma)=\widehat k(\gamma/T)`$ である。$`E(v)=e^{-v/2}\Psi(e^v)`$ とし、$`T\ge3`$ に対して

```math
M_T(y)=\int_{\mathbb R} k(t)E(y+t/T)\,dt .
```

$`y\ge2`$ では、重複度 $`m_\gamma`$ を付けた正の零点高さ $`\gamma`$ に関し

```math
M_T(y)=2\Re\sum_{\gamma>0}
       \frac{-m_\gamma}{1/2+i\gamma}e^{i\gamma y}\widehat k(\gamma/T)
 +O_k\!\left((1+y)e^{-y/2}+e^{-3y/4}\log^2(2T)\right).
\tag{2}
```

導出には $`G=-L'/L`$ を用いる。平滑 Perron 反転によって $`M_T(y)`$ は実部 2 の直線上の

```math
\frac1{2\pi i}\int_{(2)}\frac{G(s)}s
                  e^{(s-1/2)y}K_T(s-1/2)\,ds
```

に等しい。右辺の級数を展開し、各階段関数の Perron 反転を $`k`$ と積分することでも得られる。積分で跳躍点の半値は影響しない。$`-1/4\le\Re s\le2`$ で部分積分により $`K_T(s-1/2)\ll_{k,A}(1+|\Im s|/T)^{-A}`$ が任意の $`A`$ に対して成立する。高さ $`V`$ を各単位区間内で零点の高さから $`\gg1/\log V`$ 離して取れば、水平辺で $`G(s)=O(\log^2 V)`$。これは局所的な対数微分の零点和と単位区間の零点数 $`O(\log V)`$ による。$`T,y`$ を固定して $`V\to\infty`$ として実部 $`-1/4`$ に積分路を移す。[局所評価の導出](weight-shift-moment.md)・[Lagarias, Theorem 2.1](https://arxiv.org/pdf/math/0404394#page=7)

実部 $`-1/4`$ では関数等式、Stirling 公式、$`G(5/4-it)`$ の絶対収束により $`G(-1/4+it)=O(\log(2+|t|))`$。残線は $`O_k(e^{-3y/4}\log^2(2T))`$ となる。$`s=0`$ には高々二位の極があり、$`K_T(-1/2)=O_k(1)`$、$`K_T'(-1/2)=O_k(1/T)`$ なので、その寄与は $`O_k((1+y)e^{-y/2})`$。実非自明零点はなく、残りの極の留数を共役対でまとめると (2) を得る。零点和は各 $`T`$ で絶対収束する。この導出により、後で $`T,y`$ を一緒に動かすための一様な誤差が得られる。

## 零点和の目標値と係数 1

式 (2) の零点和を $`Z_T(y)`$ とする。正の零点の個数は重複度を込めて $`N(t)=(t/\pi)\log t+O(t)`$。次数 2 が $`1/\pi`$ を与える。$`\sum_{\gamma>0}m_\gamma/\gamma^2<\infty`$ なので、$`-1/(1/2+i\gamma)`$ を $`i/\gamma`$ に置き換える誤差は一様に $`O_k(1)`$ である。[Lagarias, (2.11)](https://arxiv.org/pdf/math/0404394#page=7)

従って $`Z_T(\pm1/T)=\mp 2\sum_{\gamma>0}m_\gamma\widehat k(\gamma/T)\sin(\gamma/T)/\gamma+O_k(1)`$。$`F(v)=\widehat k(v)\sin v/v`$ を $`0`$ で連続に延長すると

```math
\frac1T\int_0^\infty F(t/T)\,dN(t)
 =\frac{\log T}{\pi}\int_0^\infty F(v)\,dv+O_k(1).
```

$`t\ge1`$ における $`N(t)`$ の $`O(t)`$ の寄与は部分積分により $`\ll_k\int_0^\infty v|F'(v)|\,dv`$、主項に伴う $`\log v+1`$ の寄与も有界である。$`\sin v/v=\int_0^1\cos(sv)\,ds`$ と Fourier 反転から

```math
\int_0^\infty F(v)\,dv=\pi\int_0^1 k(s)\,ds=\pi/2 .
```

これで $`Z_T(-1/T)=\log T+O_k(1)`$、$`Z_T(1/T)=-\log T+O_k(1)`$ が従う。

## 遅い時刻への再帰と整数での振動

固定した $`B>2`$ について $`BT`$ までの相異なる正の零点高さを $`r`$ 個取る。$`r=O_B(T\log T)`$。$`H=\lceil(\log T)^2\rceil`$ として $`T\gamma/(2\pi)`$ の $`r`$ 個の実数に Dirichlet の同時近似を適用すると、ある $`1\le l\le H^r`$ について $`u=lT`$ が

```math
T\le u\le T H^r,\qquad
\max_{0<\gamma\le BT}|e^{i\gamma u}-1|\le2\pi/H
```

を満たす。実際、単位 $`r`$ 次元立方体を一辺 $`1/H`$ に分け、$`0,1,\ldots,H^r`$ 倍の小数部分に鳩の巣原理を使えばよい。$`\sum_{0<\gamma\le BT}m_\gamma/\gamma=O_B(\log^2T)`$ なので、この帯域の位相の総誤差は $`O_B(1)`$。上の帯域の絶対値は、$`\widehat k`$ の急減少と $`N(t)\ll t\log(2t)`$ を $`[2^jBT,2^{j+1}BT]`$ に適用して

```math
\sum_{\gamma>BT}\frac{m_\gamma}{\gamma}|\widehat k(\gamma/T)|
 \ll_k B^{-2}\{\log T+\log B+1\}.
```

したがって任意の $`\epsilon>0`$ に対し先に $`B`$ を選び、次いで $`T`$ を十分大きくすれば、(2) で

```math
M_T(u-1/T)\ge(1-\epsilon)\log T,\qquad
M_T(u+1/T)\le-(1-\epsilon)\log T .
```

$`k`$ は非負で積分が 1 だから、$`[u-2/T,u]`$、$`[u,u+2/T]`$ のそれぞれに、対応する符号で少なくとも $`(1-2\epsilon)\log T`$ の $`E(v)`$ が存在する。$`x=e^v`$ とすると $`x\to\infty`$ であり、

```math
\log_3 x=\log\log v\le\log\log(T H^r+2/T)
                   \le\log T+O_B(\log\log T).
```

$`\epsilon\downarrow0`$ とすれば $`\Psi`$ について (1) を得る。$`n=\lfloor x\rfloor`$ で $`\Psi(x)=\Psi(n)`$ かつ $`\sqrt n\log_3 n\sim\sqrt x\log_3 x`$ なので整数にも移る。

最後に、各 $`p`$ で $`|\tau(g_p^j)|,|\tau(g_p)|\le2`$。$`j=2`$ の素数の対数和は Chebyshev の上界で $`O(\sqrt x)`$、$`j\ge3`$ の総計は $`O(x^{1/3}\log(2x))`$。ゆえに $`\theta-\Psi^*`$ と $`P-\Psi^*`$ はともに $`O(\sqrt x)`$ であり、(1) が三つの和に同じ整数列に沿って移る。

## $`\log p`$ を外した素数個数

$`\pi_\tau(x)=\sum_{p\le x,\,p\ne q}\tau(g_p)`$ とすると、(1) は **$`S(n)=(\log n)\pi_\tau(n)`$** に対しても無条件に成り立つ。

まず全非自明零点が臨界線上にある場合、$`F(v)=e^{-v/2}\theta(e^v)`$ とすると、$`\int_0^Y |F(v)|^2\,dv=O(Y)`$ である。原始 $`\Psi`$ に対しては Akbary–Ng–Shahabi の系 1.15(i) がこの平均二乗を与える。$`\theta-\Psi=O(\sqrt x)`$ なので $`F`$ にも移る。$`Y=\log x`$ として部分和法を適用すると

```math
\frac{\log x\,\pi_\tau(x)-\theta(x)}{\sqrt x}
=Y\int_{\log2}^Y e^{-(Y-v)/2}\frac{F(v)}{v^2}\,dv .
```

前半 $`v\le Y/2`$ の絶対値は Cauchy–Schwarz により $`O(Y^{3/2}e^{-Y/4})`$、後半は $`O(Y^{-1/2})`$ である。よって左辺は 0 に収束し、(1) がそのまま移る。[Akbary–Ng–Shahabi, Corollary 1.15(i)](https://arxiv.org/pdf/1306.1657#page=11)

次に実部 $`\beta>1/2`$ に零点があるとする。$`\log L(s)`$ のディリクレ係数の部分和を $`\Pi(x)`$ とすれば、$`\Pi(x)-\pi_\tau(x)=O(\sqrt x)`$ となる。良い素数べきでの係数は $`\tau(g_p^j)/j`$、分岐素数の係数は $`1/j`$ である。$`1/2<a<\beta`$ を選び、ある $`C>0`$ で $`\Pi(x)\le Cx^a`$ が最終的に成り立つと仮定する。$`Cx^a-\Pi(x)`$ のメリン変換は、$`\Re s>1`$ で $`C/(s-a)-\log L(s)/s`$ となる。実軸上で $`L(\sigma)>0`$ のため、これは実半直線 $`(a,\infty)`$ の各点へ実軸に沿って正則に接続できる。最終的な非負性と Landau の定理から、そのメリン変換は $`\Re s>a`$ 全体で絶対収束する。すると $`\log L(s)`$ 自身が同半平面で正則な一価関数に延長し、その指数関数が $`L(s)`$ に等しい。これは実部 $`\beta`$ の零点に矛盾する。$`Cx^a+\Pi(x)`$ にも同じ議論が適用できる。従って正負両方向に $`Cx^a`$ を任意に遅く超え、$`\pi_\tau(x)`$ も求める尺度より大きく振動する。

## 先行研究との関係

Ng の博士論文はこの二つの三次体を実際に扱い、恒等類と 3 サイクル類の素数個数の競争を GRH と零点高さの独立性の下で数値化している。この競争の差は定数倍を除いて $`\pi_\tau`$ である。本稿の三重対数下界は Littlewood の同時近似法を一つの自己双対 $`L`$ 関数に適用して導出した。上記の特定二例に対するこの評価の文献上の初出は未確認である。[Littlewood, « Sur la distribution des nombres premiers », 1914, pp. 1869–1872](https://gallica.bnf.fr/ark:/12148/bpt6k3111d/f1873.item)・[Ng, §5.3.1](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=91)・[両例の既存の数表との関係](weight-literature.md)
