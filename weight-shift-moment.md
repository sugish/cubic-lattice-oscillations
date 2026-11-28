# 零点から右に固定幅だけ動かした $`L`$ 値の平均

$`L=L_\tau`$ を判別式 $`-q`$、$`q=23`$ または $`31`$ の三次体から得る二次元標準表現の原始 $`L`$ 関数とする。係数を
```math
 L^*(s)=(1-q^{-s})L(s)=\sum_{n\ge1}a^*(n)n^{-s},\qquad
 -L'(s)/L(s)=\sum_{n\ge2}\lambda(n)n^{-s}
```
と定める。$`\lambda`$ は原始 $`L`$ の係数で、$`a^*(n)=0`$ は $`q\mid n`$ で成り立つ。$`N(T)`$ は $`0<\Im\rho\le T`$ の $`L`$ の非自明零点を重複度込みで数える。完成因子は $`Q^s\Gamma(s)`$、$`Q=\sqrt q/(2\pi)`$ で、係数は実数である。[判別式 $`-23`$ の同定](https://www.college-de-france.fr/media/jean-pierre-serre/UPL1210350903026534135_on_a_theorem_of_Jordan.pdf)・[判別式 $`-31`$ の同定](index-second-field.md)

**定理。** この $`L`$ の GRH を仮定する。任意の固定実数 $`h>0`$ と全ての実数 $`T\ge2`$ について、相異なる正の零点高さ $`\gamma`$ とその重複度 $`m_\gamma`$ に対し
```math
 \sum_{0<\gamma\le T}m_\gamma L^*(1/2+h+i\gamma)
     = N(T)+c_hT+O_h(T^{1-\kappa_h}),\qquad
 c_h=-\frac1{2\pi}\sum_{n\ge2}\frac{a^*(n)\lambda(n)}{n^{1+h}}<0 .
 \tag{1}
```
$`\kappa_h=\min(h/2,1/4)/40`$ を取れる。$`c_h`$ は実数で、$`h\downarrow0`$ で $`c_h=-1/(2\pi h)+O(1)`$。左辺は複素数として評価している。零点の単純性や虚部の線形独立性は仮定しない。

## 整数一つの零点和

$`n\ge2`$ が整数なら、GRH の下で
```math
 \sum_{0<\gamma\le T}m_\gamma n^{-i\gamma}
 =-\frac{T}{2\pi}\frac{\lambda(n)}{\sqrt n}
           +O\bigl(n^{3/2}\log^2(2nT)\bigr) .
 \tag{2}
```
ここでは $`n`$ に関する粗い一様性で十分である。通常のゼータ関数に対する同じ矩形積分には Gonek の一様公式がある。以下でこの $`L`$ に必要な形を導く。[Gonek, *A Formula of Landau and Mean Values of $`\zeta(s)`$*](https://www.sas.rochester.edu/mth/people/faculty/gonek-steve/assets/pdf/8-landau-form.pdf)

単位高さ区間の零点数は $`O(\log(2+T))`$。$`[T,T+1]`$ に、距離 1 以内の全零点高さから少なくとも $`c/\log(2+T)`$ 離れた $`T_0`$ を取る。局所的な対数微分の零点和から $`1/2\le\sigma\le2`$ で $`|L'/L(\sigma+iT_0)|\ll\log^2(2+T)`$。$`-1/2\le\sigma<1/2`$ では関数等式と Stirling の公式で同じ評価が得られる。以下 $`T`$ は十分大きいとし、下辺には零点高さを避けた固定値 $`t_0\in[1,2]`$ を使う。[単位区間の零点数と対数微分、式 (3)–(4)](index-equivalence.md)

$`(L'/L)(s)n^s/(2\pi i)`$ を実部 $`-1/2,2`$、高さ $`t_0,T_0`$ の矩形上で反時計回りに積分する。右辺でディリクレ級数を展開すると、$`k=n`$ が $`-(T_0-t_0)\lambda(n)/(2\pi)`$ を与える。非対角の総計は
```math
 \ll n^2\sum_{k\ne n}\frac{|\lambda(k)|}{k^2|\log(n/k)|}
       \ll n^2+n\log^2(2n) .
```
$`n/2<k<2n`$ では $`|\log(n/k)|\gg|k-n|/n`$、その外では分母の対数は下から正定数で抑えられ、全域で $`|\lambda(k)|\le2\Lambda(k)`$ を使った。上下の水平辺の絶対値は合計 $`O(n^2\log^2(2+T))`$ である。

左辺 $`s=-1/2+it`$ では
```math
 L'/L(s)=-L'/L(1-s)-2\log Q-\psi(s)-\psi(1-s).
```
反射した級数の各振動は $`e^{it\log(nk)}`$ で、$`k\ge2`$ かつ $`n\ge2`$ なのでその積分は $`O(1/\log(nk))`$。係数は実部 $`3/2`$ で絶対収束する。Stirling の公式から $`\psi(s)+\psi(1-s)=2\log t+O(1/t)`$ で、二つの虚部の主要項は打ち消し合う。$`\int_{t_0}^{T_0}(\log t)e^{it\log n}dt=O(\log(2T)/\log n)`$ は部分積分で得られる。左辺全体は $`O(n^{-1/2}\log(2T))`$ である。

留数の和は $`\sum_{t_0<\gamma<T_0}m_\gamma n^{1/2+i\gamma}`$。GRH をここで使い、$`\sqrt n`$ で割って複素共役を取る。$`\lambda(n)`$ は実数である。$`t_0`$ 以下の有限個の零点と $`[T,T_0]`$ の $`O(\log(2T))`$ 個を調整すれば、零点高さと一致する $`T`$ も含めて (2) が従う。

## 固定幅 $`h`$ の短い近似

$`d=\min(h/2,1/4)`$ とし、$`\sigma\ge1/2+d`$ での GRH の帰結
```math
  |L^*(\sigma+it)|\ll_{d,\eta}(2+|t|)^\eta\qquad(\eta>0) \tag{3}
```
を使う。これは正則な $`\log L`$ で確認できる。中心 $`2+it`$、半径 $`3/2-d/4`$ の円板には零点がなく、中心でオイラー積の枝を取る。この円板での $`\Re\log L\ll_d\log(2+|t|)`$ は固定帯での多項式増大から従う。Borel–Carathéodory の定理で半径 $`3/2-d/2`$ では $`|\log L|\ll_d\log(2+|t|)`$、半径 $`1/2`$ では絶対収束から $`O(1)`$。三円定理を中間半径 $`3/2-d`$ に適用すると $`|\log L|\ll_d(\log(2+|t|))^{\alpha_d}`$ となり、$`\alpha_d<1`$。指数を取れば (3) が出る。十分右ではオイラー積、外した局所因子には $`1+q^{-1/2}`$ の上界を使う。

$`s=1/2+h+i\gamma,\ 0<\gamma\le T,\ Y=T^{1/10}`$ とする。$`\sum a^*(n)n^{-s}e^{-n/Y}`$ の Mellin 表示 $`(2\pi i)^{-1}\int L^*(s+w)Y^w\Gamma(w)dw`$ を、絶対収束する右辺から $`\Re w=-d`$ に移す。通過する極は $`w=0`$ のみで、$`\Re(s-d)\ge1/2+d`$。ガンマ因子の指数減衰と (3) により、一様に
```math
 L^*(s)=\sum_{n\ge1}a^*(n)n^{-s}e^{-n/Y}
                    +O_{h,\eta}(Y^{-d}(2+T)^\eta). \tag{4}
```

## 対角項と誤差

$`N(T)\ll T\log(2T)`$ である。(4) を零点で足すと $`n=1`$ は $`e^{-1/Y}N(T)=N(T)+O(T\log(2T)/Y)`$。$`n\ge2`$ に (2) を使うと主項は
```math
 -\frac{T}{2\pi}\sum_{n\ge2}
                 \frac{a^*(n)\lambda(n)}{n^{1+h}}e^{-n/Y}.
```
$`|a^*(n)|\le d(n)`$、$`|\lambda(n)|\le2\Lambda(n)`$ から $`n^{-(1+h-d)}`$ の重みでも絶対収束する。$`1-e^{-n/Y}\le(n/Y)^d`$ により指数重みを外す誤差は $`O_h(TY^{-d})`$。一方、(2) の誤差を足した量は
```math
 \ll\sum_{n\ge2}d(n)n^{1-h}e^{-n/Y}\log^2(2nT)
      \ll Y^3\log^2(2T),
```
最後は例えば $`d(n)\ll n^{1/4}`$ と指数減衰による。(4) 全体の打切り誤差は $`O_{h,\eta}(T^{1+\eta}Y^{-d}\log(2T))`$。$`\eta=d/40`$ とすれば全ての誤差を (1) の範囲に吸収できる。

最後に $`p\ne q`$ の三つの共役類で $`a^*(p^k)\lambda(p^k)/\log p`$ を見る。恒等元では $`2(k+1)`$、互換では奇数 $`k`$ で 0、偶数 $`k`$ で 2、3 サイクルでは $`k\equiv0,1,2\pmod3`$ の順に $`2,1,0`$ となる。各素数には厳密に正の項があり、$`p=q`$ は $`a^*(q^k)=0`$ で消える。これで $`c_h<0`$ を得る。

$`k=1`$ の指標は $`\tau(g)^2=\mathbf1(g)+\chi(g)+\tau(g)`$ である。この三つの $`L`$ 関数の負の対数微分の和と $`-2\pi c_h`$ の級数を $`s=1+h`$ で比べると、分岐素数以外の一次項は一致し、$`k\ge2`$ の差は $`s=1`$ の近傍で絶対収束する。非自明な $`L_\chi,L_\tau`$ は 1 で非零であり、自明成分の $`-\zeta'/\zeta(1+h)=1/h+O(1)`$ が残る。これが定理の $`h\downarrow0`$ での式を与える。この展開で制御しているのは $`c_h`$ であり、(1) の誤差定数と $`\kappa_h`$ は $`h`$ に依存する。
