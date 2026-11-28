# 最小公倍数を使う格子と素数冪和の有限復元

三次体の格子に使う法を階乗から最小公倍数に変えると、階乗で平均化する前の素数冪和を一つの格子指数で取り出せる。さらに二次体の格子を使うと、重さ1の $`L`$ 関数の対数微分係数の累積和が、平方根・立方根で打ち切る二つの補正で厳密に復元できる。いずれの格子の計算にも素数ごとの合同式の根数を必要としない。

## 1. 法を変える

$`K=\mathbf Q(\alpha)`$, $`\alpha^3-\alpha-1=0`$ とし、二次体 $`E=\mathbf Q(w)`$, $`w^2-w+6=0`$ を併用する。両者の整数環はそれぞれ $`R_K=\mathbf Z[\alpha]`$, $`R_E=\mathbf Z[w]`$ である。$`v= \alpha,w`$ に応じて $`J_v(n)=\prod_{0\le j<n}(v-j)`$ と置き、$`m\mid n!`$, $`23\nmid m`$ に対して

```math
 I_v(n;m)=[\mathbf Z[v]:m\mathbf Z[v]+J_v(n)\mathbf Z[v]]
```

とする。$`p\mid m`$ では非分岐である。剰余次数1の素イデアルで完備化すると $`v\in\mathbf Z_p`$ となる。各 $`h\ge1`$ について $`0\le j<n`$ の少なくとも $`\lfloor n/p^h\rfloor`$ 個が $`j\equiv v\bmod p^h`$ を満たすので、$`v_p(J_v(n))\ge v_p(n!)\ge v_p(m)`$ となる。剰余次数が2以上なら $`v\bmod\mathfrak p`$ は $`\mathbf F_p`$ に属さず、すべての因子 $`v-j`$ が単元である。従って局所指数に寄与するのは次数1の各方向の $`p^{v_p(m)}`$ である。これは階乗格子で用いた局所補題を同じ証明で任意の約数に適用したものである。[階乗格子の局所補題](cm/CM実験.md)

$`U(n)`$ を $`\operatorname{lcm}(1,\ldots,n)`$ の23部分を除いた正整数とする。
$`C(n)=I_\alpha(n;U(n))`$, $`B(n)=I_w(n;U(n))`$ と書く。
三次式の分解体のガロア群 $`S_3`$ の自明・符号・標準指標を $`1,\chi,\tau`$ とし、$`g_p`$ を $`p\ne23`$ の Frobenius とする。各指標 $`h`$ の値を素数冪でも繰り返す和を

```math
 P_h(n)=\sum_{\substack{p^k\le n\\p\ne23,\ k\ge1}} h(g_p)\log p
```

とする。三次体・二次体の次数1の方向の数は置換表現の跡 $`1+\tau(g_p),1+\chi(g_p)`$ である。$`v_p(U(n))=\#\{k\ge1:p^k\le n\}`$ より

```math
 P_1(n)=\log U(n),\qquad
 P_\tau(n)=\log\frac{C(n)}{U(n)},\qquad
 P_\chi(n)=\log\frac{B(n)}{U(n)}.                                  \tag{1}
```

元の階乗格子の対数差を $`D_n`$ とすると、その有限反転も成り立つ。

```math
 D_n=\sum_{d\le n}P_\tau(\lfloor n/d\rfloor),\qquad
 P_\tau(n)=\sum_{d\le n}\mu(d)D_{\lfloor n/d\rfloor}.                 \tag{2}
```

第一式では各 $`p^k`$ が $`\lfloor n/p^k\rfloor`$ 回現れる。第二式は $`\sum_{d\mid m}\mu(d)=[m=1]`$ による。例えば $`D_m=cm+O(m^\beta)`$, $`0<\beta<1`$ を代入し、各誤差の絶対値を足す方法では $`n^\beta\sum_{d\le n}d^{-\beta}=O(n)`$ までしか得られない。(2) からすべての $`\varepsilon>0`$ に対する $`P_\tau(n)=O_\varepsilon(n^{1/2+\varepsilon})`$ を導くには、符号付きの誤差和の相殺を評価する必要がある。

## 2. 対数微分の係数を二つの格子で復元する

$`\Psi_\tau^*(n)=\sum_{p^k\le n,\ p\ne23}\tau(g_p^k)\log p`$ とし、$`s=\lfloor\sqrt n\rfloor,\ t=\lfloor\sqrt[3]n\rfloor`$ とする。全 $`n\ge1`$ について

```math
 \boxed{\displaystyle
 \exp\Psi_\tau^*(n)
   =\frac{C(n)}{U(n)}
    \frac{U(s)^2}{B(s)}
    \frac{U(t)B(t)}{C(t)}.}                                          \tag{3}
```

右辺は正の有理数である。証明は $`S_3`$ の三つの共役類で済む。恒等元では $`\tau(g^k)-\tau(g)=0`$。互換では $`2\mid k`$ のときだけ差が $`2`$、3サイクルでは $`3\mid k`$ のときだけ差が $`3`$ になる。互換にだけ値 $`2`$ を取る指標の線形結合は $`1-\chi`$、3サイクルにだけ値 $`3`$ を取るものは $`1+\chi-\tau`$ である。従って

```math
 \Psi_\tau^*(n)=P_\tau(n)+(P_1-P_\chi)(s)+(P_1+P_\chi-P_\tau)(t).
```

ここに (1) を入れると (3) を得る。特に $`\psi(y)=\sum_{p^k\le y}\log p`$ として

```math
 0\le \Psi_\tau^*(n)-P_\tau(n)\le 3\psi(\sqrt n)=O(\sqrt n).          \tag{4}
```

上界では互換・3サイクルの支持が互いに素で、どちらの寄与も $`p^j\le\sqrt n`$ に限られることを使った。さらに法23で $`\chi(p)=-1`$ となる素数の対数和は $`y/2+O(y e^{-a\sqrt{\log y}})`$。互換の $`p^{2j}`$, $`j\ge2`$ の寄与は $`O(n^{1/4}\log(2n))`$ であり、3サイクルの全寄与は $`O(\psi(\sqrt[3]n))`$。よってある $`b>0`$ で

```math
 \Psi_\tau^*(n)-P_\tau(n)=\sqrt n+O\!\left(\sqrt n\,e^{-b\sqrt{\log n}}\right).
```

この係数 $`1`$ は最小公倍数格子の補正に固有である。階乗格子の小数部分の誤差には別の係数 $`-\zeta(1/2)`$ が現れる。[法23の素数定理と階乗格子の補正](INDEX.md)

イデアル全体を使う幾何学的な表現もある。ノルムが $`n`$ 以下で23と互いに素な $`R_K`$ の全非零整イデアルの共通部分を $`\mathfrak L_K(n)`$ とする。各素イデアル $`\mathfrak p\nmid23`$ における付値は $`\lfloor\log n/\log\mathrm N\mathfrak p\rfloor`$ である。この指数以下なら $`\mathfrak p`$ の冪そのものが共通部分の定義に現れ、これを超える冪で割れるイデアルはノルムが $`n`$ を超えるためである。従って $`\log\mathrm N\mathfrak L_K(n)`$ は三次体の23を除いた Chebyshev 和で、$`\zeta_K^*=\zeta^*L_\tau^*`$ から
```math
 \exp\Psi_\tau^*(n)=[R_K:\mathfrak L_K(n)]/U(n).
```
式 (3) はこの共通部分の指数を、イデアルを列挙せずに計算する方法でもある。

## 3. 素数だけを取る格子

$`W(n)=\prod_{p\le n,\,p\ne23}p`$ は、通常の整数の最小公倍数からも作れる。

```math
 W(n)=\prod_{1\le j\le\lfloor\log_2 n\rfloor}
        U(\lfloor n^{1/j}\rfloor)^{\mu(j)}.
```

$`p\ne23`$ の指数は、$`e=\lfloor\log_p n\rfloor`$ とすると
$`\sum_{j\le e}\mu(j)\lfloor e/j\rfloor=\sum_{k\le e}\sum_{j\mid k}\mu(j)=[e\ge1]`$。
従って一つの三次体の格子で

```math
 \boxed{\displaystyle
 \log\frac{I_\alpha(n;W(n))}{W(n)}
 =\sum_{\substack{p\le n\\p\ne23}}\tau(g_p)\log p.}                  \tag{5}
```

特に、各 $`p`$ で三次式を解く操作も、右辺に現れる素数のリストも、(3), (5) の格子側の計算には要らない。

## 4. 平方根精度が意味すること

この重さ1の $`L_\tau`$ の GRH は、任意の $`\varepsilon>0`$ に対する $`P_\tau(n)=O_\varepsilon(n^{1/2+\varepsilon})`$ と同値である。(5) の素数だけの和についても同じことが言える。実際 (4) があり、$`P_\tau`$ の $`k\ge2`$ の部分も $`O(\sqrt n)`$ である。後者は $`p\le\sqrt n`$ ごとの寄与を $`2\log n`$ で抑え、Chebyshev の $`\pi(y)=O(y/\log(2y))`$ を使えばよい。

すべての $`\varepsilon>0`$ で $`\Psi_\tau^*(n)=O_\varepsilon(n^{1/2+\varepsilon})`$ が成り立てば、
```math
 -\frac{(L_\tau^*)'(z)}{L_\tau^*(z)}
   =z\int_1^\infty\Psi_\tau^*(x)x^{-z-1}\,dx
```
が $`\Re z>1/2`$ で正則となる。23の因子 $`1-23^{-z}`$ の零点は $`\Re z=0`$ 上にある。従って $`L_\tau`$ は $`\Re z>1/2`$ で零点を持たず、関数等式による対称性で GRH を得る。この積分に $`\zeta(z)`$ の因子は現れず、$`\zeta`$ と $`L_\tau`$ の共通零点も除外することになる。

逆向きは Qu の系5.7をこの固定導手の重さ1のカスプ形式に適用する。GRH 下で完全な $`L_\tau`$ の素数冪和は $`O(\sqrt x\log^2(2x))`$。明示公式の高さを $`T=x^8`$ とすれば、零点和は $`\sqrt x\sum_{|\gamma|\le T}1/|1/2+i\gamma|=O(\sqrt x\log^2(2x))`$ である。23の因子の除去で変わるのは $`O(\log(2x))`$ なので、任意の $`\varepsilon`$ の評価を得る。[Yan Qu, 第5章、定理5.6・系5.7](https://arxiv.org/abs/0902.0955)

(3) と (5) は素数冪和と素数和の有限値を格子指数から厳密に復元する。これらの和の絶対値を $`\sqrt n`$ で割った値は無条件に非有界で、両符号の振幅が $`\sqrt n\log\log\log n`$ 規模に達する。すべての $`\varepsilon>0`$ に対する $`O_\varepsilon(n^{1/2+\varepsilon})`$ の成立は、上の同値性により未解決である。[無条件の両側振動](weight-oscillation-rate.md)

## 5. 整数での照合

格子指数は三次体では $`3\times6`$ 整数行列の最大小行列式の最大公約数、二次体では $`2\times4`$ 行列の最大小行列式の最大公約数で計算した。独立にエータ積から $`L_\tau^*(z)=\sum a(d)d^{-z}`$ と $`1/L_\tau^*(z)=\sum b(k)k^{-z}`$ を作り、$`\exp\Psi_\tau^*(n)=\prod_{dk\le n}d^{a(d)b(k)}`$ を有理数として比較した。(5) の独立な照合では有理素数をふるい、エータ積の $`p`$ 番目の係数を使った。どちらの照合でも三次合同式を解いていない。

| $`n`$ | $`P_\tau(n)`$ | $`\Psi_\tau^*(n)`$ | 素数だけの和 (5) |
|---:|---:|---:|---:|
| 118 | −16.651107695 | −2.085691623 | −9.889534926 |
| 1000 | −23.369848525 | 16.140816972 | −2.965377245 |
| 4096 | −61.662205821 | 22.421137200 | −36.106086573 |
| 8192 | −175.740283780 | −56.693705860 | −139.839265744 |

$`1\le n\le1024`$ の全点と $`n=4096,8192`$ で (3), (5) の指数を取った有理数がそれぞれ厳密に一致した。(2) の指数を取った有理数も $`1\le n\le128`$ の全点で照合した。表の小数表示だけが丸め値である。[標準ライブラリによる検算](index_lcm.py)

~~~powershell
uv run --no-project python -B index_lcm.py --through 1024 118 1000 4096 8192
~~~
