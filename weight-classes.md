# 法 23 の剰余類で重みを間引くと第一零点の極が戻る

[格子対数と重みの定義](index-cancellation.md)を使う。$a(n)$ は 23 の倍数を除いた $\eta(z)\eta(23z)$ の係数、$P(n)$ は最小公倍数格子の対数差とする。法 23 の非零平方剰余の集合を $R$ とし、$B\subset R$ に対して
```math
 W_B(s)=\sum_{n\bmod23\in B}a(n)n^{-s},\qquad
 S_B(x)=\sum_{\substack{d\le x\\d\bmod23\in B}}a(d)P(\lfloor x/d\rfloor)
```
と置く。**空でない真部分集合 $B$ の全 2,046 通りで**、$b_B=-W_B(1/2)$ として無条件に
```math
 \limsup_{x\to\infty}S_B(x)/\sqrt x\ \ge b_B+0.00268424,\qquad
 \liminf_{x\to\infty}S_B(x)/\sqrt x\ \le b_B-0.00268424 .
```
全 11 類を取ったときに消える $L_\tau$ の第一零点の極が、どの真部分集合でも残る。臨界線より右の零点の有無はこの判定の対象外である。

## 剰余類と捻り

$Q_a(x,y)=a x^2+xy+c y^2$、$(a,c)=(1,6),(2,3)$ とすると、テータ係数は両形式の表現数の差の半分である。$4a Q_a=(2ax+y)^2+23y^2$ で、4 と 8 はともに法 23 の平方だから、$n\bmod23\notin R$ の全係数は消える。従って二次指標 $\chi=(\cdot/23)$ による自己捻りは $a(n)\chi(n)=a(n)$ である。

一般の法 $m$ と可逆な類 $b$ では、指標の直交性により制限した級数は $\varphi(m)^{-1}\sum_{\xi\bmod m}\bar\xi(b)L^*(s,\tau\otimes\xi)$ になる。ここで捻りの局所因子は $23m$ 上を除く。法 23 では $\xi,\xi\chi$ の二つの捻りが一致する。一方、$(d,m)=1$ だけを課すと $L^*(s)$ に有限個の逆局所因子を掛ける式が得られ、全零点での相殺を保つ。以下は導手そのものを法にしたときの判定である。

## 第一零点での有限検査

$\rho=1/2+i\gamma$、$5.115683328815117598<\gamma<5.115683328815117599$ にある[認証済み零点](index_zero.py)を用いる。第一零点であることは[高さ 400 の全零点検査](index_ingham.py)でも確認できる。$\lambda=2\pi/(23\sqrt{23})$ とし、各 $b\in R$ について、$Q_a\bmod23=b$ に限った $e^{-\lambda t Q_a}$ の格子和を $a=1,2$ の順に引いて 2 で割ったものを $\Theta_b(t)$ とする。二次元ポアソン和公式で $\Theta_b(t)=t^{-1}\Theta_b^\vee(1/t)$ となる。双対和には $Q_a^\vee(k,l)=c k^2-kl+a l^2$ を用い、$k\equiv2al\bmod23$ のベクトルに $\cos(2\pi l u_a/23)$ と元の形式の符号を掛ける。ここで $u_a^2\equiv4ab\bmod23$。実際、元の格子類は $2ax+y=\pm u_a\bmod23$ の二直線であり、各直線の有限フーリエ和に現れる因子 23 はポアソン変換の係数 $1/(23t)$ と相殺する。双対和の原点は二つの形式の差で消える。

両側の指数級数の係数を $c_n,c_n^\vee$ として、$I(z,n)=(\lambda n)^{-z}\Gamma(z,\lambda n)$ と置くと、メリン積分を $t=1$ で分けて
```math
 M_b(s):=\Gamma(s)\lambda^{-s}W_{\{b\}}(s)
 =\sum_{n\ge1}\big[c_n I(s,n)+c_n^\vee I(1-s,n)\big].
```
主係数 $A\le6$ の各形式で $23y^2\le4An$ を満たす $y$ ごとに $x$ は高々二つだから、各表現数は $8n$ 以下。従って $|c_n|+|c_n^\vee|\le32n$。$\Re s=1/2$ では $|I(s,n)|\le e^{-\lambda n}/(\lambda n)$ なので $n>900$ の誤差は各類で $32e^{-901\lambda}/[\lambda(1-e^{-\lambda})]<5.22\cdot10^{-19}$ である。上記の高さ区間全体で 128 ビットの Arb 演算を行い、全真部分集合に対して
```math
 \Big|\sum_{b\in B} M_b(\rho)\Big|>0.0000469059,\qquad
 |W_B(\rho)/\rho|>0.00268424
```
を確認した。[区間検算コード](weight_classes.py)

## 格子和への移行

$G_\nu=-(L_\nu^*)'/L_\nu^*$、$V(s)=\sum_{p\ne23}a(p)\log p/(p^s-1)$ とする。$S_B$ のメリン変換は $\Re s>1$ で $W_B(s)V(s)/s$。各素数の二次項を照合すると、$V-G_\tau-(G_\chi-G_{\mathbf1})(2s)$ は $\Re s>1/3$ で正則である。実際 $\tau(g)-\tau(g^2)=\chi(g)-1$ であり、残りは三次以上の絶対収束級数になる。よって $s=1/2$ での留数は $b_B$。実部 1 での $\zeta,L_\chi$ の非消滅により、$s=\rho$ での留数は $-m_\rho W_B(\rho)/\rho$ である。実 $s>1/2$ ではエータ積の正の積分表示から $L_\tau(s)>0$。$S_B(x)-b_B\sqrt x$ に[非負関数に対する Landau の積分比較](index-landau.md)を両符号で適用すれば冒頭の二式が従う。$S_B(x)$ は整数点でのみ変わるから、整数 $x$ にも同じ上下極限が成り立つ。

二次体 $E=\mathbf Q(\sqrt{-23})$ の 3 個のイデアル類を直接間引いても、同じ零点が障害になる。類指標 $\vartheta$ の値は $1,\omega,\omega^2$ で、$\omega=e^{2\pi i/3}$。空でない真部分集合 $J$ 上で $\vartheta$ を残すと、その定数指標成分 $c_0=3^{-1}\sum_{C\in J}\vartheta(C)$ は非零である。残りの二つの類指標の $L$ 関数は複素共役イデアルの対応によりどちらも $L^*_\tau$。従って $\rho$ で残るのは $c_0\zeta_E^*(\rho)$ であり、$\zeta_E^*=(1-23^{-s})\zeta(s)L(s,\chi)$ の絶対値は同じ区間演算で $1.66316$ を超える。[CM 同定](cm/CM実験.md)・[Hurwitz ゼータ関数による検算](weight_classes.py)

~~~powershell
uv run --no-project --with python-flint==0.9.0 python -B weight_classes.py
~~~
