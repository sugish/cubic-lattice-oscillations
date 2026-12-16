# 数体の階乗はスターリング近似の上下にどこまで振れるか

**2026年12月15日・一般数体版**　次数 $d>1$ の任意の固定数体で、階乗イデアルの対数ノルムと近似式の差から、実零点の寄与を式 (1.1) のとおり差し引きます。これを $\sqrt n\log\log\log n$ で割った値の上極限は $(d-1)/2$ 以上、下極限は $-(d-1)/2$ 以下です。この評価は無条件で、元の三次体2個とLamoureuxの数表の4体では実零点の補正も不要です。

定理1.2で正の振れに続いて近くに負の振れが生じることを示す際は、追加の零点条件 (1.2) を使います。命題5.1では、剰余次数1の素イデアルを選ぶ格子と全階乗とのずれをガロア群から求めます。[一般数体版PDF](paper/number-fields/manuscript.pdf)・[解析の検算](paper/number-fields/audit/ANALYTIC-REVIEW.md)・[表の再現方法](paper/number-fields/audit/REPRODUCE.md)

## 二つの体の比較

12月16日の続編では、実零点補正後の階乗誤差の差が $o(\sqrt n)$ になることと、二つの数体のデデキントゼータ関数が一致することが同値だと示します。一致しない場合は差が正負にそれぞれ $\sqrt n$ の定数倍を超えて無限回振れます。GRHは仮定しません。[続編の原稿](paper/equivalence/equivalence.pdf)・[証明と検算の範囲](paper/equivalence/)

## 旧稿の二つの三次体

[Zenodo DOI 10.5281/zenodo.24746133](https://doi.org/10.5281/zenodo.24746133) は12月1日の2体版を指します。一般数体の結果を引用する場合は[12月15日版の固定リンク](https://github.com/sugish/cubic-lattice-oscillations/blob/dc7e3b3ecba8d409d6a85cd836f0718eec6c8f79/paper/number-fields/manuscript.pdf)をお使いください。

Hiroki Sugishitaによる英語原稿 *Two-sided oscillations of factorial lattice indices in two complex cubic fields*（2026年12月1日）では、格子指数の局所計算から整数列の無限振動までを一つの証明にまとめています。[英文論文PDF（定理1.1は1ページ目）](paper/factorial-oscillations.pdf)・[LaTeX原稿一式](paper/)

階乗格子の対数指数が初めて主項を下回るのはいつでしょうか。判別式 −23 と −31 の三次体では、対数指数から主項を引いた誤差は、次の位置で初めて正から負に変わります。

| 三次体の判別式 | 符号変化の直前の誤差 | 最初の負の誤差 |
|---|---:|---:|
| −23 | $n=584$ で +2.404910 | $n=585$ で −0.446843 |
| −31 | $n=8{,}994$ で +5.072124 | $n=8{,}995$ で −2.249274 |

誤差は小数点以下6桁に丸めています。リポジトリのルートで `python -B factorial_first_negative.py` を実行すると、公表した中心定数の区間を使い、1から最初の負値までの全整数で符号を検算できます。[有限検算と入力値](REPRODUCE.md#first-negative-centered-factorial-indices)

その後、誤差はどこまで振れるでしょうか。主定理によれば、任意の固定した $0<b<1$ に対し、$b\sqrt n\log\log\log n$ を上回る整数も、$-b\sqrt n\log\log\log n$ を下回る整数も無限にあります。どちらの体でも無条件に成り立ちます。[階乗格子の主定理と証明](factorial-oscillation-rate.md)

第二の定理では、最小公倍数から作る格子を調べます。減衰指数 $h=0$ では、重み付き和を $\sqrt n$ で割った値が負の定数に収束します。どんな $h>0$ に固定しても、この値は正負両側にいくらでも大きく振れます。これも両方の体で無条件です。[重みの定理と証明](WEIGHTS.md)

| 結果 | 証明・計算 | 引用版 |
|---|---|---|
| 階乗格子の両側への無限回の振動 | [英文論文](paper/factorial-oscillations.pdf)・[日本語の証明](factorial-oscillation-rate.md) | [12月1日稿の固定版・定理1.1](https://github.com/sugish/cubic-lattice-oscillations/blob/5cc37db1061ab7b58b48252406f54478c6d8aff5/paper/factorial-oscillations.pdf) |
| 最小公倍数格子で減衰指数が符号に与える効果 | [重みの定理と証明](WEIGHTS.md) | [v0.1 の重みの定理](https://github.com/sugish/cubic-lattice-oscillations/blob/v0.1/weights.en.md) |
| 階乗格子の最初の負値 585 と 8,995 | [有限検算と中心定数の入力](REPRODUCE.md#first-negative-centered-factorial-indices) | [c83a13a の検算](https://github.com/sugish/cubic-lattice-oscillations/blob/c83a13a23862af61a1a5861ed862218125be4c0b/REPRODUCE.md#first-negative-centered-factorial-indices) |
| −23 の Artin $L$ 関数の GRH を仮定した、正の振れに続く負の振れまでの間隔 | [間隔の上界と証明](main-theorem.en.md#ordered-excursions-for-the-factorial-lattice) | [c83a13a の系](https://github.com/sugish/cubic-lattice-oscillations/blob/c83a13a23862af61a1a5861ed862218125be4c0b/main-theorem.en.md#ordered-excursions-for-the-factorial-lattice) |

[English](README.md) · [研究の位置づけ](#研究の位置づけ) · [検算手順](REPRODUCE.md) · [独立した検証をお願いしたい点](#特に確認していただきたい箇所)

## 研究の位置づけ

数体の階乗とゼータ零点の関係には先行研究があります。Lamoureux は数体の階乗の漸近式をデデキントゼータ関数の零点と結び、Diaz と Normanyo はイデアルに値を取る階乗の一群について主項を明示しました。素数の個数については、Kisilevsky と Rubinstein がチェボタレフ集合の計数誤差の絶対値に下界を与え、Ng は今回と同じ二つの三次体で素数レースの密度を仮定付きで計算しています。[Lamoureux](https://digitalcommons.lib.uconn.edu/dissertations/412/)・[Diaz–Normanyo](https://arxiv.org/abs/2603.13720)・[Kisilevsky–Rubinstein の定理1](https://arxiv.org/abs/1112.4945)・[Ng の数表、§5.4.4](https://www.cs.uleth.ca/~nathanng/RESEARCH/phd.thesis.pdf#page=105)

本稿の格子指数は、非分岐で剰余次数が1の素イデアルの寄与をちょうど取り出します。このため、整数の小行列式から計算できる指数の誤差を、その体の Artin $`L`$ 関数の零点における $`\zeta`$ の値からも調べられます。Li の離散モーメントの手法と Gonek の停留位相評価を用い、上記の正負両方向の振動下界を、各体で無条件に、正規化した係数が少なくとも1となる形で導きました。[指数の等式と振動の証明](main-theorem.en.md)・[Li](https://doi.org/10.4153/S0008414X20000577)・[Gonek](https://people.math.rochester.edu/faculty/gonek/papers/5-MVZDrvs.pdf)

重みの定理では、$h=0$ での厳密な打ち消しと、固定した $h>0$ での両側振動から、減衰指数に応じた符号の変化を導きます。[Ng の素数レースとの比較](weight-literature.md)

## 元の階乗格子

$`q=23`$ では $`x^3-x-1`$、$`q=31`$ では $`x^3+x+1`$ の根を $`\alpha`$ とし、整数環を $`R=\mathbb Z[\alpha]`$ とします。$`n!`$ から $`q`$ の因子を取り除いた整数を $`M_n`$、$`(\alpha-j)`$ の $`j=0,\ldots,n-1`$ にわたる積を $`J_n`$ と置きます。格子は $`M_nR+J_nR`$ です。その指数は、素数ごとに三次合同式を解かずに整数の小行列式から求められます。

$`D_n=\log[R:M_nR+J_nR]-\log M_n`$ とすると、任意の $`0<b<1`$ に対し、次の二つの不等式がそれぞれ無限に多くの整数 $`n`$ で成り立ちます。

$$
D_n-c_qn>b\sqrt n\,\log\log\log n,\qquad
D_n-c_qn<-b\sqrt n\,\log\log\log n.
$$

冒頭の例で使う主項の傾きは $c_{23}\approx-1.91042113365394271$、$c_{31}\approx-1.78302610561450235$ です。それぞれ二つの区間計算法で照合しました。[中心定数の区間と再計算](REPRODUCE.md#interval-computations)

振動の証明には、対応する重さ1の $`L`$ 関数の零点 $`\rho`$ における $`\zeta(\rho)`$ の平均を使います。臨界線の右に $`\zeta`$ と共有しない零点がある場合と、それ以外の場合を両方扱います。上の式で得られる係数 1 の最適性は未確定です。[階乗格子の証明](factorial-oscillation-rate.md)・[零点での平均値](factorial-zero-moment.md)

判別式 $-23$ の体に対応する Artin $L$ 関数の GRH を仮定します。任意の固定した $0<b,\theta<1$ に対し、中心化誤差を $\sqrt n\log_3 n$ で割った値が $n_+$ で $b$ を上回り、続く $n_-$ で $-b$ を下回る整数対を取れます。$n_+\to\infty$ のとき、その間隔は $n_--n_+\ll_{b,\theta} n_+/(\log\log n_+)^\theta$ を満たします。[階乗格子についての系と証明（英語）](main-theorem.en.md#ordered-excursions-for-the-factorial-lattice)

## テータ係数を少し弱めると何が変わるか

最小公倍数の格子の、法に対する相対的な対数指数を $`P(x)`$、$`L^*`$ の係数を $`a(d)`$ とします。ここで $L^*$ は標準 Artin $L$ 関数から分岐素数のオイラー因子を除いたものです。重み付き和は $`S_h(x)=\sum_{d\le x}a(d)d^{-h}P(x/d)`$ です。$h=0$ では $S_0(n)/\sqrt n\to -L^*(1/2)<0$。固定した任意の $`h>0`$ で、上の階乗格子と同じ三重対数の振動下界が正負両側で成り立ちます。

対応する一つの $`L`$ 関数の GRH の下では、どの固定した $`h>0`$ でも $`S_h(n)>0`$ となる整数の下対数密度は正です。一方、$`h`$ をゼロに近づけると、その上対数密度は $`h`$ のどの固定冪よりも速くゼロに近づきます。零点の高さの線形独立性は使いません。重みを全て外した和の $`O_{\varepsilon,q}(n^{1/2+\varepsilon})`$ 評価は、全ての $`\varepsilon>0`$ について成り立つことが個別の GRH と同値で、未解決です。[重みと主定理](WEIGHTS.md)・[頻度の証明](weight-shift-distribution.md)・[無重みでの同値性](index-inversion.md)

## 手元で検算する

リポジトリのルートで次を実行すると、Python の標準ライブラリだけで、階乗格子の中心化誤差が初めて負になる位置まで全整数を検査し、各体8地点で元の格子の整数小行列式とも照合できます。最小公倍数格子については、2体・17種類の重み・258地点の **8,772 通り**で指数を厳密に比較します。

~~~sh
python -B verify.py
~~~

追加の区間計算では、両体の線形係数、低い零点、判別式 −23 の高さ 2,000 までの零点での混合平均を再現できます。振動定理の本体は紙上の証明です。Lean では、素数和の振動を入力に、重みが各点で 1 の点質量に近づくとき、すべての重みに共通する平方根上界が存在しないことを含む3補題を形式化しました。[再現手順と依存関係](REPRODUCE.md)・[Lean の3補題](WeightObstruction.lean)

## 初期の計算記録

判別式 −23 での階乗格子の指数の導出と、テータ持ち上げの探索記録は、当時のファイル名で参照できます。このうち有限ユニタリ群の研究は、その後独立したリポジトリで発展しました。[指数の導出](INDEX.md)・[テータ持ち上げの実験記録](RESULTS.md)・[有限ユニタリ群の初期例](finite/README.md)・[有限ユニタリ群の現行リポジトリ](https://github.com/sugish/finite-unitary-theta-stability)・[上流の Lean 定理との仮定の照合](upstream.md)

## 特に確認していただきたい箇所

本プロジェクトの検証ノートでは、零点上の混合平均について主項の符号と虚部の誤差を導き直し、平滑化で得た正負の振れが整数に戻っても保たれる条件を検証しました。各ノートに、出発点にした解析公式と、そこから導いた評価を記しています。[混合平均の再導出](review-mixed-moment.md)・[平滑化から整数に戻す手順](review-unsmoothing.md)

外部専門家による査読と、ここで示した振動下界の先行文献における優先関係は未確認です。特に次の三点についてご意見を歓迎します。

1. 格子指数から原始 $`L`$ 関数の対数微分に移る際の分岐素数の補正。[格子からの導出](factorial-oscillation-rate.md)
2. 混合平均の一次項の符号、および虚部の誤差が十分小さくなる箇所。[輪郭積分の計算](factorial-zero-moment.md)
3. 多数の零点の位相をそろえた後の尾の評価と、平滑化した値から実際の整数に戻る箇所。[振動の証明](factorial-oscillation-rate.md)

式や計算の食い違いにお気づきの際は、リリースタグまたはコミットと、該当する式またはコマンドを添えてお知らせください。[レビュー用の GitHub Issues](https://github.com/sugish/cubic-lattice-oscillations/issues/new)
