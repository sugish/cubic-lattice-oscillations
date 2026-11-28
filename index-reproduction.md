# 階乗格子の有限検算を再現する

リポジトリのルートで `python -B verify.py` を実行すると、標準 Python で二つの体・17種類の重み・258地点、計8,772通りの厳密照合ができます。中心係数、零点、有限の混合一次モーメントを再計算するには次を実行します。初回は `uv` が必要なパッケージを取得します。[再現手順と期待値](REPRODUCE.md)

~~~sh
uv run --no-project --python 3.13.15 --with python-flint==0.9.0 python -B verify.py --extended
~~~

## 判別式 −23 の追加検算

| 再計算する量 | 参照値 | スクリプト |
|---|---|---|
| 初めて負になる点 | $`W_{584}>0`$、$`W_{585}<0`$。$`W_N+\zeta(1/2)`$ の初回負値は $`N=96`$。 | [index_excursions.py](index_excursions.py) |
| 高さ400の零点とフェイェール和 | 互いに交わらない602区間の符号反転と、偏角原理で数えた602個が一致。指数用の和は選んだ二つの位相で $`<-1.823`$、$`>4.546`$。 | [index_ingham.py](index_ingham.py) |
| 一零点とリース積 | $`\lvert\zeta(\rho)/\rho\rvert>0.1470986973473288006644`$。15因子の有限和は下側 $`<-0.26441`$、上側 $`>3.18512`$。 | [index_zero.py](index_zero.py)・[index_riesz.py](index_riesz.py) |
| 最小公倍数を使う格子 | $`1\le N\le1024`$ と $`N=4096,8192`$ の1,026地点で有理数が一致。 | [index_lcm.py](index_lcm.py) |

追加検算はそれぞれ個別に実行できます。例として、高さ400の検算はテータ級数から区間を再計算します。

~~~sh
uv run --no-project --python 3.13.15 --with python-flint==0.9.0 --with numpy==2.5.5 python -B index_ingham.py
~~~

これらの整数計算と区間計算が確かめるのは有限の値です。無限回の符号変化への議論と、その後の三重対数規模への強化は証明ノートにあります。[有限帯域からの振動](index-landau.md)・[主定理](factorial-oscillation-rate.md)
