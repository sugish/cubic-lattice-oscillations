# 判別式 −23 における二段のテータ持ち上げと局所可除性

対象は `lsernau/grh-lean` のコミット `72fead102f663d5c7a407964a13dc0cf9d977207`。ここで得られる具体的な値は、補助素数 5 における各イデアル類の CM テータ関数の 6 階微分の付値 0 である。13 と 59 の類の違いを保った二段の保型テータ持ち上げに対する正の可除指数は未証明である。

## 全体定理の適用条件

| 条件 | −23・二段での判定 |
|---|---|
| 上流の基礎体 | `New.Parameters` は $`18480\mid q_0`$ かつ $`q_0\mid 2(d+1)`$ を要求する。$`d=23`$ では $`18480\nmid48`$。上流は $`64<d`$ も証明する。[パラメータ定義](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Reduction/Data/FieldsAndPlaces.lean#L58-L75)・[下限](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Reduction/Data/FieldsAndPlaces.lean#L135-L140) |
| 上流の鎖全長 | 全ての許容データ $`D`$ で $`10000\le D.m`$。一般の二つの核を合成する演算には二段を指定できる。上流の許容データで二段目までを考える場合も、全長は依然として $`D.m\ge 10000`$。[全長の下限](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Reduction/Data/Magnitudes.lean#L429-L438)・[任意の長さの合成](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Objects/LiftChains.lean#L55-L68) |
| 局所素数 | $`-23\equiv 4^2\pmod{13}`$、$`-23\equiv 6^2\pmod{59}`$ で両素数とも分裂する。固定体の局所定数は $`\gamma_{13}=\gamma_{59}=0`$。上流の許容データにも `gain_eq_zero` があり、対応する基礎体で分裂する素数の gain は 0。$`-23\equiv2\pmod5`$ は非平方なので 5 を独立の惰性補助素数に取れる。[局所定数](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Lib/CM/FormalGroup/PrimeNotation.lean#L125-L141)・[gain の消滅](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Size/Estimates.lean#L90-L98) |

## 一段・二段で実際に必要な補題

1. **一段目と二段目。** `New.Data.mem_raises_neg_divisibilityBound` を $`j=0,1`$ に使う。同じ定理が各 $`X_j\to X_{j+1}`$ に適用される。入力は許容データ、$`\ell`$ 進埋め込み、$`\chi_K(\ell)\ne 1`$、捻り $`\vartheta`$、および `standardData (D.homX j) 1` に属する Schwartz データ。結論は各局所核の作用がゲージを最大 $`\ell^{-B_j}`$ 倍するという不等式で、$`B_j=D.\mathrm{divisibilityBound}(\ell,j,\varnothing)`$。この指数は予測値から次元と重みに依存する損失を引く。正値性には別の評価を要する。[一段の補題](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Divisibility/ValuationAtNonSplitPrimes.lean#L62-L75)・[損失を含む式](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Kernels/ThetaLiftGauge.lean#L327-L347)
2. **合成。** 一般定理 `apply_kernelProduct_le_prod_mul` は体 $`E`$、核、各段のゲージとその評価を入力に取る。二段なら局所核の積の評価は $`\ell^{-(B_0+B_1)}`$ となる。大域的な類和についてこの評価を引き継ぐ上流の一つの方法は、データの共同不変性と自由なレベルを示して類和を分母のない有限和にし、係数の $`\ell`$ 進整性を確かめること。全長 $`D.m`$ の制限付き鎖にはさらに $`\ell\nmid\operatorname{normQ}(\vartheta)`$、$`\ell\ne N`$、整な始域形式を使う。[核の積の一般定理](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Objects/LiftChains.lean#L295-L307)・[類和への移行](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Objects/LiftChains.lean#L218-L232)・[制限付き鎖の評価](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Divisibility/LocalDivisibility.lean#L138-L154)
3. **イデアル類指標と分母。** 上流の $`j\to j+1`$ の核は $`\mu^0_{j+1}\vartheta^{j+1}`$ の階数による捻りを使う。$`\vartheta`$ は $`E`$ 上の $`U(1)`$ の重み 0 の保型指標で、局所の tame part と有限集合 $`Q`$ を備える。固定体 $`K`$ の類群指標をこのデータに実現し、その Hecke 作用が持ち上げ後も追跡できることは別途示す必要がある。$`C_3`$ の指標射影の分母 3 は $`\ell=5`$ で単元なので射影自体は 5 進整。上流の整構造は正規化真空の整係数平行移動の張る格子、および Weyl ゲージが 1 以下の始域形式である。射影と各段の核との同変性、初期ベクトルの整性、類和の安定化群の分母、最終ベクトルの非零性は独立に確認する必要がある。[核の二指標](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Objects/Columns.lean#L842-L864)・[捻りの定義](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Reduction/Data/LevelAndTwists.lean#L256-L285)・[標準データ](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Derivatives/Vacuum/IntegralVacuum.lean#L331-L344)・[整な始域形式](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/UpperBound/Divisibility/MarkedPrimes.lean#L72-L76)

## 固定体で実際に使える局所計算

$`23`$ は $`8`$ を法として $`7`$ に合同な素数である。$`K=\mathbf Q(\sqrt{-23})`$ の任意の非零分数イデアルは、複素スカラー倍により上流の正規化された CM 格子 $`C`$ として実現できる。ここで $`\theta_C(z)`$ は格子のシグマ関数を 2 等分点に平行移動し、$`\theta_C(0)=1`$ とした一変数関数である。上半平面上のイデアル類のテータ級数の Fourier 係数とは異なる変数を扱う。[格子の存在](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Lib/CM/GoodReduction.lean#L160-L167)・[テータ関数の定義](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Lib/CM/Sigma/Basic.lean#L738-L741)・[原点での値](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Lib/CM/Sigma/ThetaSections.lean#L79-L84)

**紙上での帰結。** 5 進埋め込みを固定し、$`v_5(5)=1`$ とすると、各 $`C`$ について $`v_5(\theta_C^{(6)}(0))=0`$。従ってこの 6 階微分には、全ての類で共通に追加できる因子 5 がない。

実際、上流の一曲線定理は上記の $`C`$ に直接適用できる。$`v_5(\varpi)=1/24`$、$`W,\Xi\in\mathcal O_{\mathbf C_5}[[z]]`$、$`\Xi(0)=0`$ で、

```math
\theta_C(\varpi z)= W(z)\exp(c\Xi(z)),\qquad c=\varpi^6/5,\qquad v_5(c)=-3/4 .
```

$`\Xi`$ の次数 6 未満の係数は 5 の倍数、次数 6 の係数は単元である。これは定理の合同式で最小次数 $`(5^1+1)5^0=6`$ が一度だけ現れ、その係数が単元になるためである。$`W(0)=1`$。次数 6 未満の $`c\Xi`$ を $`H`$ とおくと各係数の付値は $`1/4`$ 以上。$`v_5(k!)\le k/4`$ により $`\exp H`$ は整係数である。従って $`[z^6]\theta_C(\varpi z)`$ は $`c[z^6]\Xi`$ と整元の和で、その付値は $`-3/4`$。変数を戻すと $`[z^6]\theta_C(z)`$ の付値は $`-3/4-6/24=-1`$。$`v_5(6!)=1`$ を加えると結論を得る。これは各格子の定理からの導出で、類指標で重み付けした和では、同じ付値の項どうしが相殺し得る。[一曲線の標準形・単元条件](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/New/Derivatives/FormalGroup/Exponent.lean#L693-L710)・[惰性素数のスケール](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Lib/CM/FormalGroup/PrimeNotation.lean#L97-L111)

5 での計算は可除性を見る場所を決める。13・59 に由来する類の情報を読めることを示すには、両方の Hecke 作用に関する同変性と対象の非消滅を確認する必要がある。特に惰性素数 5 の上の素イデアルは主イデアル $`(5)`$ 自身で、類指標はどれもここで 1 を取る。5 の局所類指標値だけでは両者を識別できない。本文で引用した Lean 宣言は固定コミットのソースで確認した。6 階微分の帰結は上記の紙上計算であり、新しい Lean ファイルによる検証は行っていない。
