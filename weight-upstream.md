# 指定版 grh-lean の定理が扱う指標と三次体に残る条件

ローカルの HEAD は $\mathtt{72fead102f663d5c7a407964a13dc0cf9d977207}$。このコミットの読みやすい版の公開主定理は5本で、2本が Riemann ゼータ関数、3本がすべての正整数 $N$ に対する $\mathtt{DirichletCharacter\ \mathbb C\ N}$ の $L$ 関数を扱う。特に $\mathtt{LFunction\_ne\_zero\_of\_half\_lt\_re}$ は $\Re s>1/2$ の非消滅を与え、自明指標の $s=1$ を除く。公開側は三つの基本公理だけへの依存と機械検査の結果を報告している。今回の確認範囲は固定コミットの宣言と型で、Lean 全体の再ビルドは行っていない。[定理の型](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Statements.lean#L6-L16)・[五つの宣言](https://github.com/lsernau/grh-lean/blob/72fead10/grh/src/Main.lean#L4-L22)・[上流の検査報告](https://github.com/lsernau/grh-lean/blob/72fead10/grh/README.md)

$q=23,31$ とし、$F$ を対象三次式の分解体、$E=\mathbf Q(\sqrt{-q})$ とする。$\operatorname{Gal}(F/\mathbf Q)=S_3,\ \operatorname{Gal}(F/E)=A_3$。$A_3$ の非自明な位数3指標 $\lambda$ について、$\tau=\operatorname{Ind}_{A_3}^{S_3}\lambda$ は標準二次元表現で、$L_{\mathbf Q}(s,\tau)=L_E(s,\lambda)$。右辺の一次指標は $E$ のイデアル類群の指標である。上流の Dirichlet 指標が直接与えるのは、例えば $E/\mathbf Q$ の二次指標 $\chi_{-q}$ についての非消滅である。[両体の類指標とテータ係数](index-second-field.md)

**任意の導手を許しても、$L_{\mathbf Q}(s,\tau)$ の良いオイラー因子は、有限個の通常の $L_{\mathbf Q}(s,\chi_j)$ の積や商の因子とは一致しない。** すべての $\chi_j$ の法の公倍数を $m$、$A=\mathbf Q(\zeta_m)$、$G=\operatorname{Gal}(FA/\mathbf Q)$ とする。制限 $\pi_F:G\to S_3$ は全射なので $\pi_F([G,G])=[S_3,S_3]=A_3$。一方 $[G,G]$ は可換拡大 $A$ 上で恒等的に作用する。従って $A$ 上で恒等的、$F$ 上で3サイクルとなる $g\in G$ が存在する。これには $F$ と $A$ の線形無関連性を要しない。

Chebotarev の定理を $FA/\mathbf Q$ の恒等共役類と $g$ の共役類に適用すると、各類に属する良い素数が無限に存在する。両類とも $p\equiv1\pmod m$ で、すべての $\chi_j(p)=1$。有限積 $\prod_j L(s,\chi_j)^{n_j}$, $n_j\in\mathbf Z$ の $p^{-s}$ の局所一次係数は一律に $\sum_j n_j$ となる。標準表現では二つの類でそれぞれ $2,-1$ なので矛盾する。有限個のオイラー因子を変更しても同じである。右半面の関数としての同一視にも、絶対収束域でのディリクレ係数の一意性から同じ障害がある。[Chebotarev の密度定理](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec28.pdf)

**今回の研究への帰結。** 固定コミットの定理を前提にすれば、二次指標 $\chi_{-23},\chi_{-31}$ だけを仮定した二体間の補正差の評価には、その仮定を適用できる。論文上の明示公式から補正差までの導出は紙上の証明である。一方、最小公倍数格子の無重み和 $P_\tau(N)=O_\varepsilon(N^{1/2+\varepsilon})$ は $L_{\mathbf Q}(s,\tau)$ 自身が $\Re s>1/2$ に零点を持たないことと同値で、この条件は未証明である。全テータ係数を掛けた幾何学的相殺や有限検算から、その無重み評価はまだ得られていない。[二次指標だけを必要とする補正差](index-second-field.md)・[無重み和の同値条件](index-inversion.md)

## 別プロジェクトの数体版との照合

JoseBrox/GRH_distillation の Hecke 版も調べた。固定コミット $\mathtt{cb86f1ca250903bd5930a3d2116c74344691e883}$ の移送命題2.1は、指標の切り出す拡大が $\mathbf Q$ 上アーベルという条件を置く。今回の二体の位数3類指標ではその拡大のガロア群は $S_3$ となる。同プロジェクトの非可換三次例は $x^3-2$、二次部分体は $\mathbf Q(\sqrt{-3})$。この例でもエータ積の正値性から実零点を扱い、複素零点を排除する窓内の素数和評価は未解決と明記している。従って今回の条件付き部分には、引き続きそれぞれの $L_\tau$ の GRH が必要である。[移送命題](https://github.com/JoseBrox/GRH_distillation/blob/cb86f1ca250903bd5930a3d2116c74344691e883/hecke/notes/lsernau-transfer-plan-2026-11-26.md#L60-L89)・[三次体ベンチマーク](https://github.com/JoseBrox/GRH_distillation/blob/cb86f1ca250903bd5930a3d2116c74344691e883/hecke/paper/main.md#L354-L406)・[未解決の評価](https://github.com/JoseBrox/GRH_distillation/blob/cb86f1ca250903bd5930a3d2116c74344691e883/hecke/notes/open-frontier.md#L57-L68)
