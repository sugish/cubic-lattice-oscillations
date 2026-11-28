# 二つの素数和の平方根規模を超える振動

$`g_p`$ を $`x^3-x-1`$ の分解体における Frobenius、$`\tau`$ を $`S_3`$ の標準指標とする。23 を除いた素数に対し
```math
 P_\tau(x)=\sum_{p^k\le x}\tau(g_p)\log p,\quad
 \theta_\tau(x)=\sum_{p\le x}\tau(g_p)\log p,\quad
 \Psi(x)=\sum_{p^k\le x}\tau(g_p^k)\log p
```
とする。この三つの和のそれぞれについて、**無条件に**
```math
 \limsup_{n\to\infty}\frac{S(n)}{\sqrt n}=+\infty,\qquad
 \liminf_{n\to\infty}\frac{S(n)}{\sqrt n}=-\infty .
```
特に、最小公倍数を法とする格子、および素数の積を法とする格子の対数指数差は、ともに任意の固定倍の $`\sqrt n`$ を正負両方向に無限回超える。[格子との等式 (1), (5)](index-inversion.md)

実際、$`P_\tau(x)=\Psi(x)-\sqrt x+o(\sqrt x)`$ は互換における二乗の寄与から従う。また
$`P_\tau(x)-\theta_\tau(x)=\theta_\tau(\sqrt x)+O(x^{1/3}\log^2(2x))`$ である。三次体および有理数体の素イデアル定理を差し引けば $`\Psi(y)=o(y)`$ で、二次以上の素数冪は $`O(\sqrt y\log^2(2y))`$ に収まるため $`\theta_\tau(y)=o(y)`$。従って $`P_\tau,\theta_\tau`$ はともに $`\Psi`$ に対し、平方根で正規化するとバイアス $`-1`$ をもつ。[素数冪の比較](index-inversion.md)

## 臨界線より右に零点がある場合

$`S=\Psi`$ のメリン変換は $`Q(s)=-(L_\tau^*)'(s)/(sL_\tau^*(s))`$ で、$`L_\tau^*(s)=(1-23^{-s})L_\tau(s)`$。実点 $`s>0`$ ではエータ積の折り畳んだメリン積分が正であり、$`Q(s)`$ は正則である。非実零点 $`\rho=\beta+i\gamma`$ の留数は $`-m_\rho/\rho`$。実部 $`\beta>1/2`$ の零点が一つでもあれば、非負尾部のメリン変換に Landau の定理を用い、
```math
 \limsup_{x\to\infty}\Psi(x)/x^\beta\ge m_\rho/|\rho|,\qquad
 \liminf_{x\to\infty}\Psi(x)/x^\beta\le -m_\rho/|\rho|.
```
実際、片側を破る定数 $`C<m_\rho/|\rho|`$ を取ると、$`Cx^\beta\mp\Psi(x)`$ の非負な尾部は $`\Re s>\beta`$ で絶対収束する。その変換の $`s=\sigma+i\gamma`$ での絶対値を実点 $`\sigma`$ での値で抑え、$`\sigma\downarrow\beta`$ で留数を比較すると矛盾する。これで両方向の非有界性が従う。[Landau の比較の詳細](index-landau.md)

## すべての非自明零点が臨界線上にある場合

関数等式の対称性により、これで残りの可能性を尽くす。高さ $`T`$ を零点の高さから外し、$`A(u)=e^{-u/2}\Psi(e^u)`$ とおく。そのラプラス変換は $`Q(1/2+z)`$。$`\Re z\ge0, |\Im z|\le T`$ にある極の主要部を差し引くと正則になる。従って Ingham の定理 1 より、任意の実数 $`v`$ に対し
```math
 \liminf_{u\to\infty} A(u)\le H_T(v)\le\limsup_{u\to\infty} A(u),\qquad
 H_T(v)=2\Re\sum_{0<\gamma<T}\left(1-\frac\gamma T\right)
           \frac{-m_\gamma}{1/2+i\gamma}e^{i\gamma v}.
```
有限三角多項式は任意に遅い時刻に元の位相に近づくので、ここでは $`v<0`$ の値も使える。零点高さの有理線形独立性は要らない。[Ingham, Theorem 1](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1942.Ingham.pdf)

$`v=\pm1/T`$ を選ぶ。余弦項の絶対値は一様に $`\sum_{\gamma>0}m_\gamma/(1/4+\gamma^2)<\infty`$。正弦項は各 $`0<\gamma<T`$ で同符号で、$`v=-1/T`$ では正、$`v=1/T`$ では負となる。$`T/4<\gamma<T/2`$ に限れば $`1-\gamma/T\ge 1/2`$、$`\sin(\gamma/T)\ge\sin(1/4)`$ なので、一項の絶対値は $`\gg m_\gamma/T`$。重複度込みの正の零点数は $`N^+(t)=(t/\pi)\log t+O(t)`$ であり、この範囲には $`\gg T\log T`$ 個ある。よって $`H_T(-1/T)\to+\infty`$、$`H_T(1/T)\to-\infty`$。$`\Psi(x)`$ は整数間で一定で、$`x/\lfloor x\rfloor\to1`$ だから整数列でも結論は同じである。[Lagarias, Theorem 2.1(4), (2.11)](https://arxiv.org/pdf/math/0404394)

## 有限の高さだけで得られる振幅

有限の帯域で極をすべて認証すれば、同じ Ingham の不等式をその帯域に適用できる。高さ 80,000 の完全表では正の零点はすべて単純である。各区間で $`-1/\rho`$ と三角関数を Arb で囲い、正負の高さを組にして加えた。次表は $`P_\tau,\theta_\tau`$ に対応する $`H_T(v)-1`$ である。[認証表と完全性の証跡](index-partial-variance.md)・[計算コード](weight_prime_zeros.py)

| $`T`$ | 正の零点数 | $`v`$ | $`H_T(v)-1`$ |
|---:|---:|---:|---:|
| 400 | 602 | $`-4/400`$ | $`2.11889454889733\pm1.15\times10^{-9}`$ |
| 400 | 602 | $`4/400`$ | $`-4.40150714246651\pm1.15\times10^{-9}`$ |
| 80,000 | 255,148 | $`-5/80000`$ | $`6.79381196361826\pm1.60\times10^{-10}`$ |
| 80,000 | 255,148 | $`5/80000`$ | $`-9.13233388278143\pm1.60\times10^{-10}`$ |

高さ 80,000 の証人からだけでも、両方の素数和に対し、$`S(n)>6.7938\sqrt n`$ および $`S(n)<-9.1323\sqrt n`$ がそれぞれ無限回成立する。ここで得たのは上下極限の評価であり、最初にこの高さを超える整数 $`n`$ は算出していない。

## GRH 下で固定閾値を超える整数の下対数密度

$`L_\tau`$ の GRH のもとでは、$`\Psi(e^u)e^{-u/2}`$ は、零点の有限和を平均二乗の意味で近づけて得られる。正の零点高さに対する位相 $`z(u)=(e^{i\gamma u})_\gamma`$ の閉包を $`K`$ とする。有限和の平均二乗は $`K`$ の Haar 確率測度に関する二乗積分に一致するので、対応する極限を $`F\in L^2(K)`$ と書ける。$`P_\tau(n)/\sqrt n`$ と $`\theta_\tau(n)/\sqrt n`$ の対数極限分布は、いずれも $`F-1`$ によるこの測度の像である。[素数和の平均二乗とバイアス](weight-prime-bias.md)

積分 1 の非負核 $`k_T(t)=\frac{T}{2\pi}(\sin(Tt/2)/(Tt/2))^2`$ を $`t\mapsto z(t)`$ で $`K`$ に移す。$`F`$ とこの測度との畳み込みは、各周波数 $`\gamma`$ を $`(1-|\gamma|/T)_+`$ 倍するので有限多項式になる。$`z(v)`$ 上のその値は $`H_T(v)`$ である。仮に $`F\le C`$ がほとんど至る所で成り立てば、Haar 測度の平行移動不変性と Fubini の定理から畳み込みもほとんど至る所で $`C`$ 以下。有限多項式は連続で Haar 測度は全台を持つため、これは $`K`$ 全体で成り立つ。しかし $`H_T(-1/T)\to+\infty`$ である。下側には $`H_T(1/T)\to-\infty`$ を用いる。

従って任意の固定 $`B>0`$ に対し、この極限分布は $`(B,\infty)`$ と $`(-\infty,-B)`$ のそれぞれに正の質量を与える。開集合に対する弱収束の下界により、$`S=P_\tau,\theta_\tau`$ の双方について、$`S(n)>B\sqrt n`$ と $`S(n)<-B\sqrt n`$ を満たす整数の下対数密度はそれぞれ正である。各閾値の境界点での無原子性はこの結論に必要ない。

```powershell
uv run --no-project --with python-flint==0.9.0 python -B weight_prime_zeros.py
```
