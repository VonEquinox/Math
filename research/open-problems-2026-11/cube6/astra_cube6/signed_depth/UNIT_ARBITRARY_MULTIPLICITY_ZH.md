# 单位权面就能产生任意最小倍率，且“至少覆盖”也无法绕开

**主定理。** 对每个 $d\ge2$，令 $n=4d-3$。有显式的正整数非均匀需求向量 $g=(g_v)_{v\ne0}$ 和正整数 $m$，使得：

* 非负有理实系数的**单位权**超平面可用总质量 $m$ 精确实现 $g$；
* 记 $F_n(h)$ 为用任意不过原点的实仿射超平面、多重使用，逐点**至少**覆盖整数向量 $h$ 的最少张数。对每个 $s\ge1$，
\[
 \boxed{\quad F_n(sg)=sm\quad\Longleftrightarrow\quad d\mid s.\quad}
\]
若 $d\nmid s$，则至少要 $sm+1$ 张。本定理没有宣称非整倍数时一定仅差一张。将非均匀需求的最低值调至任意大都可做到。
* 如果要求精确命中且记张数，$(m,g)$ 在单位列的有符号整数格内，并是一个最小实现倍率恰为 $d$ 的孔。允许所有实超平面亦不改变这个倍率。

它把[全实面 Catalan 构造](ARBITRARY_SATURATION_ZH.md)加强到全用单位面；后者沿另一个维度界能得到指数大小的具体倍率。两者都不是在更改等重覆盖 $f(n,k)$ 的答案。

## 一、配对符号构造

取 $b=2d-2$，$q=2b+2=n+1$ 个标号，分成配对 $\{u_i,v_i\}$（$1\le i\le b$），另有 $c,c'$。对每个 $\varepsilon\in\{\pm1\}^b$，在第 $i$ 对放法向 $(\varepsilon_i,-\varepsilon_i)$，在余两处都放 $+1$。把这个 $q$ 元向量记作 $a^\varepsilon$，$\sum a_i^\varepsilon=2$，定义 $J_\varepsilon=1_{\sum_i a^\varepsilon_i z_i=0}$。这是原点外的真实超平面，增广系数为 $\pm1$ 且和2，故其调和权正好为1。亦可查 [Das–Djaljapayan–Lin–Yu, Theorem 3](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v33i4p37/pdf) 的单位权刻画。记 $\sigma_\varepsilon=\prod_i\varepsilon_i$，取
\[
 x_\varepsilon=1+\sigma_\varepsilon/d,qquad
 (m_0,g_0)=\sum_\varepsilon x_\varepsilon(1,J_\varepsilon).
\]
这 $2^b$ 张面两两不同，$m_0=2^b$ 是整数，因为 $\sum\sigma_\varepsilon=0$；每个有理重数均为正且最简分母为 $d$。

**为什么每行的命中数却是整数？** 只需考察 $S(z)=\sum_\varepsilon\sigma_\varepsilon J_\varepsilon(z)$。若某对 $z_{u_i}=z_{v_i}$，改变 $\varepsilon_i$ 不影响命中、但使符号取反，故 $S(z)=0$。若所有对均异号，令 $w_i=\varepsilon_i z_{u_i}$。命中条件是
\[
 2\sum_{i=1}^b w_i+z_c+z_{c'}=0.
\]
因 $b$ 偶，若 $z_c=z_{c'}$ 则无解；若二者相反，须恰有 $b/2$ 个 $w_i=-1$。此时每个命中的 $\sigma_\varepsilon=(\prod_i z_{u_i})(-1)^{b/2}$ 相同，一共 $\binom b{b/2}$ 个。因
\[
 \binom{2d-2}{d-1}
 =d\left(\binom{2d-2}{d-1}-\binom{2d-2}{d-2}\right)=d\,\mathrm{Cat}_{d-1},
\]
交替和被 $d$ 整除。常整数权部分本来就是整张面，故全部 $g_0(z)\in\mathbb Z_{\ge0}$。

## 二、为什么必须整整放大 d 倍

此处 $q=2r$，$r=b+1\ge3$。每张 $J_\varepsilon$ 的负号有 $b=r-1$ 个，所以恰属[尖锐 Walsh 不等式](WALSH_FACES_ZH.md)的**负侧等号面**。即使允许所有实超平面，任何同一齐次向量的非负表示也只能用该面内的列；而[高阶单纯性定理](ARBITRARY_SATURATION_ZH.md#一六阶开始两个-walsh-面都是单纯锥)说明所有切片（包括本构造没有选取的）与切边系数唯一。故 $s(m_0,g_0)$ 的实际整面重数只能为 $s(1\pm1/d)$，必要 $d\mid s$。反面 $d\mid s$ 时这些系数就是需要的非负整数。若需 $g$ 全正，向原组合加 $t$ 套整个完全图的切面：每个非平凡分割新增 $t|S|(q-|S|)\ge t(q-1)$ 命中。切边也是单位面并处于同一暴露面，不动任何已强制的有理系数，故最小倍率不变。在更高维选择未在标号集 $Q$ 中的系数为零，判定同样成立。

**“至少覆盖”并不比精确等号容易。** 赋给原 $n$ 维每个非零点 $v$ 调和权 $w_v=1/(|v|\binom n{|v|})>0$。按[原论文 Theorem 2](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v33i4p37/pdf)，每张实面的权至多1，只要是本构造的单位面则等于1，故 $w\cdot g=m$。若某些 $s m$ 张面逐点覆盖 $h\ge s g$，则
\[
 sm\ \ge\ w\cdot h\ \ge\ s\,w\cdot g=sm.
\]
每个 $w_v>0$，所以必须 $h=sg$ 且每张面都重为1，回到刚才的严格整性判定。更少的张数则连调和下界都不够。

若使用术语“单位半群的孔”，须另检单位整格：整数 $g$ 已有 $w\cdot g=m\in\mathbb Z$，故由[一星列整格定理](../../astra_max_plane/QUESTION14_15_ZH.md)是单位列的有符号整数和；所有单位列净权为1，因而净张数自动为 $m$。全实面整格也可直接用空迹及任意单个顶点的迹生成。这个格条件对“至少覆盖”的定理本身不是前提。

## 三、适用范围与另外两个参数选择

同一配对证明对任意偶数 $b\ge2$、任何 $d\mid\binom b{b/2}$ 均有效；取 $d=\binom b{b/2}$ 可在维数 $2b+1$ 给出已全为单位面、需求可取全正的**指数级最小倍率**。若 $b\ge3$ 为奇数，末两位同号时 $\sum w_i=\pm1$，命中数为 $\binom b{(b-1)/2}$，每张的交替符号仍恒定；末两位异号则无解。因此凡 $d\mid\binom b{\lfloor b/2\rfloor}$ 均可取同一构造，$n=2b+1$。例如当 $d$ 是奇数可取 $b=d$，因为 $\gcd(d,(d-1)/2)=1$ 及 $\binom d t=(d/t)\binom{d-1}{t-1}$，得更小的 $n=2d+1$。

这里的 $g$ 确实会随顶点而变；新现象是精确保持**固定的非均匀需求方向**，某些无穷多倍数不能达到分数最优值。它与固定维数、各点相同需求的最终公式不矛盾。

[全原生复验](verify_unit_trade.py) 不调用优化器并逐个标号点核对交替抵消、正覆盖、真实权与最小分母。大维情形的证明是上面的组合恒等式，而非抽样。

## 四、非均匀需求的最小最终加法周期也恰为 $d$

记 $\Delta_s=F_n(sg)-sm$。叠加那份 $d$ 倍精确覆盖给 $\Delta_{s+d}\le\Delta_s$。每个模 $d$ 余数类上的非负整数列终会恒定，故 $\Delta_s$ 最终以 $d$ 为周期。零项恰是 $d$ 的倍数，任何最终周期 $p$ 必须保持这些零项，故 $d\mid p$。因此**最小最终周期恰为 $d$**，不是只给了某个周期上界。换言之，非均匀情形即使分数最优张数的斜率 $m$ 本身已经是整数，真正最少张数仍可以有任意规定的最小最终周期。

有一个不需计算的加法缺口界。设 $t=s\bmod d$，$B=\binom b{\lfloor b/2\rfloor}$。在这 $s$ 次基线中，把 $s/d$ 取最近整数 $h$，使用 $s+h\sigma_\varepsilon$ 张 $J_\varepsilon$；这些是非负整数，总张数仍为 $sm$，另加背景切图同原构造。逐点误差只有 $(s/d-h)S(z)$，而所有 $S(z)\ne0$ 处必然由同一个固定切面 $C_{u_1v_1}$ 命中，且 $|S(z)|=B$。故补重复的同一张切面便得
\[
0\le\Delta_s\le(B/d)\min(t,d-t).
\]
一开始就以无背景版本计数时基线的 $m$ 是 $2^b$；有背景时同时放入相应完整切图，计入同一 $m$。例如 $b=d=2$ 或 $b=d=3$ 时 $B=d$，非倍数时 $\min(t,d-t)=1$，遂得到每一倍数 $s$ 的完全精确公式 $F_n(sg)=sm+1_{d\nmid s}$，无需等待最终阶段。
