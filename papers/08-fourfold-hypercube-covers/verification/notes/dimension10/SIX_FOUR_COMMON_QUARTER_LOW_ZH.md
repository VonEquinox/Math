# 四张同原始四分母、两张半分母：两低原始的和只可能是0或高原始

设六坏高度 $(2,2,2,2,1,1)$，四高原始同 $A$，两低原始 $W,Z$，$T=W+Z$，好行为二进整。则 $T\in\{0,A\}$，而四高的模4项目类是同一类或准确的两对。与已排异原始双对（the different-mask kernel proof in dimension ten）及[八分母结果](SIX_FOUR_EQUAL_COMMON_LARGE_ZH.md)并用，全部候选 $(e,e,e,e,1,1)$ 都有此低原始限制，不论余奇分母。并未排这些候选。

写 $U_i=4a_i=U+2P_i$，$P_1=0$。仿[一个低行的直接展开](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B706.md#p-7b32f4344ef3cbca)，原射流清64倍后模8只剩 $e_3(U_i)+2(V+V')e_2(U_i)$，其中 $V/2,V'/2$ 是两低。新加的两低乘一高被4后还含 $\sum U_i$ （模2是四次 $A$），所以模8为0；各单低一次的贡献线性相加。令 $S=\sum P_i$，则 $e_3(U_i)=4U^3+6U^2S+8U e_2(P)+8e_3(P)$。先模4即得 $S$ 偶，再用 $e_2(U_i)\equiv2U^2\bmod4$ 得
\[
 F=\sum_{i=1}^4 a_i=U+S/2\text{ 整},\qquad \bar F=T.
\]
在精确 $U=0$ 用奇枢轴消元；三个非主高分子除2取模记 $p,q,p+q$，其和0来自 $S$ 偶。此时普通 $a_i$ 高≤1、$a_i^{[2]}$ 在准确零面也高≤1（其分子模2是 $A^2$）；$2a_i^{[3]}$ 高≤1。因此倍率8模2后只有选三张普通半行的三积。两个低行与三个残差给
\[
 p q(p+q)=(W'+Z')(p^2+pq+q^2)
\]
（撇为 $A=0$ 的限制；两个低的乘积乘三残差之和0）。若 $p,q$ 线性独立，右侧不可约的二元二次不可能整除三个线性因子的乘积；故相关。当 $T'\ne0$ 时更必 $p=q=0$，即四张高模4项目全同。此时选真实 $U$，任意 $A(x)=0$ 的布尔割，四张 $a_i(x)$ 是否半整完全相同，由 $q_U(x)=U(x)/2\bmod2$ 给定。若 $T(x)=1$，两低中又恰一张非整。$q_U(x)=1$ 将导致恰五个非整半数、其余行全二进整，被[标量三次模4](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B722.md#p-73fea0e9d86396a7)严格排除。故 $q_U$ 在 $\ker A$ 的 $T'=1$ 整个仿射超平面上为0。

真正的 $q_U$ 是物理 $U=0$ 上二次齐次曲率 $Q_A$ 的布尔评价，见[不可二变量化引理](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B710.md#p-5af73072be7f3d44)。二次布尔函数若在非零仿射超平面 $t=1$ 恒0，则至多依赖两个线性量：用该 $t$ 和补坐标 $y$ 的多线性形式写 $q=q_0(y)+t q_1(y)$，则 $q_1$ 至多一次且 $q_0=q_1$；$q(0)=0$ 使两者的常数项也为0。布尔二次和同维齐次二次形式一一对应（一次项以坐标平方替代），故 $Q_A$ 也只依赖 $t$ 与这一个线性量，与极大迹真实曲率引理矛盾。因此 $T'=0$，即 $T=0$ 或 $A$。相消后 $pq(p+q)=0$ 说明三个残差是三个0或两次同一非零量同一个0，高四物理项目模4至多两类、每类偶数次。
