# 顶次白射流的完全交 socle：Guardo–Van Tuyl Remark 2.3 的全参数证明

**原问题。** [Guardo–Van Tuyl, *Some results on fat points whose support is a complete intersection minus a point*，2005，Remark 2.3，第263页](https://ms.mcmaster.ca/~vantuyl/papers/ciminuspt.pdf#page=5) 根据计算提出：平面完全交 $CI(a,b)$，$a<b$，每个点均为 $m$ 重时，删掉一整个 $m$ 重点，Hilbert 函数恰从次数 $am+b-2$ 才开始不同。原文 Theorem 2.2(2) 在额外假设 $m(a+1)-3<(m-1)b$ 下给出结论，$m=1,2$ 也已知。下述论证不限制为直线格、不要求一般位置、没有重数上界；两曲线要横截，有 $ab$ 个互异点。它也给出高维推广及首跳的精确大小。本稿给出独立证明，不以没检索到后续文章证明为优先权凭据。可对照[Guardo–Marino–Van Tuyl, J. Algebra 2010](https://arxiv.org/abs/0902.3030)，其主要设定只降低白点一重，和整点删除不同；[Cooper–Guardo 2015 报告第504–505页](https://ems.press/content/serial-article-files/46557#page=16) 给出了 $b\ge a+1,m\le b-1$ 的一般分裂格更完整之自由分辨率。

## 1. 定理

设 $X\subset\mathbb P^n$ 是 $F_1=\cdots=F_n=0$ 的约化零维完全交，各点横截，$a_i=\deg F_i,\ a_1\le\cdots\le a_n$。在代数闭域上工作；证明不涉及除以特征。记 $Z=mX$，$Y=m(X\setminus\{P\})$，白点 $P$ 在 $Y$ 上**无任何条件**。若 $a_n>a_1$，则
\[
 H_Z(t)=H_Y(t)\quad\Longleftrightarrow\quad
 t<D_*,\qquad D_*=(m-1)a_1+\sum_{i=1}^n(a_i-1).                    \tag{1}
\]
这里 Hilbert 函数是齐次坐标环各次数的维数，$H_Z-H_Y=\dim(I_Y/I_Z)_t$。任意 $t\ge D_*$ 用同一个首次出现的式乘一个在 $P$ 非零的适当次数线性式即可保持非零差异。如果跨度 $a_n-a_1\ge2$，设 $r=|\{i:a_i=a_1\}|$，则
\[
 H_Z(D_*)-H_Y(D_*)=\binom{m+r-2}{r-1}.                              \tag{2}
\]
平面 $a<b$ 得 $D_*=am+b-2$，正是原文的全部命题。$b\ge a+2$ 时首次跳跃恰一维；$b=a+1$ 时一般不必一维，见§5。

## 2. 局部顶层必须付出的全球次数

换仿射图使 $X$ 全在图内，$P=0$。在每个 $Q\in X$，$s_i=F_i$ 是局部坐标。设 $f\in (I_Y\setminus I_Z)_D$，它在 $P$ 的最低阶 $e<m$；任选非零最低单项 $s^\gamma$，$|\gamma|=e$。令 $h=m-1-e$；取仿射一次式 $L$，其在 $P$ 的一次射流等于 $s_n$ 的一次射流。置
\[
 \beta=\gamma+h\mathbf e_n,\quad J=(F_1^{\beta_1+1},\ldots,F_n^{\beta_n+1}).
\]
在每个 $Q\in X$ 的 $J$-局部代数中，最高非零总阶等于 $|\beta|=m-1$，顶层是一维，由 $s^\beta$ 生成。在其它点，$fL^h$ 阶至少 $m$，故在这个代数中为零；在 $P$，总阶 $m-1$ 的层是 $s_n^h$ 乘 $f_e$，模 $J$ 后只剩所选的非零单项倍数 $s^\beta$。因此 $fL^h$ 是仅在白点处非零的局部 socle 元，即乘任一过白点的线性式均为零。

**次数引理。** 设齐次完全交零维理想 $J=(K_1,\ldots,K_n)$，$\deg K_i=d_i$。若齐次式 $B$ 在其某一点局部代表非零 socle，在所有其余支撑点均为零，则
\[
                        \deg B\ge\sum_{i=1}^n(d_i-1).                \tag{3}
\]
证明：在 $A=\Bbbk[x_0,\ldots,x_n]/J$ 中取一次式 $z$ 在全部支撑点非零。$A$ 是一维 Cohen–Macaulay，故 $z$ 非零因子，且去齐次化能检测齐次类是否为零。在 $A$ 中除尽 $B$ 能除掉的 $z$，取到本原齐次 $B'$，其模 $z$ 类不为零。$n$ 个线性独立的过 $P$ 的一次式与 $z$ 构成全部线性式的基；每一个都湮灭 $B$，因 $z$ 正则也湮灭 $B'$，故 $B'\bmod z$ 落入 Artin 完全交 $A/(z)$ 的 socle。后者的一维 socle 全部位于次数 $\sum(d_i-1)$。这个标准事实可由 $K_1,\ldots,K_n$ 在消去 $z$ 后的 Koszul 自对偶解析得出：最后一项是 $S'(-\sum d_i)$，而对 $n$ 元多项式环 $S'$，最后的 Tor 等于 socle 平移 $n$；故仅有此一次数。由 $\deg B\ge\deg B'$ 得(3)。

用(3)于 $B=fL^h$，便得到关键**逐单项**界
\[
 D\ \ge\ \sum_i(a_i-1)+\sum_i a_i\gamma_i+(a_n-1)(m-1-e).          \tag{4}
\]
在复数域也可把(3)替换成射影全局留数定理：红点全部零，白点 socle 留数非零；若 $D+h\le\sum_i (\beta_i+1)a_i-n-1$，全局留数又应为零，矛盾。

## 3. 首次分歧及首跳证明

因 $a_n-1\ge a_1$，(4)至少为
\[
 D_*+(a_n-a_1-1)(m-1-e)+\sum_i(a_i-a_1)\gamma_i .
\]
这证明(1)的下界。为证达到，写 $F_i=\sum_j x_j A_{ij}$，$P$ 为原点，$\deg A_{ij}\le a_i-1$。令 $T=\det(A_{ij})$。在 $X\setminus\{P\}$ 的非零向量 $x$ 被矩阵 $A$ 湮灭，故 $T=0$；在 $P$，$T(P)$ 正是非零的 Jacobian。其次数至多 $\sum_i(a_i-1)$，在齐次化后 $F_1^{m-1}T$ 恰有白阶 $m-1$，红阶均至少 $m$，达到(1)。

当跨度至少2，$D=D_*$ 时，等号迫 $e=m-1$，并且 $f$ 的**每个**最低阶单项只含次数为 $a_1$ 的那 $r$ 个局部坐标。这把白射流像嵌入 $r$ 变量的 $m-1$ 次齐次式空间。该空间的每个单项都由 $T\prod_{i\le r}F_i^{\gamma_i}$ 实现，各自首项在 $P$ 线性独立，正好给(2)。

## 4. 平面的两个纯数值例子

$CI(3,5),m=10$：首次分歧 $33$ 次，且恰一维。$CI(3,4),m=10$：首次分歧 $32$ 次；此时跨度只有1，不能声称首次只差一维。此结论与在白点保持非零、即专门要求 $e=0$ 的问题不同。

## 5. 紧邻的描述

跨度一时，边界 $D=D_*$ 处由(4)仍知每个首射流只含最小次的方向；在平面 $a<b=a+1$ 时，每个白阶至多贡献一维。配合分量 Bézout 给出平台的统一锐上界，见 [相邻次数完整首跳上界及极值构造](09-curves-and-jets-01.md#item-1372fe248138)。平方循环完全交另见 [全局最优构型](10-general-tools-01.md#item-9782bf4e5d81)，不能混同不等次数与等次数的结论。

独立的[原始 Hasse 验证程序](../programs/02-near-unit-stability-01.md#item-1ec3e6d7b5c4)用有限代数中的幂约化直接处理所有红点，不使用本稿的 socle 条件。在 $a=2,3,4$ 的相邻型及三个、四个方程的高维完全交上，110个首次次数与前一次数的实际秩差对照全部相符，见[输出](../evidence/verification_logs-02.jsonl#L112)；原生特征 $1009$ 的数值只是辅助核对，不负责从有限样本推出定理。另有[两页英文证明（可编辑排版源）](../manuscripts/first_fat_point_discrepancy.tex)。
