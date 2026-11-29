# 数学工具再挖掘：五条迁移路线与可复核结果

2026-11-28。研究对象是此前在正多边形非负秩与 π 坏逼近项目中积累的工具。这里区分已有方法、这轮可完整推导的应用和未决的后续问题。没有声称文献首创、解决正多边形主猜想或判定 π 是否坏逼近。

## 五个 GPT‑6.2 Sol Ultra 子 agent 的分工与产出

| 路线 | 独立任务 | 这轮解决的明确问题 |
| --- | --- | --- |
| 秩平衡 | 将两岸降维迁移到非松弛矩阵的基准实例 | 等距平方距离矩阵及正圆周弦距离矩阵在若干区间的精确非负秩 |
| 私有路径 | 判断共享容量证书能否从个别例子变成统一方法 | 对指定允许支撑的容量松弛建立完备证书；给出普通秩与精细覆盖均看不出的联合冲突 |
| Hankel 消失 | 从特征零维数推进到整数整基与坏素数 | 系数平方商环的全部整数挠元，以及素数幂指数下的局部饱和与挠元上限 |
| 合流整除 | 从总行列式转向任意阶子式与 Smith 层 | 任意两节点、任意重数的 Hasse 评价 Smith 因子，包括坏素数 |
| 圆周接触 | 将四三角形证明中的局部立方体约束迁移到新对象 | 变形单纯形乘积的给定次数的精确检测阈值；任意单纯形乘一个三角形、再乘任意多个线段的锐圆周上界 |

## 哪些值得继续？

**最像独立论文的是圆周接触。** 真正的工具是“每张小立方体面不能只剩一个非零评价”，不是旧枚举的结论 64。它允许把局部代数约束拼成全局精确阈值，并且能证明变形将真正直积的六个圆周点上限提高到八个。下一关可研究 \(\Delta_2^3\times I^s\) 的 \(24\cdot2^s\) 上界是否可达，以及同一评价码的第二小支撑、等号构型如何分类。

**最容易与既有文献对接的是距离矩阵。** 这不是给正多边形松弛矩阵改个标号：距离矩阵每列只有一个零。关键是给切线接触的边和点分别分配不重复的顶点名额，再把两岸较小维数与面数上界结合。首先可对 \(n=25,\ldots,30\) 的剩余区间定位九面低维影子的真实容量，不应直接假定正多边形的每个结构性障碍都会迁移。

**最能立刻改进现有搜索的是共享容量。** 给候选允许掩码建立一次凸松弛，若不可行就抽出守恒的有理权重，回译成可用整数核对的乘积不等式。适合“求解器负责找，证书负责证明”；松弛可行只表示没有找到此类矛盾，不等于恢复了逐格等式。

**两条算术线都已脱离 π 端点成为独立问题。** Hankel 的整数饱和区分了特征零计数与实际挠元；Hasse 的 Smith 因子解开了局部整除不只看总行列式的问题。若要继续冲 π，仍需证明这些量能同时压低原插值构造的整数高度，并保留使端点论证成立的精确非零性，不能把局部收益直接记入 \(q^2|\pi-p/q|\)。

下文附五条路线的定义、证明与适用范围。各处的“精确”均指陈述的受限对象，不跨到未覆盖的假设。

## 路线 1：把正多边形秩平衡迁移到距离矩阵：LEDM32 的精确值

设 $D_n(i,j)=(i-j)^2$，$C_n(i,j)=1-\cos(2\pi(i-j)/n)$，其中 $1\le i,j\le n$。这里给出一条不用浮点拟合、也不用旧正多边形枚举的完整证明。结论如下：

| $n$ | $\operatorname{rank}_+(D_n)=\operatorname{rank}_+(C_n)$ |
| --- | ---: |
| 9–12 | 7 |
| 15–16 | 8 |
| 21–24 | 9 |
| 31–32 | 10 |
| 43–48 | 11 |

特别是，Vandaele–Gillis–Glineur–Tuyttens 的 [2016 年论文表 1](https://arxiv.org/pdf/1411.7245) 把 LEDM32 标为上下界 $9\le r_+\le10$ 的实例。下证关闭这一缺口。未找到更早公布该精确值的来源，但本次查重不足以断言首创。9–12 的线性距离矩阵值已有已知证明：9 见 [Colbrook 的证明与 Lean 核验](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/main/nonnegative-and-positive-factorizations/NR-04/README.md)，10–12 见 [Baeckelant 等，附录 A.1 与引用的原始结果](https://arxiv.org/html/2605.14058v4#A1)。

### 1. 零对角模式强迫至少 $n$ 个投影顶点

更一般地，设 $M\ge0$ 为普通秩 3 的 $n\times n$ 矩阵，且 $M_{ii}=0$、$M_{ij}>0$（$i\ne j$）。不要求对称。设 $M=UV$ 是宽度 $r$ 的非负分解，删除任一侧为零的冗余项。取 $c^T=\mathbf1^TU>0$ 和 $v_j=V_{\cdot j}/(c^TV_{\cdot j})$。分母是 $M$ 的列和，严格为正。令

$$
Q=\operatorname{span}(V_{\cdot1},\ldots,V_{\cdot n})
\cap\{z\in\mathbb R^r_{\ge0}:c^Tz=1\},\quad P=UQ.
$$

$Q$ 是有界多胞体：每个坐标 $z_i$ 在 $[0,1/c_i]$ 中，至多 $r$ 个面，维数至多 $\operatorname{rank}(V)-1$。$P$ 包含全部归一化的 $p_j=Uv_j$，且落在二维仿射空间 $\operatorname{col}(M)\cap\{\mathbf1^Tx=1\}$ 中。其维数恰为二，因为这些归一化列仍线性张成普通秩三的列空间，所以它们的仿射包为该平面。

对于每个 $i$，$L_i=\{x_i=0\}$ 在此平面上支持 $P$，且 $p_i$ 在该线上，其他 $p_j$ 均不在该线上。因此这些接触线各不相同。若 $p_i$ 是 $P$ 的顶点，给该顶点记一分；否则 $p_i$ 位于 $L_i$ 上某边的相对内部，给两个端点各记半分。该边的端点都不等于任何 $p_j$：$p_i$ 在相对内部，而 $p_j$ 不在该边的支撑线上。任何顶点至多是两条边的端点，故收到至多一分。总分为 $n$，故 $P$ 至少有 $n$ 个不同顶点，进而 $Q$ 至少有 $n$ 个顶点。这个论证不假定所有标记点本身就是顶点。

### 2. 在两侧做相同构造，用维数界排除短分解

对 $M^{\mathsf T}=V^{\mathsf T}U^{\mathsf T}$ 重复 §1。所得第二个多胞体同样最多 $r$ 面，至少 $n$ 个顶点，维数至多 $\operatorname{rank}(U)-1$。Sylvester 不等式

$$
\operatorname{rank}(U)+\operatorname{rank}(V)\le r+3
$$

保证至少一个多胞体的维数 $d$ 满足 $2\le d\le\lfloor(r+1)/2\rfloor$。以极对偶后应用 McMullen 的上界定理，

$$
n\le \max_{2\le d\le \lfloor(r+1)/2\rfloor} u(r,d),
\qquad
u(r,2j)=\binom{r-j}{j}+\binom{r-j-1}{j-1},\quad
u(r,2j+1)=2\binom{r-j-1}{j}.
$$

若实际面数或宽度小于预算 $r$，维数约束只会更紧，且同维循环多胞体上界随预算增加不减。对 $r=6,7,8,9,10$，上界依次为 $8,14,20,30,42$。例如 $r=9$ 封顶维数 5，只需比较 $9,14,27,30$；不控制维数则 6 维有 $30$（此预算没有改善普通顶点上界），但这仍足以解决 LEDM32，关键是将目标变成了有界提升的顶点数，而非传统的切片中面数。$r=10$ 时维数上限 5，使通常的 $50$ 顶点上界真正收紧到 $42$。

接触几何不是全新：[Gillis–Glineur 的 Theorem 8 和 Corollary 5](https://arxiv.org/pdf/1009.0880) 已将这类零模式与受限非负秩关联；[Colbrook](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/main/nonnegative-and-positive-factorizations/NR-04/README.md) 在宽度六的排除中使用过两侧和 Sylvester。这里的迁移是用归一化的因子系数取有界提升，在保留两侧维数约束之后给出全预算顶点数判据。

### 3. 显式上界：每次反射只加两个非负秩一项

线性距离中，令 $x_i=2i-(2m+1)$、$f(i)=(|x_i|+1)/2$，并写 $t_+=\max(0,t)$。逐项平方展开给出

$$
D_{2m}(i,j)=D_m(f(i),f(j))+(x_i)_+(-x_j)_++(-x_i)_+(x_j)_+ .
$$

于是 $\operatorname{rank}_+(D_{2m})\le \operatorname{rank}_+(D_m)+2$，这是 [Hrubeš 的反射构造](https://users.math.cas.cz/~hrubes/PDFs/mrank.pdf)。从 $m=3$ 或 4 用平凡宽度 $m$ 开始，反射给 $D_{12},D_{16},D_{24},D_{32},D_{48}$ 的上界 $7,8,9,10,11$；取主子矩阵将上界传给每个对应区间。普通秩恰为 3：$D_n$ 在基 $1,i,i^2$ 下的中间对称矩阵可逆。

圆周距离的反射同理：写 $\alpha,\beta\in[-\pi,\pi]$ 为相对轴的角，折向非负侧。原松弛减去折后松弛等于 $2\sin|\alpha|\sin|\beta|$（异侧），或等于零（同侧），故两种异侧取向分别需要一项。完整规则网格若偶数阶选经过两条反向边的中点的轴，若奇数阶选过顶点的轴，折后剩 $\lceil n/2\rceil$ 个等距角，位于同一半圆。后续每次在该角段中点做同样的折叠，仍减少到 $\lceil k/2\rceil$ 个角，且臂长不超过 $\pi$。当末端最多只有 $m$ 个点时用平凡宽度 $m$。因此若 $n\le m2^h$，则 $r_+(C_n)\le m+2h$。$C_n$ 的因子基 $1,\cos,\sin$ 线性无关（任何直线至多穿过单位圆两点），故其普通秩为三。此处的圆周距离矩阵不是正多边形松弛矩阵。

圆周版本还可改写成另一类非等距的一维节点。任意整体旋转使没有点落在角度 $\pi$，然后取 $t_i=\tan(\theta_i/2)$。则

$$
1-\cos(\theta_i-\theta_j)=\frac{2(t_i-t_j)^2}{(1+t_i^2)(1+t_j^2)}.
$$

左右正对角缩放不改非负秩。因此规则圆周的半角正切节点给出同样的各组精确值。

### 4. 正矩阵及仓库条件加强

上述两个方阵加 $\varepsilon J$ 可保持普通秩 3，且对每个固定 $n$ 和充分小的 $\varepsilon>0$，非负秩仍等于表中数值。上界沿用相同折叠，因为常数项差抵消；末层平凡宽度不变。下界源于固定非负秩上界集合闭：可使 $U$ 每列和为 1（失效零生成项可替换为任意概率列并令其对应 $V$ 行为零），$V$ 每列和则是原矩阵的列和，故近似序列的因子在固定有界盒中取收敛子序列。此论证不给出定量 $\varepsilon$。对这些严格正矩阵，零模式覆盖仅给 1 的下界。

若进一步引用原项目中的任意凸多边形提升界（可各自独立审计），则只需将 §1 的中间多边形送入已有定理：若七、九、十面分别至多允许 12、26、36 个影顶点，则上表的 15–16、31–32、43–48 分别扩大成 13–16、27–32、37–48。尤其十面结果来自冻结的计算机辅助档，有其原证书覆盖性和复跑依赖。此处的无枚举精确窗口不依赖这些加强。

### 5. 可复算

配套纯整数脚本 `verify_rank_balance_distance.py` 检查循环多胞体表，并逐格复核由折叠构造的所有五个线性距离上界。几何下界使用上述证明和已知上界定理，脚本并不采用数值优化来断言不存在短分解。


### 6. 大规模的统一下界

只用上面的整数上界，也能保持真正的两侧收益。记 $\kappa=\lfloor(r+1)/4\rfloor$。两种奇偶维数公式各至多是对应 $\binom{r-j}{j}$ 的两倍，而 $d=2\kappa$ 已给出 $\binom{r-\kappa}{\kappa}$。由于
$$
\frac{\binom{r-j-1}{j+1}}{\binom{r-j}{j}}
=\frac{(r-2j)(r-2j-1)}{(r-j)(j+1)}>1\qquad (0\le j<\kappa),
$$
上界最大值介于 $\binom{r-\kappa}{\kappa}$ 和 $2\binom{r-\kappa}{\kappa}$ 之间。用 Stirling 公式，二者渐近阶同为 $(27/4)^{r/4}/\sqrt r$。故对本文全部零对角秩三矩阵，

$$
r_+(M)\ \ge\ 1.4519649\ldots\log_2 n+0.7259824\ldots\log_2\log_2 n-O(1).
$$

这个下界针对所有节点，不要求代数独立，因而与 [Shitov 的代数独立线性节点平方根级下界](https://arxiv.org/abs/1607.08097) 适用范围不同。只靠普通多胞体顶点上界且不限制维数时，最优主系数是黄金比底数对应的 $1/\log_2\varphi=1.4404\ldots$；两侧秩平衡把它严格抬高。

## 路线 2：固定矩形支撑的联合容量判据

本札记把正多边形搜索中的「私有路径 + 共享容量」整理成一个适用于任意非负矩阵的精确判据。它解决的是：**固定允许支撑后，私有格必须等于目标值，所有格的联合贡献不得超标；这套松弛何时可行？** 私有格之外的逐格等式并未纳入，因此它不是非负矩阵分解的一般判据。

### 1. 私有等式的消元

设 \(S\ge0\)，给定 \(r\) 个允许矩形 \(R_k=I_k\times J_k\)，均包含在 \(S\) 的正格中且覆盖全部正格。每个秩一项 \(Z^k=u^k(v^k)^\top\ge0\) 的实际支撑允许是 \(R_k\) 的子集。被唯一矩形覆盖的正格称**私有格**；其拥有者必须独自承担全部 \(S_{ij}\)。联合容量松弛保留这些私有格等式和全部 \(\sum_k Z^k_{ij}\le S_{ij}\)。

固定一项，把私有格视为行列二部图上的边，边权是 \(S_{ij}>0\)。每条私有边都使两个端点因子为正。在每个非空连通分量的生成树上从一个端点赋值 1，然后交替除法解出参考因子 \(a_i,b_j>0\)。其余边等式成立当且仅当每个环上交错边权之积相等；必要性由相乘后消去端点，充分性由生成树和各弦的基本环得到。若数据有理，这一步全是有理数运算。

非空分量下文称为锚定分量。参考因子解的全部自由度恰是每个分量的乘法尺度：对分量 \(C\)，所有行乘 \(e^{x_C}\)，所有列除以 \(e^{x_C}\)。不接任何私有边的行或列因子不受私有等式约束，设为零只会降低联合荷载。所以**对容量松弛**可以无损删除这些变量；对原来的逐格等式则不可以。

对每个格 \(p=(i,j)\) 和其中一项 \(k\) 的两个锚定端点，构成一条弧 \(e=(k,i,j)\)，从列端分量 \(D\) 指向行端分量 \(C\)。其归一化荷载为

$$
c_e e^{\langle d_e,x\rangle},\quad c_e=\frac{a_i b_j}{S_{ij}}>0,\quad d_e=\mathbf e_C-\mathbf e_D .
$$

私有边是荷载恒为 1 的自环。各标签分量互不混用。定义格荷载 \(F_p(x)=\sum_{e\text{ at }p}c_e e^{\langle d_e,x\rangle}\)，定义 \(T=\min_x\max_p F_p(x)\)。空和为 0。于是容量松弛可行当且仅当 \(T\le1\)。

### 2. 完备的加权 AM–GM 证书

对每条弧取权 \(w_e\ge0\)，满足 \(\sum_e w_e=1\) 及**各分量流量守恒** \(\sum_e w_e d_e=0\)。令 \(\lambda_p=\sum_{e\text{ at }p}w_e\)。只对 \(w_e>0\) 的弧取乘积。只要存在至少一个锚定分量，便有精确对偶式

$$
\boxed{T=\max_{w}\prod_{e:w_e>0}
\left(\frac{c_e\lambda_{p(e)}}{w_e}\right)^{w_e}.}
$$

若没有锚定分量，容量松弛取全零即通过，无须此式。

**弱对偶。** 对每个 \(\lambda_p>0\) 的格，在弧上用条件权 \(w_e/\lambda_p\) 作加权 AM–GM：

$$
F_p(x)\ge
\prod_{e\text{ at }p,\,w_e>0}
\left(\frac{c_e e^{\langle d_e,x\rangle}\lambda_p}{w_e}\right)^{w_e/\lambda_p}.
$$

各格分别取 \(\lambda_p\) 次幂并相乘。因流量守恒，指数函数的尺度相消；左端不超过 \(\max_p F_p(x)\)。

**达到等号。** 每个有分量的标签固定一个分量为基准，令其 \(x=0\)。任一其他分量与基准之间都有两向弧：各取一个锚定行和对方一个锚定列，因为该标签允许整个矩形。这两向弧的正系数分别随 \(e^{x_C}\) 和 \(e^{-x_C}\) 变化。因此每个非空次水平集 \(\max_p F_p(x)\le L\) 都有界且闭，最优 \(x^*\) 存在。最大值函数的次梯度是活跃格梯度的凸包；在极小点存在 \(\lambda_p\ge0\)、总和 1、只在活跃格上非零，使 \(\sum_p\lambda_p\nabla F_p(x^*)=0\)。设

$$
w_e=\lambda_{p(e)}\,\frac{c_e e^{\langle d_e,x^*\rangle}}{T}.
$$

活跃格满足 \(F_p(x^*)=T\)，故这些构成归一化的守恒权重。对偶乘积等于 \(T\)，再次利用守恒消掉所有 \(x^*\)。

**严格不等式可以用整数权重验收。** 若 \(T>1\)，对偶最优权落在有理约束
\(\sum w=1,\ \sum w d=0\)
决定的多面体中。保留其正坐标集合，将其余权固定为零；该有理仿射空间中的有理点稠密，所以可选择足够接近、相同正支撑的有理权。目标在该支撑上连续，故仍严格 \(>1\)。写 \(w_e=n_e/N\)、\(N=\sum n_e\)，记 \(N_p=\sum_{e\text{ at }p}n_e\)，证书化为

$$
\sum_e n_e d_e=0,\qquad
\prod_{e:n_e>0}\left(\frac{c_eN_{p(e)}}{n_e}\right)^{n_e}>1.
$$

在有理输入时，上式最后是有理数乘积严格比较，可清分母化为整数检查。算法可用浮点凸优化找候选权，但**只有**确切守恒和严格有理比较才是证书；上述存在性并不声称证书有统一小位长。若输入为三角值这类实数，可用可求精的有理区间验收严格比较；边环等式仍须另用精确方法判断。

这是经典几何规划的对偶机制，而非一项新的几何规划定理。这里的具体迁移在于：先通过私有图的树消元，允许零的非负因素无需假装为严格正，再把证书写成可核查的标签内流守恒及每格共享预算。原理可对照 [Duffin 的加权算术／几何平均对偶](https://doi.org/10.1137/1012043) 和 [Boyd、Kim、Vandenberghe、Hassibi 的几何规划论文](https://web.stanford.edu/~boyd/papers/gp_tutorial.html)；秩一补全的图环现象也可对照 [Hadwin、Harrison、Ward](https://www.math.auckland.ac.nz/~waldron/Preprints/Tripleprods/M104214.pdf)。

### 3. 一个普通秩也看不出的 6×6 实例

把行列编号为 0–5，分成两个三元组。设

$$
B=\begin{pmatrix}2&1&1\\1&1&0\\1&0&1\end{pmatrix},\quad
D=\begin{pmatrix}3/2&3/2&3/2\\3/2&25/14&11/14\\3/2&11/14&25/14\end{pmatrix},\quad
S=\begin{pmatrix}B&D\\D&B\end{pmatrix}.
$$

用四个允许矩形。前两个分别在行、列的同一索引集 \(\{0,k,3,3+k\}\) 上取笛卡尔积（\(k=1,2\)），后两个分别是整个左下、右上的 \(D\) 块。矩阵普通秩恰为 4：块对角化成 \(B+D\) 与 \(B-D\)。在向量 \((0,1,-1)\) 上，两者特征值分别为 2、0；在不变平面 \((x,y,y)\) 上，两个限制矩阵分别为
\(\bigl(\begin{smallmatrix}7/2&5\\5/2&25/7\end{smallmatrix}\bigr)\) 和
\(\bigl(\begin{smallmatrix}1/2&-1\\-1/2&-11/7\end{smallmatrix}\bigr)\)，秩分别 1、2。

精细覆盖检验只能因两格都是同一标签的私有格而失败。对标签 \(k=1,2\)，私有值都为 1，而且其允许矩形内每格至少为 1。对后两个标签，私有格正是各自 \(D\) 块的 \((1,2),(2,1)\) 两个局部位置，值 \(11/14\)，交叉值均为 \(25/14\)。所以四矩形是精细覆盖。每个标签单独也能满足容量：前两个各在整个允许矩形取常数 1，后两个在局部行列 \(\{1,2\}\) 的矩形上各取常数 \(11/14\)，其余为零。

但对标签 \(k=1,2\) 来说，每个 \(B\) 块的三条局部私有边 \((0,k),(k,k),(k,0)\) 都等于 1，其私有路径迫使该标签在两块 \(B\) 的左上角贡献都是 1。设同一标签在两个 \(D\) 块左上角的贡献为 \(x_k,y_k\)。这四角构成秩一子表，必须 \(x_k y_k=1\)。每项都可单独选 \(x_k=y_k=1\)，也可微调各自比值。但联合后由 Cauchy 不等式

$$
(x_1+x_2)(y_1+y_2)\ge(\sqrt{x_1y_1}+\sqrt{x_2y_2})^2=4.
$$

左端却至多 \((3/2)^2=9/4\)，矛盾。同时取上文的四个单标签因子，只有两个 \(D\) 左上角超量，其归一化荷载各为 \(4/3\)。上面的 Cauchy 不等式证明任何取值最大荷载至少为 \(4/3\)，所以 \(T=4/3\) 恰好。对应的整数证书是在这两格为前两项各取一条弧，四个权重均取 1；每格总权为 2，每项两向平衡，四个系数都是 \(2/3\)，乘积正是 \((4/3)^4>1\)。故普通秩、精细覆盖、单标签容量三个检验都不能拒绝这四个支撑，联合容量拒绝。**不据此断言 \(S\) 的全局非负秩大于 4。**

一个更简单的任意规模控制是
\(S(a)=\bigl(\begin{smallmatrix}a&\mathbf1^{\mathsf T}\\\mathbf1&I_m\end{smallmatrix}\bigr)\)（\(m\ge2,a\ge1\)）。\(m\) 个 \(\{0,i\}\times\{0,i\}\) 矩形精细覆盖，且各标签单独可行。但各自三个私有格迫使中心贡献为 1，联合容量恰要求 \(a\ge m\)，而精确宽度 \(m\) 恰要求 \(a=m\)。因为 \(m\) 个对角正格互相不能被同一矩形覆盖，宽度 \(m\) 的任何完整分解都必须以它们分别标记这 \(m\) 个标签；非对角零格再把各自允许矩形限制到 \(\{0,i\}\times\{0,i\}\)。因此，单标签和联合需求的差距可随 \(m\) 增长。这个例子在 \(a\ne m\) 时普通秩已是 \(m+1\)，不如前例能区分三个检验。

### 4. 容量松弛还会漏掉什么？一个秩三的精确分界

令 \(0<\varepsilon<1/2\)，选四个单位正方形内的点
\((\varepsilon,\varepsilon),(1-\varepsilon,\varepsilon),(1,1),(0,1)\)，将其四条正方形面价格 \(x,y,1-x,1-y\) 作为四行：

$$
A_\varepsilon=
\begin{pmatrix}
\varepsilon&1-\varepsilon&1&0\\
\varepsilon&\varepsilon&1&1\\
1-\varepsilon&\varepsilon&0&1\\
1-\varepsilon&1-\varepsilon&0&0
\end{pmatrix}.
$$

三个允许矩形是全部行乘前两列、前两行乘第 1、2、3 列、第 2 与第 3 行乘第 1、2、4 列（此处从 1 编号）。所有私有格在各矩形中要么同一列、要么同一行，所以任取两格的秩一交叉比较都是等号；这个覆盖是精细的。容量也通过：在第一矩形上只填第 4 行，在其他两矩形则填其私有格，各是一项非负秩一。普通秩为 3。

然而
$$
\operatorname{rank}_+(A_\varepsilon)=
\begin{cases}
4,&0<\varepsilon<1/3,\\
3,&1/3\le\varepsilon<1/2 .
\end{cases}
$$

证明：三项分解 \(UV=A_\varepsilon\) 的 \(U\) 列空间和目标列空间相同，因此每列非负并满足 \(u_1+u_3=u_2+u_4>0\)。可按此数归一化，每列变为单位正方形里一点的价格向量；因所有目标列前述和均为 1，对应的 \(V\) 列和为 1。即存在一个位于正方形内、包含四个指定点的三角形。反之任何这样的三角形给出一份重心权重分解。

两枚顶端点 \((0,1),(1,1)\) 是正方形极点，必本身就是嵌套三角形顶点。若第三个顶点在高度 \(y_0\in[0,\varepsilon]\)，高度 \(\varepsilon\) 的切片长为 \((\varepsilon-y_0)/(1-y_0)\le\varepsilon\)，但要容纳两个底端点必须至少为 \(1-2\varepsilon\)。条件化为 \(\varepsilon\ge1/3\)，且取第三顶点 \((1/2,0)\) 便足够。反例区间内，四列自然给四项上界。这个构造说明：即使同一宽度通过**普通秩、精细覆盖和完整联合容量**，被松弛掉的非私有格等式仍能决定真实非负秩。

### 5. 实例复核：把正 65 边形的十私有格重新写成整数守恒证书

沿用[正 65 边形原证明](https://github.com/VonEquinox/Math/blob/024d19d7f5772f972b2d423b17218230ff46ede2/research/regular-polygons/JOINT_CAPACITY_S65_ZH.md)的记号。五个目标荷载是标签 7 的 \((26,7),(56,41)\)，标签 8 的 \((26,7),(11,0),(18,57)\)。它们各取单位权；在相应标签内，两个或三个分量比连成一圈，所以守恒。其未归一化乘积恒为 \(AB\)。再给标签 6 的 \((11,0)\) 取权 3；该项由私有路径固定为 \(F\)，是自环，仍然守恒。

于是 \((26,7)\) 的两项等权，\((11,0)\) 的两项分配权为 3:1。令 \(C=S_{11,0}\)，\(f=F/C\)，原证明的剩余预算比为

$$
R=\frac{4AB}{(C-F)\,S_{18,57}S_{56,41}S_{26,7}^{2}}.
$$

直接应用上面的整数规则，得到严格比较的整体乘积

$$
D_3= R\cdot\frac{4^4}{3^3}(1-f)f^3.
$$

在 \(\theta=\pi/65\) 时，使用原验证器的有理三角包围重新计算，得到 \(D_3>1493/1000\)。而对整个 \(0<\theta\le\pi/65\)，因
\(f=(\sin14\theta/\sin16\theta)(\sin9\theta/\sin11\theta)\)，两项均递增，所以 \(63/88<f<3/4\)（上端由有理区间核对）。函数 \((1-f)f^3\) 在该区间递增。原证明 \(R>1369/1000\)，所以

$$
D_3>\frac{1369}{1000}\cdot\frac{231525}{234256}>\frac{135}{100}.
$$

这只是对旧的固定支撑证书的一次交叉复验：现在无需单独减去标签 6 的强制值，放进同一个加权 AM–GM 对偶即可。它没有增加被排除的支撑数。

### 6. 对后续计算有什么用？

每一候选允许支撑均可先解私有环，再跑联合容量对偶；如果出现严格矛盾，保留实际用到的私有路径、整数守恒权和每格原容量，就可生成一条可复核的排除条件。当容量对偶未越过 1，仍要解精确权值或换用其他结构不变量。这个分界和正 65、97 边形已有的固定支撑证书一致；没有推出任意正多边形的秩下界，也没有解决全标签覆盖性。

## 路线 3：有限 Hankel 代数的整系数饱和与 Smith 扭结

坏逼近研究中的平方零矩关系可以解决独立的整系数问题：**令一个有限多项式的幂逐项为零，所得分次关系矩阵有哪些素数扭结？** 对素数次幂指数，以下给出相应素数处的显式饱和与精确最大扭结阶；当指数就是素数时，给出全部次数的局部 Smith 指标。结果不决定 \(\pi\) 是否坏逼近，也不声称历史优先权。

### 1. 设定与结果

固定 \(r\ge1,a\ge2\)，记 \(X(t)=\sum_{i=0}^{r-1}x_i t^i\)，令 \(f_j^{(a)}=[t^j]X(t)^a\)（\(0\le j\le a(r-1)\)）。对环 \(R\) 写
$$
A_{r,a}(R)=R[x_0,\ldots,x_{r-1}]/(f_j^{(a)}:j).
$$
这里施加所有 \(a(r-1)+1\) 个系数关系，不只是最低 \(r\) 个。

称指数向量 \(b\) 合法，若 \(0\le b_i\le a-1\)，且 \(b_i+b_{i+1}\le a-1\) 对相邻指标成立。以 \(D_{r,a}(k)\) 记总次数 \(\sum_i b_i=k\) 的合法向量数。

**A. 素数幂的局部饱和。** 若 \(a=p^e\)，令 \(R=\mathbb Z_{(p)}\)、\(I=(f_j^{(a)}:j)\)，并置
$$
\nu_j=\max(0,e-v_p(j)),\quad v_p(0)=+\infty,\qquad
J=(f_j^{(a)}/p^{\nu_j}:j).
$$
每个商均为整系数多项式；\(J=I:p^\infty\)，且 \(R[x]/J\) 以合法单项式为自由基。\(A_{r,a}(R)\) 的 \(p\)-扭结被 \(p^e\) 杀死；当 \(r\ge2\) 时，在总次数 \(a\)、权重 1 就有阶恰为 \(p^e\) 的元素。

**B. 素数指数的全部局部 Smith 指标。** 当 \(a=p\)，
$$
 A_{r,p}(\mathbb Z_{(p)})_k
 \cong \mathbb Z_{(p)}^{D_{r,p}(k)}
 \oplus
 (\mathbb Z/p)^{[z^k](1+z+\cdots+z^{p-1})^r-D_{r,p}(k)}.
$$
等价地，以次数 \(k\) 单项式为列、以各个 \(f_j^{(p)}\) 的次数 \(k\) 单项式倍数为行所成的关系矩阵，其非单位非零局部 Smith 对角元全为 \(p\)，重数由上式给出。两个计数也可细化到任意权重 \(\sum i b_i\)。

**C. 平方情形的全局整系数结论。** 对 \(a=2\)，同一个 \(J\) 在 \(\mathbb Z\) 上给出自由商，且
$$
 A_{r,2}(\mathbb Z)_k\cong
 \mathbb Z^{\binom{r-k+1}{k}}\oplus
 (\mathbb Z/2)^{\binom rk-\binom{r-k+1}{k}},
$$
越界二项式系数视为零。扭结只能出现在素数 2，且不存在 4 或更高阶扭结。

### 2. 系数的精确内容

对固定次数 \(a\)、固定权重 \(j\) 的单项式 \(x^b\)，其系数 \(C_b=a!/\prod_i b_i!\)。对 \(b_i>0\)，有 \(b_iC_b=a\binom{a-1}{b-\varepsilon_i}\)，故
$$
jC_b=a\sum_{i:b_i>0} i\binom{a-1}{b-\varepsilon_i}.
$$
因此 \(v_p(C_b)\ge\nu_j\)。写 \(j=aq+h\)，\(0\le h<a\)。固定次数和权重时，能量 \(E(b)=\sum i^2b_i\) 唯一最小的项是 \(x_q^{a-h}x_{q+1}^{h}\)（\(h=0\) 时为 \(x_q^a\)）：若两个使用的索引相差至少二，可分别向中间移一格，保持权重而严格降低能量。

该项的系数为 \(\binom ah\)，若 \(0<h<a=p^e\)，则
$$
\binom{p^e}{h}=\frac{p^e}{h}\binom{p^e-1}{h-1},
\qquad \binom{p^e-1}{h-1}\not\equiv0\pmod p.
$$
最后一步来自模 \(p\) 的 \((1+u)^{p^e-1}=(1+u^{p^e})/(1+u)\)，次数小于 \(p^e\) 时系数为 \((-1)^j\)。又 \(v_p(h)=v_p(j)\)，故最低能量项的系数恰有赋值 \(\nu_j\)；\(h=0\) 时系数为 1。综上，\(p^{\nu_j}\) 是整个关系的局部内容，除去后最低能量系数为单位。

### 3. 直化与基的证明

若某单项式不合法，它包含纯 \(a\) 次幂，或包含取自相邻两个变量的 \(a\) 个因子。这个子单项式正是相应权重的最低能量项，可用归一化关系把它换成能量严格更高的项。剩余因子的能量固定；总次数和变量数固定下总能量有上界。因此所述直化终止，合法单项式张成商。在 \(a=2\) 时归一化最低能量系数恒为 1，张成性直接成立于 \(\mathbb Z\)。

**有理独立性，先看平方。** 对次数 \(k\) 的线性泛函 \(\phi\)，写 \(H_\phi=\phi(X(t_1)\cdots X(t_k))\)。每个有序指标序列的系数是 \(\phi\) 在相应单项式的值，故这是与每变量次数至多 \(r-1\) 的对称多项式空间的同构。它消去平方关系理想的次数 \(k\) 部分，当且仅当在任意对角 \(t_i=t_j\) 上为零。先除去 \(t_i-t_j\)，由对称性商对交换 \(i,j\) 变号，因而在特征零下还可再除一次。各差互素（无公共素因子），于是
$$
 H_\phi=\Delta(t)^2G,\qquad \deg_{t_i}G\le r-2k+1,\qquad G\text{ 对称}.
$$
有界次数对称单项式的数目为 \(\binom{r-k+1}{k}\)，正等于从 \(r\) 个索引中选 \(k\) 个、任意相邻选取至少相隔二的数目。加上张成性，平方情形的合法单项式是有理基。

**一般指数，把平方零工具复用到张量积。** 取 \(a-1\) 份平方代数；用上标 \((c)\) 区分，定义同态
$$
 A_{r,a}(\mathbb Q)\longrightarrow A_{r,2}(\mathbb Q)^{\otimes (a-1)},\qquad
 x_i\longmapsto\sum_c x_i^{(c)}.
$$
因为对每个 \(c\) 都有 \(X^{(c)}(t)^2=0\)，把 \(a\) 个因子分到 \(a-1\) 种颜色必有重复，故原关系确实被消去。

对一个合法向量 \(b\)，依次把索引 \(i\) 的 \(b_i\) 个副本着上互异颜色，并避开索引 \(i-1\) 使用的颜色；容量 \(b_i+b_{i-1}\le a-1\) 保证可行。该着色给出一个张量基项，每个颜色都是平方代数的合法单项式。展开 \(x^b\) 后，这个项的系数非零：未直化的着色以正整数系数出现，直化只会严格升高全体颜色的总能量，不能贡献原能量 \(E(b)\) 的项。若有非平凡线性关系，选其中一个最小能量的 \(x^b\) 及其着色基项；能量更高的项不能贡献它，同能量但向量不同的项也不能，因为分色基项合并后唯一恢复 \(b\)。矛盾。于是合法单项式在有理数域线性独立，从而也在局部整数环线性独立。

### 4. 饱和与 Smith 指标的推导

\(R[x]/J\) 自由，故 \(J\) 已饱和。又 \(p^eJ\subseteq I\subseteq J\)，所以 \(J=I:p^\infty\)，全部扭结就是 \(J/I\)。当 \(r\ge2\)，次数 \(a\)、权重 1 的块只有单项式 \(x_0^{a-1}x_1\)，对应唯一关系 \(a x_0^{a-1}x_1\)，因而扭结阶恰为 \(p^e\)。若 \(r=1\) 则没有扭结。\(e>1\) 时本证明不决定中间初等因子的重数。

\(e=1\) 时所有扭结因子只有一层。Frobenius 给出
$$
 A_{r,p}(\mathbb Z_{(p)})/pA_{r,p}(\mathbb Z_{(p)})
 =\mathbb F_p[x_0,\ldots,x_{r-1}]/(x_i^p:i).
$$
其各次数的维数是所有指数都小于 \(p\) 的单项式数。减去自由秩 \(D_{r,p}(k)\) 就得到扭结重数。例如 \(r=3,p=3,k=3\)，模 3 有 7 个单项式，合法的只有 \(x_0^2x_2,x_0x_1x_2,x_0x_2^2\) 三个，所以该块为 \(\mathbb Z_{(3)}^3\oplus(\mathbb Z/3)^4\)。\(a=2\) 时整系数直化与 \(2J\subseteq I\) 均在 \(\mathbb Z\) 成立，重复模 2 计数即得全局公式。

对于任意指数 \(a\)，上述直化还说明不存在大于 \(a\) 的扭结素数：在这类素数处，所有最低能量系数 \(\binom ah\) 都是单位，直化加有理独立性即给出自由基。不能把 \(a=p\) 时的定理 B 改称为全局分类：例如 \(r=3,a=5\) 时，总次数 5、权重 3 的块有两个单项式 \(x_0^2x_1^3,x_0^3x_1x_2\)，唯一关系的系数为 \((10,20)\)，所以这个块为 \(\mathbb Z\oplus\mathbb Z/10\)，真实地含有较小素数 2 的扭结。

### 5. 平方情形的乘法：整模型的环纤维积

写 \(A=\mathbb Z[x]/I\)、\(B=\mathbb Z[x]/J\)、\(C=A/2A=\mathbb F_2[x]/(x_i^2)\)。有
$$
A\cong B\times_{B/2B} C.
$$
映射的核是 \(T\cap2A\)，其中 \(T=\ker(A\to B)=J/I\) 是全部扭结。若 \(2a\in T\)，因 \(B\) 无扭结，\(a\in T\)，故 \(2a=0\)，得单射。若给定两个相容分量，先提升 \(C\) 分量到 \(A\)，其 \(B\) 分量与目标相差一个 \(2B\) 元素，添加合适的 \(2a\) 修正即可，得满射。同样的证明对 \(a=p\) 的局部环成立，把 2 换成 \(p\)。

在 \(C\) 中，扭结理想对应于由 \(q_j=\sum_{u<v,\ u+v=j}x_ux_v\)（\(j\) 为奇数）生成的核。该理想的精确幂零指数是 \(\lfloor r/2\rfloor+1\)（\(r\ge2\)）：次数给出上界，而
$$
 q_1q_5\cdots q_{4h-3}=x_0x_1\cdots x_{2h-1}\ne0\quad(1\le h\le\lfloor r/2\rfloor)
$$
给出下界。最后一个因子的项若使用已出现过的索引就为零；剩下的唯一无序对恰是 \(\{2h-2,2h-1\}\)，故归纳成立。这确定了其乘法中的幂零厚度，不只是扭结加法群。

### 6. 两变量模型：素数幂指数下所有中间层也能算出

当 \(r=2\) 时，每条关系只有一个单项式：
\(\binom aj x_0^{a-j}x_1^j=0\)。因此在任意环的整数局部化中，总次数 \(k=a+s\) 的 \(x_0^{k-v}x_1^v\) 单独给出一个循环因子，其正生成元是
$$
\gcd\{\binom aj:\max(0,v-s)\le j\le\min(a,v)\}.
$$
范围包含 \(0\) 或 \(a\) 时，这个单项式已经被单位系数杀死。若 \(a=p^e\)，剩下的范围 \(s+1\le v\le a-1\) 对应于完全位于 \([1,a-1]\) 的长度 \(L=s+1\) 的整数窗口，其因子的 \(p\)-指数为 \(e-\max_{v-s\le j\le v}v_p(j)\)。

由此得到直接闭式：设 \(1\le \ell\le e\)，令 \(b=p^{e-\ell+1}\)。该次数中 \(p\)-指数至少为 \(\ell\) 的因子数是
$$
 M_\ell=\frac ab\max(0,b-L).
$$
因为指数至少为 \(\ell\) 当且仅当窗口不含 \(b\) 的倍数，而 \([1,a-1]\) 中有 \(a/b\) 个各长 \(b-1\) 的间隙。确切指数为 \(\ell\) 的因子数为 \(M_\ell-M_{\ell+1}\)（置 \(M_{e+1}=0\)）。低于 \(a\) 的次数无关系。这样，所有次数和所有初等因子在两变量情形均已确定；多变量情形的各层仍涉及联合消去。

### 7. 文献边界

Feigin–Loktev 的 [On finitization of the Gordon identities](https://arxiv.org/abs/math/0006221) 第 2 节研究的特征零 \(D_N(k,k,k)\)，经索引平移即本文的有限模代数，其合法单项式基与维数属于已知背景。Bai–Gorsky–Kivinen 的[双点 jet 代数](https://www.math.toronto.edu/salomon/groebner.pdf)只施加低次系数关系，不能与这里的全系数有限模数商混同。Ait El Manssour–Pogudin 的 [Wronskians and inverse systems](https://arxiv.org/abs/2405.08964)处理特征零的弧空间逆系统。本文能独立核对的是上述整模型的局部饱和、Smith 扭结及环结构；尚未完成足以确认历史优先权的查重。

下一道具体问题是 \(r\ge3,a=p^e,e\ge2\) 时全部中间 \(p\)-初等因子的重数。上面的饱和控制了扭结何时停止，但不能仅靠模 \(p\) 的计数确定多层结构。

## 路线 4：两点整数 Hermite 插值的全部 Smith 不变因子

### 摘要

这个问题不是“合流 Vandermonde 行列式等于多少”，而是：**两点的 Taylor 数据若要求由整系数多项式同时实现，究竟有哪些局部模约束，以及每一层多大？** 旧研究已算出一般重数的好素数层和重数不超过三的若干坏素数层。下文给出任意两重数、任意坏素数的全部不变因子公式；进而把赋值的计算化为剩余类树上的整数优化。它也能拼接处理任何每个剩余类至多两点的局部插值问题。未解决一般三个点同余的多节点问题，也不声称已查实历史优先权。

### 1. 把 Hasse 矩阵化成一个 Toeplitz 块

设两个节点相距 $a\ne 0$，在两处分别给定 $m,n\ge1$ 个 Hasse 系数（含常数项），系数环取 `Z` 或混合特征的离散赋值环 $R$。整数平移是首一三角变换，可设两点为 $0,a$。考虑

$$
 f\longmapsto(f\bmod x^m, f(a+y)\bmod y^n),\qquad \deg f<m+n .
$$

用首一基 $1,x,\ldots,x^{m-1},x^m,x^m(x-a),\ldots,x^m(x-a)^{n-1}$ 写输入。前一节点给 $I_m$，可用这批单位行消去其在后一节点的影响。余块是截断多项式环 $R[y]/(y^n)$ 上乘以 $(a+y)^m$ 的矩阵：

$$
 T_{ij}=\binom{m}{i-j}a^{m-i+j}quad (0\le i,j<n),
$$

其中 $i-j\notin [0,m]$ 时直接定义为零。于是原评价矩阵整等价于 $I_m\oplus T$，总行列式（差一个单位）为 $a^{mn}$。

### 2. 完整公式：所有阶都只需检查首列段

记 $D_k$ 是 $T$ 的 $k$ 阶子式生成的理想（在整数上取正最大公因数），$D_0=(1)$。分拆 $\nu\subseteq(k^h)$ 意思是至多 $h$ 行且每行不超过 $k$。令 $h=\min(m,n-k)$，有

$$
D_k=\left(a^{mk-|\nu|}\,s_\nu(1^m):\nu\subseteq(k^h)\right),\qquad
s_\nu(1^m)=\prod_{(i,j)\in\nu}\frac{m+j-i}{h_\nu(i,j)}.
$$

括号代表由这些数生成的理想，$h_\nu(i,j)$ 是格的钩长；积是整数，不需要在 $R$ 中除以可能不为单位的数。相邻行列式因子的商给出 $T$ 的 Smith 不变因子，再加 $m$ 个 $1$ 得完整评价矩阵的 Smith 型。

**证明。** 取 $k$ 个递增行下标 $i_1<\cdots<i_k$、列下标 $j_1<\cdots<j_k$，令
$\lambda'_u=i_{k+1-u}-(k-u)$、$\mu'_u=j_{k+1-u}-(k-u)$，补齐长度 $k$。这里的撇号是共轭分拆。外形满足 $\lambda\subseteq(k^{n-k})$。若 $\mu\not\subseteq\lambda$，行列式为零，因为非零乘积项要求按下标可匹配 $i\ge j$。否则，反转行列并提出公因子后，由对偶 Jacobi–Trudi 恒等式得到

$$
\det T[I,J]=a^{mk-|\lambda/\mu|}\det\left(e_{\lambda'_u-\mu'_v-u+v}(1^m)\right)
=a^{mk-|\lambda/\mu|}s_{\lambda/\mu}(1^m).
$$

提出因子可在分式域做；若提出的总幂次为负，则每个潜在非零乘积项的指数相加都会是负数，故原行列式必为零。Littlewood–Richardson 展开给出

$$
s_{\lambda/\mu}=\sum_\nu c_{\mu,\nu}^{\lambda}s_\nu,
\qquad c_{\mu,\nu}^{\lambda}\ne0\Longrightarrow
\nu\subseteq\lambda,\quad |\nu|=|\lambda/\mu|.
$$

所以每个子式都是所列生成元的整数线性组合；$\ell(\nu)>m$ 时 Schur 值为零。反过来 $\mu=\varnothing$ 就是选取最左边 $k$ 列，而每个允许直形 $\nu$ 由适当的行下标实现，故各生成元本身就是子式。钩长积来自钩内容公式。证毕。

对 Toeplitz 子式使用 Schur 和 Littlewood–Richardson 是已知方法，参见 [Chen–Guo–Jin–Liu，Lemma 2.6 与第 3 节](https://arxiv.org/abs/1008.1426) 和 [García-García–Tierz 的 Toeplitz 子式论文](https://arxiv.org/abs/1706.02574)。这里把这项技术接到两节点 Hasse 问题，并进一步利用素进赋值。以余块为伴随矩阵的多项式看待，也是 [Noferini–Williams](https://doi.org/10.1016/j.jalgebra.2021.07.018) 的一般框架；总行列式和伴随环框架不作为新结果。

### 3. 在坏素数处，不用枚举所有分拆

设剩余特征为 $p$，$w=v(p)$，$e=v(a)$。整数 $t\ne0$ 的局部赋值就是 $w v_p(t)$。令 $b_i=\nu_i+m-i$，于是 $b_i$ 是从 $0,\ldots,m+k-1$ 中选出的 $m$ 个不同整数，强制包含 $0,\ldots,m-h-1$。反之，这个区间中的任一此类选集，都以递减顺序唯一给出允许分拆。Weyl 维数公式是

$$
s_\nu(1^m)=\prod_{i<j}\frac{b_i-b_j}{j-i},
\qquad |\nu|=\sum b_i-\binom m2 .
$$

因此只须最小化下式（常数项随后补回）：

$$
-w\sum_{0\le i<j<m}v_p(j-i)
+e\left(mk+\binom m2\right)
+\min_B\left[
-e\sum_{b\in B} b+
w\sum_{\ell\ge1}\sum_{r\bmod p^\ell}
\binom{|B\cap(r+p^\ell\mathbb Z)|}{2}
\right].
$$

每一对差的 $p$-赋值恰是其同余层数，所以此式精确。实际可建按模 $p,p^2,\ldots$ 划分的剩余类树，分到每个类仅含一候选为止。叶取或不取的成本分别是 $-eb$ 和 0，强制叶不允许不取；内节点卷积各子节点的按选中数计价表，选中 $t$ 个时再加 $w\binom t2$。根层模 1 不计成本，最终取恰 $m$ 个。这是多项式规模的计数动态规划（每个树节点仅保留到 $m$ 的选中数），不需要枚举指数多个分拆或构造大整数子式。这里并不宣称它在所有输入上都比通用 Smith 算法快。

**具体应用。** 在 `Z/p^N` 上，若完整 Smith 的赋值为 $d_i$，可实现的两点 jet 数据组恰有 $p^{\sum_i\max(0,N-d_i)}$ 种。Smith 分解的左右变换不会改变模 $p^N$ 下的像大小。对更多节点，如果按模 $p$ 分组，每组至多两个不同节点，不同组之间的首一节点多项式之幂所生成的理想彼此互素。中国剩余定理把源的模节点多项式空间分成各组；单节点给单位块，双节点用上述公式。局部 Smith 赋值就是各组赋值并起来后排序。若某组有三点或更多，不能作这种双节点归约。

### 4. 一个可手算的反例：最低 $a$ 次数并不等于最低赋值

取 $m=2,n=4,a=2$。余块为

$$
T=\begin{pmatrix}
4&0&0&0\\
4&4&0&0\\
1&4&4&0\\
0&1&4&4
\end{pmatrix}.
$$

$D_1=D_2=(1)$，例如 $T$ 末两行首两列给出行列式 1。$k=3$ 时 $h=1$，候选分拆只有宽度 $j=0,1,2,3$ 的单行，Schur 特化值 $s_{(j)}(1,1)=j+1$，子式依次为 $64,64,48,32$。最低 $a$ 次数对应最后一个子式，而其二进赋值是 5；真正最小赋值来自 48，其赋值为 4。故 $D_3=(16)$，$D_4=(256)$，完整 Smith 对角线为 $1,1,1,1,16,16$。这也回答了模 $2^N$ 的可插值数据计数：恰 $2^{4N+2\max(0,N-4)}$ 个。

### 5. 素幂重数的一个闭式

进一步设 $m=n=L=p^t$，$t\ge1$，$e\ge t w$。令 $r_\ell=k\bmod p^\ell$。则

$$
v(D_k)=k^2e+w\sum_{\ell=1}^{t}\min(r_\ell,p^\ell-r_\ell).
$$

**证明。** 最大允许直形 $\nu_*=(k^{L-k})$ 对应集合 $B_*=\{0,\ldots,k-1\}\cup\{2k,\ldots,L+k-1\}$。相对于 $B_0=\{0,\ldots,L-1\}$，去掉连续的 $[k,2k-1]$，补入 $[L,L+k-1]$。对 $q=p^\ell\mid L$，后一个区间模 $q$ 与 $[0,k-1]$ 同余分布相同；两段长度相等，去掉整周期后分别是模 $q$ 的相邻长度 $r_\ell$ 区间。于是各剩余类的选中数相对 $L/q$ 的变化由 $-1,0,1$ 组成，正变化的类恰有 $\min(r_\ell,q-r_\ell)$ 个，负变化同数。用 $F_q(B)=\sum_r\binom{|B\cap(r+q\mathbb Z)|}{2}$，可见 $F_q(B_*)-F_q(B_0)$ 正好等于该数。更高层的差为零，因为所有候选间距小于 $2L\le p^{t+1}$。

对任一允许分拆设 $d=|\nu_*|-|\nu|\ge0$。因按照递减顺序每个 $b_i\le b_i^*$，至多 $d$ 个坐标发生改变。固定 $q=p^\ell\mid L$，将两种剩余类计数都减去 $L/q$，分别写为 $u_r,u'_r$。由于 $\sum u_r=\sum u'_r=0$，
$F_q(B_*)-F_q(B)=\tfrac12\sum_r(u_r^2-(u'_r)^2)$。
对整数 $u_r\in\{-1,0,1\}$，有 $u_r^2-(u'_r)^2\le |u_r-u'_r|$；而后者求和至多 $2d$，因为改变一坐标最多搬运一个计数。故该层最多省 $d$，全部 $t$ 层最多省 $tdw$，不会超过损失的 $de$。所以最大形状取到最小值，结合其 $a$ 次数 $k^2$ 得公式。证毕。

这个分离条件不可无故删去。对 $p=3,L=27,e=w=1,k=13$，矩形给 187，而分拆 $(13^{12},12,12)$ 给 186；树算法和独立整数 Smith 计算都得到 186。对于 $L=p$ 和非分歧素位，有 $e>0\Rightarrow e\ge w$，因此已涵盖全部坏素位。

### 6. 延伸：Jordan 块整数幂的最小 Smith 周期

固定 $n\ge2$ 和 $a\ne0$，让重数 $m$ 变化。余块正是 $T_m=(aI+J)^m$，其中 $J$ 是带单位次对角线的 $n$ 阶幂零移位。设 $s_1(m),\ldots,s_n(m)$ 是 $T_m$ 的局部 Smith 赋值。则序列
$$
\bigl(s_i(m)-me\bigr)_{i=1}^{n},\qquad m=0,1,2,\ldots
$$
从第零项即周期性；若 $e=0$ 则为常数，否则其**最小周期也等于最小最终周期**，精确是
$$
p^b,\qquad b=\max_{1\le i<n}\left(\left\lceil\frac{ei}{w}\right\rceil+v_p(i)\right).
$$

**证明。** 令 $Q=I+J/a$，归一化 Smith 赋值便是 $Q^m$ 的那一列赋值（允许负项）。$H=\{m\in\mathbb Z:Q^m\in\mathrm{GL}_n(R)\}$ 是整数加法子群；归一化列表全零恰在 $m\in H$。任何 $m\in H$ 都是周期，因为右乘一个整可逆矩阵不变更 Smith 赋值。若存在最终周期 $r>0$，在超过其阈值之后取任一正 $H$ 元素 $m$，则 $m+r\in H$，从而 $r\in H$。

当 $e>0$ 时，取最大的 $p^j\le n-1$ 代入最大值，得到 $b>j$，即 $p^b\ge n$。$Q^{p^b}$ 的第 $i$ 条次对角线是 $\binom{p^b}{i}a^{-i}$，其赋值为 $w(b-v_p(i))-ei$。这是因为 $\binom{p^b-1}{i-1}$ 在 $p$ 处是单位：模 $p$ 把 $(1+X)^{p^b}=1+X^{p^b}$ 除以 $1+X$，前 $p^b$ 个系数都非零。各次对角线赋值皆非负，且对角线为 $1$，故 $p^b\in H$。$H$ 的正生成元必须整除 $p^b$，因此等于 $p^c$。若 $p^c<n$，第 $p^c$ 条次对角线恰为 $a^{-p^c}$，非整数；若 $p^c\ge n$，同一公式逼迫 $c\ge b$。故 $H=p^b\mathbb Z$，得出最小周期。$e=0$ 时 $Q$ 本身整可逆。证毕。

例如 $a=2,n=3$ 时在二进位的最小周期是 $8$：$Q^4$ 的第二条次对角线系数是 $3/2$，而 $Q^8$ 已整可逆。对普通整数 $a\ne0$，合并 $p\mid a$ 的局部结论，得各 Smith 不变因子除以 $|a|^m$ 后的最小全局周期是各局部周期之积。一般整数矩阵的最终周期性见 [Noferini（2026）](https://doi.org/10.1016/j.laa.2026.06.014)，其证明已用单 Jordan 块的二项式系数和相同的基本赋值恒等式；这里的具体结果是该块**从零开始**的**精确最小周期**，一般存在性不作为新结果。

### 复验

运行 `python3 verify_two_node_smith.py`。它用整数剩余类动态规划算赋值，并与原 Hasse 矩阵上的独立局部 Smith 消元逐项比较；均只用 Python 标准库。脚本不参与上面的证明。

## 路线 5：Cayley–Bacharach 跨到变形乘积：最小支撑与锐圆周上界

### 结论

令 $Q$ 是任意组合等价于 $\prod_{i=1}^k\Delta_{m_i-1}$ 的有界凸多面体，其中 $2\le m_1\le\cdots\le m_k$。在全体原顶点上评价总次数至多 $e$ 的实多项式（$0\le e\le k$），得到的线性空间有：

$$
\operatorname{mindist}=\prod_{i=1}^{k-e}m_i,\qquad
\dim = \sum_{I\subseteq [k],\ |I|\le e}\prod_{i\in I}(m_i-1).
$$

$\operatorname{mindist}$ 指不恒零的评价向量的最少非零坐标数。特别地，只要一个这样的多项式在至少

$$
\prod_{i=1}^k m_i-\prod_{i=1}^{k-e}m_i+1
$$

个原顶点上为零，它就在全部顶点上为零；这个一致性检测阈值不能普遍降低。这里只说在全体顶点上为零，不说多项式恒等于零。另一个直接应用是：对于任意组合类型 $\Delta_2^2\times I^s$，仿射平面影像中落在任意给定圆上的不同原顶点像的**最大值恰为** $8\cdot2^s$；上下界即使允许其他点落在圆外也相同，而且上界可由所有像都落在圆盘内的实现取得。

### 1. 最小支撑

将原顶点标成 $\prod_i [m_i]$。任取 $e+1$ 个因子，每个选两个字母，其他因子固定为任意字母。对应面的组合类型是 $(e+1)$ 维立方体。设 $r=e+1$，该面在自身射影完备化中的 $r$ 对相对面线性形式为 $L_{i,0},L_{i,1}$。由每个立方体顶点处相交的 $r$ 个面之法向独立，$r$ 个二次方程 $L_{i,0}L_{i,1}=0$ 的共同零集恰是 $2^r$ 个有限顶点。每个零点都是约化的：Jacobian 由活动面法向逐行乘未活动面（非零）的值给出。此为约化完全交。Cayley–Bacharach 的临界次数是 $\sum_i 2-r-1=r-1$，所以总次数至多 $e$ 的多项式（齐次化为 $e$ 次）不能在此面上恰有一个非零值。主文献见 Eisenbud、Green、Harris [*Higher Castelnuovo Theory*](https://www.numdam.org/article/AST_1993__218__187_0.pdf)，印刷页 196。

以下组合引理给精确下界。非空集合 $H\subseteq\prod_i[m_i]$ 若不与任何上述二字母 $(e+1)$ 维盒恰交一点，则 $|H|\ge\prod_{i=1}^{k-e}m_i$。对坐标数归纳。$e=0$ 时条件沿每条边传播，得全体点；$e\ge k$ 时下界 1。一般情形切最后一坐标。若每片非空，则每片继承 $e$ 参数，共至少 $m_k\prod_{i=1}^{k-1-e}m_i\ge\prod_{i=1}^{k-e}m_i$ 点。若某片空，则任一非空片不与哪怕 $e$ 维二字母盒恰交一点，否则与空片组合成禁盒。它继承 $e-1$ 参数，单片便至少有 $\prod_{i=1}^{k-e}m_i$ 点。这给下界。

取最大 $e$ 个因子，对每个选一个面的松弛线性式相乘。该式在一个顶点为正当且仅当该因子的坐标是所选面对应的**遗漏字母**，所以乘积恰非零于 $\prod_{i=1}^{k-e}m_i$ 个顶点，获得等号。$e>k$ 时支撑 1，评价空间也是全空间。

**两条推论。** 要用仿射超平面覆盖除指定原顶点外的所有原顶点，最少需要 $k$ 张；相应线性式乘积只有一个非零评价，故次数至少为 $k$，而选指定点所对应的 $k$ 张未活动面正好达到下界。还有一个刚性结论：若 $1\le e<k$ 且 $m_{k-e}<m_{k-e+1}$，取到最小支撑的评价必在最大的 $e$ 个因子各固定一个字母，其余因子遍历。证明仍按最大因子切片。如果每片非空，由严格尺寸差，总下界严格大于最优值；所以有空片，而每个非空片都已贡献完整下界，因而有且只有一片非空。反复切片即得结论。同一最小支撑上的评价还必互为标量倍，因为两个线性无关的评价可在其中一个坐标相消而不恒零，从而得到更小支撑。

以顶点为任意变形后的组合网格而不是坐标直积，故上面的结论不能直接从普通 Alon–Füredi 定理推出；坐标网格上若每块为二字母，则与其熟知的界相容。相关原始文献见 Bishnoi、Clark、Potukuchi、Schmitt [*On Zeros of a Polynomial in a Finite Grid*](https://arxiv.org/abs/1508.06020)；[Pohoata 2026，§5](https://arxiv.org/html/2602.14716v1#S5) 已明确用 Cayley–Bacharach 处理未变形二字母盒、恢复覆盖除一点之外的下界。这里的转移是任意组合实现、不同字母块和每个次数的精确支撑，而非声称第一次用 Cayley–Bacharach 处理立方体。对首创性未全面查重。

### 2. 维数和顶点理想

用 $A_{i,j}$ 表示 $Q$ 齐次后的各面松弛线性式。将多项式环中的形式变量 $x_{i,j}$ 映到 $A_{i,j}$。这是到 $d+1$ 元齐次多项式环的满射，其中 $d=\sum_i(m_i-1)$：面法向须张成空间，且正线性组合可以消去法向而留下非零的高度形式（平移使原点在内部；有界性给出法向的正平衡）。核由 $k-1$ 个线性依赖生成。

先在源环商掉所有同块的 $x_{i,j}x_{i,l}, j\ne l$。所得环是 $k$ 个一维坐标轴并的坐标环在基域上的张量积，每块的全部坐标之和是非零因子，故是维数 $k$ 的 Cohen–Macaulay 环；Hilbert 级数为 $\prod_i(1+(m_i-1)z)/(1-z)^k$。再商上述 $k-1$ 个线性依赖。目标中，乘积方程的每个共同射影零点都须在每块满足至少 $m_i-1$ 个面线性方程。这些选择按组合类型正好是原顶点处的活动面；它们线性独立，每一选择只产生一个有限顶点。局部其余线性式为单位，乘积产生普通的活动面理想，因此这些点全约化。商环维数 1，故所商的 $k-1$ 个线性式在原 CM 环构成正则序列。所得商仍是维数 1 的 CM 环，无无关理想支撑的嵌入分量，于是理想饱和，正是顶点集的齐次理想。

因此顶点理想由所有 $A_{i,j}A_{i,l}$ 生成，Hilbert 级数变为 $\prod_i(1+(m_i-1)z)/(1-z)$。齐次度 $e$ 对仿射图上的评价恰等价于总次数至多 $e$ 的评价，取该级数第 $e$ 项即得公式。该推导中用到的 Stanley–Reisner/CM 机制本身是标准的；这里明确的是任意实际变形的顶点评价环。

### 3. 两个三角加任意多个线段的精确圆周上界

#### 上界

若有若干原顶点不在圆上，圆方程拉回是一个二次多项式；按第 1 节，至少有 $2^s$ 个非零值。因此最多 $9\cdot2^s-2^s=8\cdot2^s$ 个原顶点在圆上，异像数当然不更多。

若全部原顶点均在圆上，则按线段因子的字母固定值分组，得到 $2^s$ 个双三角面。在每组里不可能保留九个不同圆点：圆上的点在其凸包中都是极点，这会把六面提升投成九边形。此处给一个不用假设一般位置的短证明：六面提升给九边形的秩 3 松弛矩阵 $S=UV$ 一个宽度至多 6 的非负分解；Sylvester 蕴含两因子中至少一个秩至多 4。对较小秩一侧取因子列仿射闭包与正交象限的交（必要时转置，使用极九边形的松弛矩阵），得至多六面、维数至多三的有界提升。有界性来自多边形的严格正的松弛行平衡，令每一因子列共处同一严格正高度；删去零因子后该切片与正交象限相交有界。该切片的像正是松弛像，因为其中含全部原列、且不超过完整的非负松弛仿射切片。三维、至多六面至多八顶点（Euler 列式，顶点次数至少三），更低维也不超过八。这一六面限制也可参见 Thilo Rörig [*Polyhedral Surfaces, Polytopes, and Projections*](https://depositonce.tu-berlin.de/items/3d4ab0f5-28c7-495a-a60c-19c9f7f34826)，其结论正好给双三角的投影禁止。故每组最多八个不同圆周像。

#### 锐例起点：$s=0$

用齐次坐标 $(h,x,y)$，圆的二次式为 $q(h,x,y)=x^2+y^2-h^2$，令

$$
X_0=(1/2,-1/2,0),\quad X_1=(5/8,-1/2,3/8),\quad
X_2=(5/6,-1/2,2/3),
$$
$$
T_0=(0,0,0),\quad T_1=(0,1,0),\quad T_2=(21/8,7/2,7/8).
$$

设 $U_i=T_i+(1/4,0,0)$、$V_j=X_j-(1/4,0,0)$，其第一坐标分别记 $a_i,b_j$，都严格正。取

$$
Q=\{(u,v)\in\mathbb R_+^3\times\mathbb R_+^3:
\sum u_i+\sum v_j=1,\ \sum u_i/a_i=\sum v_j/b_j\}.
$$

任何允许支撑只有当两块均非空才产生非空面；每个这样的支持都可实现为某点的严格正支撑，因而面格确为 $\Delta_2\times\Delta_2$。顶点选择一个 $u_i$ 和一个 $v_j$ 非零，权重分别是 $a_i/(a_i+b_j),b_j/(a_i+b_j)$。线性映射是

$$
p(u,v)=\sum_i\frac{u_i}{a_i}(U_i)_{\rm space}+
        \sum_j\frac{v_j}{b_j}(V_j)_{\rm space}.
$$

所以顶点像是 $X_j+T_i$ 的归一化。前两排为 $(\pm1,0),(\pm4/5,3/5),(\pm3/5,4/5)$；第三排另给 $(24/25,7/25),(12/13,5/13)$ 两个圆点，第九点因 $q(X_2+T_2)=-7/12<0$ 在圆内。八点互异，整个像凸包在单位圆盘内。

#### 可迭代翻倍

先旋转，使已用圆点不含 $(-1,0)$。圆盘自同构

$$
(x,y)\mapsto\left(\frac{x+t}{1+tx},\frac{\sqrt{1-t^2}\,y}{1+tx}\right),\qquad 0<t<1,
$$

可把全部点移进 $x>0$：投影像是有限顶点的凸包且所有顶点 $x>-1$，取 $t>-\min x$。该变换可提升为原高维空间的射影自同构：补足投影坐标 $(x,y)$，令其他坐标也除以 $1+tx$，其齐次矩阵可逆。分母在全体原多面体上正，故保留凸性、有限性和面格。现在增加一个变量 $z$，用两条不等式 $-x\le z\le x$。因为 $x>0$，任何侧面条件等价于其旧底面，而上下新面不交；这给出面格直积 $Q\times I$。令新投影为 $(z,y)$，则整个影像仍在圆盘，因为 $z^2+y^2\le x^2+y^2\le1$。原有圆点各产生两个互异的正负 $z$ 圆点，反复即可取得 $8\cdot2^s$。

这不是正多边形构造：圆上点一般不等角。也不对所有 $6+2s$ 面多面体成立，只对该指定的组合类型成立。附带地，同样的最小支撑可把三三角加 $s$ 线段的上界直接压到 $24\cdot2^s$，无需枚举（全在圆上时再分双三角面）；本文未证明三三角情形可达到上界。


### 4. 真的直积只有六个圆周像

若 $Q$ 是两个三角形的实际仿射直积（不允许变形），任意仿射投影的顶点像可写成 $a_i+b_j$。把固定 $i$ 的像视为一排。若每排至多两个不同圆周点，则总数至多六。否则有一排包含三个不同圆周点 $z_1,z_2,z_3$，其余排是它的平移。与该排相同的平移不增添点。不同平移后的排至多在圆上留下两点，因为这排也在平移后的等半径圆上，而两不同圆最多交于两点。

进一步，若不同平移后字母 $i,j$ 的像都在圆上，新的有向弦差仍是 $w=z_j-z_i$。令圆心为原点，则有向弦的起点 $x$ 必须既在圆上又满足 $2\langle x,w\rangle=-\|w\|^2$。这至多有两个解，且已知 $z_i,-z_j$ 都是解；遍历允许的不同平移只留下后一种起点与终点 $-z_i$。因此，每个给出两点的新排只能增添原三点的对跖点。若余下两排都给两点，它们总共也至多增添三个；若其中之一只给至多一点，两排共至多增添三个。总数始终不超过六。

取同一个正三角形的两个副本，投影取两个点之差并以边长归一化。六个非零差向量给出正六边形的六个圆周点，其余三个差为零。故上界六可达。**只改变组合直积的几何实现，不改变面格，精确上界就可从六增加到八。**

### 5. 短复验

同目录运行 `python3 verify_circle_doubling.py`，它以有理数核验起点与 $s=0,\ldots,4$ 的翻倍圆周点计数。令 $t=(n^2-1)/(n^2+1)$ 可令双曲变换连同 $\sqrt{1-t^2}=2n/(n^2+1)$ 都有理；避开有限个禁方向的旋转也可由单位圆的有理参数选取。脚本只核验投影点算术，面格与一般 $s$ 的保证在上述解析证明中。


### 6. 更大的锐族：一个任意单纯形、一个三角形、再加线段

上述锐上界事实上属于更大规律：对所有 \(m\ge2\)、\(s\ge0\)，任意组合实现 \(\Delta_{m-1}\times\Delta_2\times I^s\) 的圆周不同原顶点像的最大值为
\[
(2m+2)\,2^s .
\]
这个结论在允许非圆周顶点落到圆外时仍成立；等号构造的整个投影均在圆盘内。

**上界，先取 \(s=0\)。** 取各面的齐次松弛坐标。两单纯形共有 \(m+3\) 张面，维数 \(m+1\)，故齐次松弛子空间在 \(\mathbb R^{m+3}\) 中余维一。唯一线性关系的系数在第一块同号、第二块为相反号，均非零。事实上，任一字母对 \((i,j)\) 的顶点恰在这两个坐标上严格正，把它代入关系便得到相反符号；如其中一系数是零，则所有系数为零，矛盾。正缩放后唯一关系为 \(\sum_i u_i=\sum_j v_j\)，而 \((i,j)\) 顶点的齐次射线可取 \(e_i+e'_j\)。原投影齐次化为含高度坐标的线性映射，将其从松弛子空间任意线性延拓到全空间。故顶点像的齐次代表有形式 \(Z_{ij}=U_i+V_j\)，这些点的高度都严格正。

若每行最多两个不同圆周像，结论直接成立。否则选一行三个不同圆周像，对应齐次点 \(X_0,X_1,X_2\) 都满足 Lorentz 方程 \(q(h,x,y)=x^2+y^2-h^2=0\)。三点仿射不共线：若共线，中间一点是另外两点的严格凸组合，正高度归一化后仍是两个不同圆点的严格凸组合，不可能在圆上。设 \(B\) 为 \(q\) 的双线性极化。任何另一行若三个字母都在圆上，它与原行之差是同一个 \(T\)，须满足
\[
 B(T,X_j-X_0)=0\quad(j=1,2),\qquad q(X_0+T)=0.
\]
前两式给出一维线性空间 \(T=\lambda t\)。最后一个二次多项式不恒为零：若恒零，则 \(q(t)=B(t,X_0)=0\)，对实 Lorentz 形式这强迫 \(t\) 平行于 \(X_0\)（可旋转使 \(X_0=(h,h,0)\)，直接代入）。但 \(B(X_0,X_j-X_0)=B(X_0,X_j)<0\)，因两个不同圆点的单位向量内积小于 1、两高度均正，矛盾。因此至多两种全圆行的平移（含 \(T=0\)）；重复平移不给新点。其他行各最多给两个，合计至多 \(2m+2\)。对 \(s>0\)，固定全部线段因子字母，分成 \(2^s\) 个两单纯形面；对每组应用该界即得结论。

**等号构造。** 取第 3 节中的 \(X_0,X_1,X_2\) 与 \(T_0,T_1\)。余下任取不同整数 \(c\ge4\)，令
\[
 r=\frac{c+3}{c^2-8}>0,\qquad T(c)=(3r,cr,r).
\]
则 \(q(X_0+T)=q(X_1+T)=0\)，因第一式等于 \(r[(c^2-8)r-c-3]\)，第二项与第一项之差为零；而 \(q(X_2+T)=-2r/3<0\)。沿不同的 \(c\)，新圆点的纵坐标分别为 \(r/(1/2+3r)\) 和 \((3/8+r)/(5/8+3r)\)，它们在 \(0<r\le7/8\) 上严格单调，各自范围分别在 \((0,7/25]\) 与 \([5/13,3/5)\)；这两个范围互不相交，也不包含原两行的圆点纵坐标 \(0,3/5,4/5\)。因此所有新增圆点互异。把第 3 节的 \(u\) 块增到 \(m\) 个坐标、用这些 \(T\)，得到实际组合类型 \(\Delta_{m-1}\times\Delta_2\) 的 \(2m+2\) 圆点锐例。再使用同样的投影翻倍即得任意 \(s\)。

对 \(m=3,s\ge1\)，还可说明**取等时缺失点的位置**。如果全体原顶点都投到圆上，把它们按线段因子分为双三角面。在全九点均投圆的任一面，由第 3 节知至少有重复像。重复像在该面投影上是暴露点，其原像暴露面内有一条被压塌的边。换另一个因子的两个字母，得到两张含此边的四边形面。各面的投影像在一条直线上；与圆相交至多两点，而对边的两原顶点在压塌边的同一严格侧，故它们互相重合（若仿射映射在该面常值则更直接）。故有三对不相交的重复，任一双三角面最多给六个不同圆点。因而取得 \(8\cdot2^s\) 时至少有一个原顶点投影不在圆上。第 1 节的二次支撑下界此时必须取等，而字母块大小在 \(2\) 与 \(3\) 之间有严格间隙；不在圆上的 \(2^s\) 个原顶点恰为某个固定两三角字母的 \(s\) 维线段因子面。

## 附录：纯整数／有理数复验脚本

分别将以下代码保存为所示文件名，可用 Python 3 运行。脚本核验数值常数、整数分解和小例，不代替上述通用证明。

### verify_rank_balance_distance.py

```python
from math import comb

def cap(r, d):
    j=d//2
    return (2*comb(r-j-1,j) if d%2 else comb(r-j,j)+comb(r-j-1,j-1))

def distance(i,j):
    return (i-j)**2

def seed(n):
    return ([[distance(i,j) for j in range(n)] for i in range(n)],
            [[int(i==j) for j in range(n)] for i in range(n)])

def double(U,V):
    m,r=len(U),len(V)
    x=[2*i-(2*m-1) for i in range(2*m)]
    f=[(abs(z)-1)//2 for z in x]
    A=[U[k]+[max(0,z),max(0,-z)] for k,z in zip(f,x)]
    B=[[V[k][j] for j in f] for k in range(r)] + [
        [max(0,-z) for z in x], [max(0,z) for z in x]]
    return A,B

def main():
    for r, want in zip(range(6,11),[8,14,20,30,42]):
        caps=[cap(r,d) for d in range(2,(r+1)//2+1)]
        assert max(caps)==want
        print(f"width {r}: admissible vertex bounds {caps}, max {want}")
    for m,h,n,r,target_lo in [(3,2,12,7,9),(4,2,16,8,15),(3,3,24,9,21),
                             (4,3,32,10,31),(3,4,48,11,43)]:
        U,V=seed(m)
        for _ in range(h):
            U,V=double(U,V)
        assert len(U)==len(V[0])==n and len(V)==r
        assert all(x>=0 for a in U+V for x in a)
        assert all(sum(U[i][k]*V[k][j] for k in range(r))==distance(i,j)
                   for i in range(n) for j in range(n))
        assert max(cap(r-1,d) for d in range(2,r//2+1))==target_lo-1
        print(f"D_{n} exact width-{r} factor checked; geometry closes [{target_lo},{n}].")

if __name__=="__main__":
    main()
```

### verify_capacity_mining.py

```python
"""Exact arithmetic for the worked examples in capacity_mining_note.md."""

from fractions import Fraction as Q
from itertools import combinations, product


def rank(a):
    a = [list(map(Q, r)) for r in a]
    n, m = len(a), len(a[0])
    lead = 0
    for j in range(m):
        pivot = next((i for i in range(lead, n) if a[i][j]), None)
        if pivot is None:
            continue
        a[lead], a[pivot] = a[pivot], a[lead]
        for i in range(lead + 1, n):
            q = a[i][j] / a[lead][j]
            a[i] = [x-q*y for x,y in zip(a[i],a[lead])]
        lead += 1
    return lead


def check_cover(s, covers):
    cells = set(product(range(len(s)), range(len(s[0]))))
    owner = {c: {k for k,r in enumerate(covers) if c in r} for c in cells}
    assert all(bool(o) == bool(s[i][j]) for (i,j),o in owner.items())
    for (i,j),(l,m) in combinations(cells,2):
        if s[i][j]*s[l][m] > s[i][m]*s[l][j]:
            assert len(owner[i,j]|owner[l,m]) >= 2
    return owner


def check_main():
    b = [[2,1,1],[1,1,0],[1,0,1]]
    d = [[Q(3,2)]*3,[Q(3,2),Q(25,14),Q(11,14)],[Q(3,2),Q(11,14),Q(25,14)]]
    s = [x+y for x,y in zip(b,d)] + [y+x for x,y in zip(b,d)]
    rects = [set(product((0,k,3,3+k),repeat=2)) for k in (1,2)]
    rects += [set(product(range(0,3),range(3,6))),set(product(range(3,6),range(0,3)))]
    owner = check_cover(s,rects)
    assert rank(s)==4
    small = rects[:2] + [set(product((1,2),(4,5))),set(product((4,5),(1,2)))]
    values = (Q(1),Q(1),Q(11,14),Q(11,14))
    loads = {}
    for (i,j),o in owner.items():
        terms = [v if (i,j) in r else Q(0) for v,r in zip(values,small)]
        if len(o)==1:
            assert sum(terms)==s[i][j]
        assert max(terms)<=s[i][j]
        if s[i][j]:
            loads[i,j]=sum(terms)/s[i][j]
    assert max(loads.values())==Q(4,3)
    assert {c for c,t in loads.items() if t>1}=={(0,3),(3,0)}
    for k in (1,2):
        for start in (0,3):
            for i,j in ((0,k),(k,k),(k,0)):
                assert owner[start+i,start+j]=={k-1}
                assert s[start+i][start+j] == 1
    assert (Q(2,3)*2)**4 == Q(256,81)>1
    print('6x6: rank=4, refined covering PASS, single terms feasible, joint optimum=4/3')


def check_epsilon(eps):
    s = [[eps,1-eps,1,0],[eps,eps,1,1],[1-eps,eps,0,1],[1-eps,1-eps,0,0]]
    rects = [set(product(range(4),(0,1))),set(product((0,1),(0,1,2))),set(product((1,2),(0,1,3)))]
    owner=check_cover(s,rects)
    assert rank(s)==3
    for (i,j),o in owner.items():
        if o=={0}:
            assert i==3
        if o=={1}:
            assert j==2
        if o=={2}:
            assert j==3
    if eps >= Q(1,3):
        # barycentric weights of the two lower points in the claimed triangle.
        for x in (eps,1-eps):
            assert 0<=x-(1-eps)/2<=eps
    else:
        assert eps<1-2*eps
    print(f'epsilon={eps}: ordinary rank/refined cover/joint capacity pass at width 3; exact nonnegative rank={3 if eps >= Q(1,3) else 4}')


if __name__=='__main__':
    check_main()
    for eps in (Q(1,4),Q(1,3),Q(3,8)):
        check_epsilon(eps)
```

### verify_two_node_smith.py

```python
"""Exact verifier for two-node Hasse evaluation Smith factors.

The residue-tree calculation needs Python stdlib only. The independent
cross-check when run directly uses valuation-pivoted Smith elimination
modulo p to a power strictly greater than the determinant valuation.
"""
from collections import Counter, defaultdict
from itertools import accumulate
from math import comb


def valuation(a: int, p: int) -> int:
    assert a and p > 1
    v = 0
    while a % p == 0:
        v += 1
        a //= p
    return v


def residual_divisor(m: int, n: int, k: int, p: int, e: int, w: int = 1) -> int:
    assert m >= 1 and n >= 1 and 0 <= k <= n and e >= 0 and w >= 1
    h = min(m, n-k)
    forced_prefix = m-h
    size = m+k

    def tree(values, q, root=False):
        if len(values) == 1:
            b = values[0]
            return {1: -e*b} if b < forced_prefix else {0: 0, 1: -e*b}
        children = defaultdict(list)
        for b in values:
            children[b % q].append(b)
        # Unary nodes, when they occur, retain a collision cost of their own.
        out = {0: 0}
        for vals in children.values():
            child = tree(vals, q*p)
            updated = {}
            for u, x in out.items():
                for v, y in child.items():
                    if u+v <= m and (u+v not in updated or x+y < updated[u+v]):
                        updated[u+v] = x+y
            out = updated
        if not root:
            out = {i: val + w*comb(i, 2) for i, val in out.items()}
        return out

    constant = e*(m*k+comb(m, 2))
    q = p
    while q < m:
        constant -= w*sum(comb(count, 2) for count in Counter(i % q for i in range(m)).values())
        q *= p
    return constant + tree(range(size), p, root=True)[m]


def smith_valuations(m: int, n: int, p: int, e: int, w: int = 1):
    ds = [residual_divisor(m, n, k, p, e, w) for k in range(n+1)]
    return [0]*m + [y-x for x, y in zip(ds, ds[1:])]


def direct_local_smith(m, n, a, p):
    """Independent elimination on the literal Hasse matrix, not Toeplitz."""
    d=m+n
    mod=p**(m*n*valuation(a,p)+1)
    A=[[int(i==j) for j in range(d)] for i in range(m)]
    A += [[(comb(j,i)*pow(a,j-i,mod))%mod if j>=i else 0
           for j in range(d)] for i in range(n)]
    out=[]
    for i in range(d):
        v,r,c=min((valuation(A[r][c],p),r,c)
                  for r in range(i,d) for c in range(i,d) if A[r][c])
        A[i],A[r]=A[r],A[i]
        for row in A:
            row[i],row[c]=row[c],row[i]
        pivot=p**v
        inverse=pow(A[i][i]//pivot,-1,mod)
        A[i]=[(x*inverse)%mod for x in A[i]]
        for r in range(i+1,d):
            factor=A[r][i]//pivot
            for c in range(i+1,d):
                A[r][c]=(A[r][c]-factor*A[i][c])%mod
            A[r][i]=0
        out.append(v)
    assert out==sorted(out) and sum(out)==m*n*valuation(a,p)
    return out


def test():
    small = [(m,n,a) for m in range(1,9) for n in range(1,9)
             for a in (1,2,3,4,6,9,12,25)]
    special = [(27,27,3), (15,15,3), (16,16,16)]
    comps = 0
    for m,n,a in small+special:
        for p in (2,3,5):
            e=valuation(a,p)
            expected = direct_local_smith(m,n,a,p)
            actual = smith_valuations(m,n,p,e)
            assert actual == expected, (m,n,a,p,expected,actual)
            comps += 1
            if (m,n,a,p) == (2,4,2,2):
                assert actual == [0,0,0,0,4,4]
            if (m,n,a,p) == (27,27,3,3):
                assert list(accumulate(expected))[27+13-1] == 186
    closed = 0
    for p,t,w in ((2,1,1),(2,2,2),(2,3,1),(2,4,1),(3,1,2),(3,2,1),(3,3,1),(5,2,1)):
        L=p**t
        for e in (t*w,t*w+1):
            for k in range(L+1):
                expect = k*k*e+sum(w*min(k%q,q-k%q) for q in (p**l for l in range(1,t+1)))
                assert residual_divisor(L,L,k,p,e,w) == expect
                closed += 1
    print(f"PASS: {len(small)+len(special)} integer Hasse matrices, {comps} local comparisons, {closed} closed-form cases")
    print("m=2, n=4, a=2: full Smith diagonal = (1,1,1,1,16,16)")
    print("m=n=27, a=3, k=13: exact residual v_3(D_13)=186, rectangular candidate=187")


if __name__ == "__main__":
    test()
```

### verify_circle_doubling.py

```python
"""Exact rational arithmetic for the exhibited 8•2**s circle contacts.

The proof that the high-dimensional lift has the asserted face lattice is in
CAYLEY_BACHARACH_DEFORMED_PRODUCTS_ZH.md, not a conclusion of this script.
"""
from fractions import Fraction as F


def squared(p):
    return sum(x*x for x in p)


def base_points():
    X = [(F(1,2),-F(1,2),0), (F(5,8),-F(1,2),F(3,8)),
         (F(5,6),-F(1,2),F(2,3))]
    T = [(0,0,0), (0,1,0), (F(21,8),F(7,2),F(7,8))]
    U = [(h+F(1,4),x,y) for h,x,y in T]
    V = [(h-F(1,4),x,y) for h,x,y in X]
    p = []
    for a,x,y in U:
        for b,z,w in V:
            assert a>0 and b>0
            u,v = a/(a+b),b/(a+b)
            assert u+v==1 and u/a==v/b
            p.append((u*x/a+v*z/b,u*y/a+v*w/b))
    assert set(p[:-1]) == {(F(s),0) for s in (-1,1)} | {
        (F(s*4,5),F(3,5)) for s in (-1,1)} | {
        (F(s*3,5),F(4,5)) for s in (-1,1)} | {
        (F(24,25),F(7,25)),(F(12,13),F(5,13))}
    assert squared(p[-1])<1
    return p


def double(points):
    # Choose the excluded angle by using a rational rotation.
    for n in range(len(points)+1):
        a,b=F(1-n*n,1+n*n),F(2*n,1+n*n)
        rotated=[(a*x-b*y,b*x+a*y) for x,y in points]
        if (-1,0) not in rotated:
            break
    else:
        raise ValueError("too many forbidden directions")
    # Disk boost with a rational t and rational sqrt(1-t*t).
    bound=-min(x for x,y in rotated)
    n=2
    while F(n*n-1,n*n+1) <= bound:
        n*=2
    t,v=F(n*n-1,n*n+1),F(2*n,n*n+1)
    assert v*v+t*t==1
    out=[]
    for x,y in rotated:
        assert 1+t*x>0
        px,py=(x+t)/(1+t*x),v*y/(1+t*x)
        assert px>0 and squared((px,py))<=1
        out.extend(((px,py),(-px,py)))
    return out


if __name__ == "__main__":
    pts=base_points()
    for s in range(5):
        assert len(pts)==9*2**s
        assert len(set(p for p in pts if squared(p)==1))==8*2**s
        assert sum(squared(p)<1 for p in pts)==2**s
        print(f"s={s}: {8*2**s} distinct contacts, {2**s} interior points")
        if s<4:
            pts=double(pts)
```
